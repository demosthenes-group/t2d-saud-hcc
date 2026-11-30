# =============================================================================
# R/file_preparation_duckdb.R -- PMSI extraction in DuckDB.
# Every condition of the locked dictionary (112 base conditions + AUD-associated conditions of
# Table S1, Schwarzinger et al. BMC Public Health 2018) with AGE and DATE of ONSET
# (first coded stay), then one row per patient.
#
# In : Sources/*.csv (RUM, DIAG, ACTE, DC; ';'-delimited)
# Out: Doc/t2d_ready_age_date_full.csv            patient level (never tracked)
#      Doc/patient_condition_onset.parquet        tidy patient x condition x onset (never tracked)
#      dictionary/dictionary_audit.csv            exact vs prefix hits per code root (tracked)
#      Outputs/aud_assoc_coverage.csv             n patients / median onset age per AUD-associated condition
#      Outputs/prep_metrics.json, prep_configuration.json
# Run from the project root:  Rscript R/file_preparation_duckdb.R
# Options (env): PREP_LAYERS=core[,extended], PREP_OUT=<path>.  ICD-10 = prefix, CCAM = exact.
# =============================================================================
source("R/00_setup.R")      # packages, paths, locked dictionary, codedict, run config

all_conds <- unique(codedict$cond)
CSV_OPTS  <- "delim=';', all_varchar=true, union_by_name=true, ignore_errors=true"

## --- SQL plumbing ------------------------------------------------------------
files <- list.files(SRC, pattern = "\\.csv$", full.names = TRUE)
lit  <- function(f) sprintf("[%s]", paste0("'", gsub("'", "''", f), "'", collapse = ", "))
pick <- function(pat) { f <- files[grepl(pat, basename(files))]; if (!length(f)) stop("No file matching ", pat, " in ", SRC); lit(f) }

sql_all <- readLines("R/file_preparation.sql", warn = FALSE)
marks   <- grep("^-- @@", sql_all)
blocks  <- setNames(
  Map(function(a, b) paste(sql_all[(a + 1):b], collapse = "\n"), marks, c(marks[-1] - 1, length(sql_all))),
  sub("^-- @@", "", sql_all[marks]))

con <- dbConnect(duckdb::duckdb(), dbdir = file.path(DOC_DIR, "prep.duckdb"))
dbExecute(con, sprintf("PRAGMA threads=%d", max(1L, parallel::detectCores() - 1L)))
dbExecute(con, "PRAGMA memory_limit='24GB'")                      # spills to disk beyond this
dbExecute(con, sprintf("PRAGMA temp_directory='%s'", file.path(DOC_DIR, "duckdb_tmp")))

# optional patient attributes carried by the RUM files (sex, residence)
rum_cols <- names(dbGetQuery(con, sprintf("SELECT * FROM read_csv(%s, %s) LIMIT 0", pick("RUM"), CSV_OPTS)))
opt <- intersect(c("sexe", "codeGeo"), rum_cols)
if (!length(opt)) message("NOTE: sexe / codeGeo are not columns of the RUM files: Stage 0 must take them from elsewhere.")
wide_cols <- unlist(lapply(all_conds, function(p) c(
  sprintf("  min(age_all)  FILTER (WHERE cond = '%s') AS age_%s_all",   p, p),
  sprintf("  min(D_all)    FILTER (WHERE cond = '%s') AS D_%s_all",     p, p),
  sprintf("  min(age_dpdr) FILTER (WHERE cond = '%s') AS age_%s_dp_dr", p, p),
  sprintf("  min(D_dpdr)   FILTER (WHERE cond = '%s') AS D_%s_dp_dr",   p, p))))
subs <- list(
  CSV_OPTS = CSV_OPTS,
  RUM = pick("RUM"), DIAG = pick("DIAG"), ACTE = pick("ACTE"), DC = pick("DC"),
  OPT_RUM   = paste0(sprintf(", %s AS %s", opt, opt), collapse = ""),
  OPT_STAYS = paste0(sprintf(", arg_max(%s, D_discharge) AS %s", opt, opt), collapse = ""),
  OPT_PAT   = paste0(sprintf(", arg_max(%s, D_discharge) AS %s", opt, opt), collapse = ""),
  WIDE_SELECT = paste(wide_cols, collapse = ",\n"))
fill <- function(s) { for (k in names(subs)) s <- gsub(paste0("{{", k, "}}"), subs[[k]], s, fixed = TRUE); s }

dbWriteTable(con, "codedict", as.data.frame(codedict), overwrite = TRUE)
for (b in names(blocks)) {
  message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), b))
  dbExecute(con, fill(blocks[[b]]))
}

## --- Dictionary audit: exact vs prefix, per code root -------------------------------
# For every code of the dictionary (exact or prefix): how many distinct longer codes and rows
# exist in the data. Prefix codes: n_rows_extra = rows of longer codes captured by the prefix.
audit <- as.data.table(dbGetQuery(con, "
  SELECT c.cond, c.code AS dict_code, c.mtype,
         coalesce(sum(f.n) FILTER (WHERE f.code = c.code), 0)                     AS n_rows_exact,
         count(DISTINCT f.code) FILTER (WHERE f.code <> c.code)                   AS n_longer_codes,
         coalesce(sum(f.n) FILTER (WHERE f.code <> c.code), 0)                    AS n_rows_extra
  FROM codedict c
  LEFT JOIN codefreq f ON f.src = 'dx' AND starts_with(f.code, c.code)
  WHERE c.mtype <> 'exclude'
  GROUP BY 1, 2, 3 ORDER BY n_rows_extra DESC"))
audit[, flag := fifelse(mtype == "exact" & n_rows_extra > 0,
                            fifelse(n_rows_exact == 0, "exact_DEAD_never_matches", "exact_misses_longer_codes"), "")]
fwrite(audit, "dictionary/dictionary_audit.csv")
cat("\n--- EXACT dictionary codes that have longer codes in the data (top 20) ---\n")
print(head(audit[flag != ""], 20))

## --- Outputs --------------------------------------------------------------------
dbExecute(con, sprintf("COPY onset TO '%s' (FORMAT parquet)", file.path(DOC_DIR, "patient_condition_onset.parquet")))
dbExecute(con, sprintf("COPY final TO '%s' (HEADER, DATEFORMAT '%%Y-%%m-%%d')", PREP_OUT))
n <- dbGetQuery(con, "SELECT count(*) AS n FROM final")$n
cat(sprintf("\nWrote %s patients to %s\n", format(n, big.mark = ","), PREP_OUT))

## --- Coverage of the AUD-associated conditions ---------------------------------------
cov <- as.data.table(dbGetQuery(con, "
  SELECT cond, count(*) AS n_patients, round(median(age_all), 1) AS median_onset_age
  FROM onset WHERE cond LIKE 'aa\\_%' ESCAPE '\\' GROUP BY cond ORDER BY n_patients DESC"))
fwrite(cov, file.path(OUT_DIR, "aud_assoc_coverage.csv")); print(cov, nrows = 60)

# alcohol-specific codes outside the AUD target definition, without any AUD code
n_direct <- dbGetQuery(con, "
  SELECT count(DISTINCT o.anonyme) AS n FROM onset o
  WHERE o.cond LIKE 'aa\\_direct%' ESCAPE '\\'
    AND NOT EXISTS (SELECT 1 FROM onset a WHERE a.anonyme = o.anonyme AND a.cond = 'alcohol_use_disorders')")$n
cat(sprintf("Patients with an alcohol-specific code outside the AUD target and no AUD code: %s\n",
            format(n_direct, big.mark = ",")))

write_json(list(
  n_patients = n, n_conditions = length(all_conds),
  n_exact_codes_missing_longer = audit[flag != "", .N],
  n_rows_missed_by_exact = audit[flag != "", sum(n_rows_extra)],
  n_direct_alcohol_no_aud = n_direct,
  optional_columns = opt),
  file.path(OUT_DIR, "prep_metrics.json"), pretty = TRUE, auto_unbox = TRUE)
dbDisconnect(con, shutdown = TRUE)
message("Done. Next: Rscript R/compare_prep.R, then stage_0.R")
