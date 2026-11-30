# =====================================================================
# R/00_setup.R -- Packages, paths, LOCKED code dictionary, constants for the
# PMSI extraction (layout after Burden_OH / Demosthenes canonical layout).
# Sourced by R/file_preparation_duckdb.R.
#
# Dictionary: dictionary/icd10_ccam_code_dictionary.csv is the single source of
# truth (code only, no patient data, tracked in git). Columns:
#   variable_key, label, code_type, layer, role, match, source, exclude, n_codes, codes
#   layer : base    = Burden_OH canonical dictionary (112 conditions; cirrhosis and decompensated_cirrhosis keep the T2D version)
#           core    = AUD-associated conditions exactly as in Schwarzinger et al.,
#                     BMC Public Health 2018, Additional file 1, Table S1
#           extended= further conditions added for the signature (off by default)
#           audit   = alcohol-specific codes outside the AUD definition (never predictors)
#   match : exact | prefix ; exclude = prefixes removed from the matches.
# Any edit stops the pipeline until DICT_MD5 is updated deliberately
# (Rscript -e 'source("R/00_setup.R")' prints the new value in the error).
# =====================================================================
pkgs <- c("data.table", "DBI", "duckdb", "jsonlite")
invisible(lapply(pkgs, function(p) suppressMessages(library(p, character.only = TRUE))))
setDTthreads(0)

## ---- Paths ----------------------------------------------------------
SRC       <- "Sources"          # raw PMSI extract (never tracked)
DOC_DIR   <- "Doc"              # patient-level intermediates (never tracked)
OUT_DIR   <- "Outputs"          # aggregate results (tracked)
DICT_PATH <- "dictionary/icd10_ccam_code_dictionary.csv"
for (d in c(DOC_DIR, OUT_DIR, "dictionary")) dir.create(d, showWarnings = FALSE)

## ---- Locked dictionary ----------------------------------------------
DICT_MD5 <- "051b5bfdf9a8c70c75a414a555b8c949"
md5_norm <- function(p) { tmp <- tempfile(); writeLines(readLines(p, warn = FALSE), tmp); unname(tools::md5sum(tmp)) }
if (md5_norm(DICT_PATH) != DICT_MD5)
  stop("Dictionary modified (md5 ", md5_norm(DICT_PATH), " != locked ", DICT_MD5, "). ",
       "If the change is intended, record it in memory.md and update DICT_MD5.")
dict <- fread(DICT_PATH)

## ---- Run options (environment variables) ----------------------------
# Layers of AUD-associated conditions to extract ("core" = Table S1 exactly).
PREP_LAYERS  <- strsplit(Sys.getenv("PREP_LAYERS", "core"), ",")[[1]]
stopifnot(all(PREP_LAYERS %in% c("core", "extended")))
PREP_OUT     <- Sys.getenv("PREP_OUT", file.path(DOC_DIR, "t2d_ready_age_date_full.csv"))   # Stage 0 input

## ---- Dictionary -> match table used by the extraction ------------------
active <- dict[layer %in% c("base", "audit", PREP_LAYERS)]
split_codes <- function(x) unlist(strsplit(x, " ", fixed = TRUE))
codedict <- rbindlist(lapply(seq_len(nrow(active)), function(i) {
  r <- active[i]
  rbind(data.table(cond = r$variable_key, code = split_codes(r$codes), mtype = r$match),
        if (nzchar(r$exclude)) data.table(cond = r$variable_key, code = split_codes(r$exclude), mtype = "exclude"))
}))
# ICD-10 diagnosis codes match by PREFIX (diagnosis sources only); CCAM procedure codes (e.g. HLHB001) stay exact.
codedict[mtype == "prefix" & grepl("^[A-Z]{4}[0-9]{3}$", code), mtype := "exact"]
codedict <- unique(codedict)

## ---- Run configuration (aggregate, tracked) -------------------------------
write_json(list(
  run_timestamp = as.character(Sys.time()),
  dictionary = list(path = DICT_PATH, md5 = DICT_MD5, n_concepts = nrow(active), layers = c("base", "audit", PREP_LAYERS)),
  matching = list(icd10 = "prefix (diagnosis sources)", ccam = "exact"),
  output = PREP_OUT),
  file.path(OUT_DIR, "prep_configuration.json"), pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("Setup: %d concepts (layers: %s), ICD-10 prefix / CCAM exact\n",
            nrow(active), paste(c("base", "audit", PREP_LAYERS), collapse = "+")))
