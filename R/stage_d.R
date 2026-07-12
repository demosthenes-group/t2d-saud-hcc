# Stage D — phenotype of the flagged (hidden-alcohol candidate) group.
# Feature set is disjoint (chB/chC/chD and other_liver kept separate from any
# aggregate) so SHAP credit is not split between an aggregate and its parts.
# The pool is sized across the Stage C band rather than at a single threshold.
# In:  Doc/t2d_regression.csv, Outputs/stage_c_hidden_band.csv
# Out: stage_d_grp.csv, stage_d_profile.csv, stage_d_HR.csv,
#      stage_d_alcohol_viral_xtab.csv, stage_d_importance.csv, Fig_D_subtypes

library(data.table)
library(xgboost)
library(survival)
library(splines)
library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()
set.seed(20260616)
OUTDIR <- "Outputs"
FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE)
dir.create(FIGDIR, showWarnings = FALSE)

## CONFIG --------------------------------------------------------------------
PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id = "anonyme",
  sexe = "sexe",
  age_entry = "age.min",
  age_hcc = "age_outcome",
  D_entry = "D_entry",
  D_out = "D_outcome",
  hcc = "hepatocellular_carcinoma",
  aud = "alcohol_use_disorders",
  cirr = "cirrhosis_any",
  cirr_struct = "cirrhosis",
  decomp = "decompensated_cirrhosis",
  decomp_any = "decompensated_cirrhosis_any",
  liver = "liver_related_risk_factors",
  chB = "chronic_hepatitis_B",
  chC = "chronic_hepatitis_C",
  chD = "chronic_hepatitis_D",
  smoke = "smoking",
  obes = "obesity",
  htn = "hypertension",
  lipid = "hyperlipemia",
  metab = "metabolic_syndrome",
  fdep = "fdep15_Q5",
  cci = "wcci"
)
dt <- fread(PATH)
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
for (v in c(
  "hcc",
  "aud",
  "cirr",
  "cirr_struct",
  "decomp",
  "decomp_any",
  "liver",
  "chB",
  "chC",
  "chD",
  "smoke",
  "obes",
  "htn",
  "lipid",
  "metab",
  "other_liver"
))
if (v %in% names(dt))
  dt[, (v) := as.logical(get(v))]
dt[, sex_f  := as.integer(sexe == 2)]
dt[, fdep_i := as.integer(addNA(factor(fdep)))]
dt[, fu := pmax(as.numeric(as.IDate(D_out) - as.IDate(D_entry)) / 365.25, 1 /
                  365)]
dt[, `:=`(age_entry = as.numeric(age_entry), age_hcc = as.numeric(age_hcc))]
# Canonical restriction, matching Stages A/E.
dt <- dt[is.finite(age_entry) & is.finite(age_hcc) & age_hcc > age_entry]

# Viral cofactor: B, C or D where available.
viral_cols <- intersect(c("chB", "chC", "chD"), names(dt))
dt[, viral := Reduce(`|`, lapply(.SD, function(z)
  z %in% TRUE)), .SDcols = viral_cols]
# metab is read from Stage 0 (single source of truth); fallback below only.
if (!"metab" %in% names(dt)) { dt[, metab := (obes + htn + lipid) >= 2]; warning("metabolic_syndrome missing in file -- regenerate via Stage 0") }

## 1. ONE model: xgboost predicting AUD, DISJOINT leakage-audited features ----
# No aggregate `liver` (avoids splitting SHAP credit with chB/chC/chD/other_liver).
feats <- intersect(
  c(
    "cirr_struct",
    "decomp",
    "chB",
    "chC",
    "chD",
    "other_liver",
    "smoke",
    "obes",
    "htn",
    "lipid",
    "cci",
    "age_entry",
    "fu",
    "fdep_i",
    "sex_f"
  ),
  names(dt)
)
X  <- as.matrix(dt[, lapply(.SD, as.numeric), .SDcols = feats])
y  <- as.numeric(dt$aud)
tr <- sample(nrow(X), min(4e5, nrow(X)))
mod <- xgb.train(
  params = list(
    objective = "binary:logistic",
    eval_metric = "auc",
    max_depth = 4,
    eta = 0.1,
    subsample = 0.7,
    colsample_bytree = 0.7,
    scale_pos_weight = sum(y[tr] == 0) / sum(y[tr] == 1)
  ),
  data = xgb.DMatrix(X[tr, ], label = y[tr]),
  nrounds = 200,
  verbose = 0
)
dt[, pscore := predict(mod, X)]
fwrite(xgb.importance(model = mod),
       file.path(OUTDIR, "stage_d_importance.csv"))

## 2. Hidden sAUD pool, sized within sex; robustness across the band ----------
assign_grp <- function(p) {
  # sets dt$thr and dt$grp in place
  p <- min(max(p, 0.01), 0.99)
  thr_map <- dt[hcc &
                  !aud, .(thr = quantile(pscore, 1 - p)), by = sex_f]
  dt[thr_map, thr := i.thr, on = "sex_f"]
  dt[, grp := factor(
    fcase(
      hcc & aud,
      "Coded AUD",
      hcc & !aud & pscore >= thr,
      "Hidden sAUD",
      hcc & !aud,
      "Residual non-AUD",
      default = NA_character_
    ),
    c("Coded AUD", "Hidden sAUD", "Residual non-AUD")
  )]
  invisible(p)
}

## Pool size for the descriptive characterization is taken across Stage C's
## partially-identified band [drift floor, de-biased pi_C] -- the same band
## Stage E uses for the AF. This is sizing for characterization (age,
## cirrhosis, etc.), not a separate corrected estimate.
band <- tryCatch(
  fread(file.path(OUTDIR, "stage_c_hidden_band.csv")),
  error = function(e) NULL
)
if (!is.null(band)) {
  lo <- mean(band$hidden_lower)
  hi <- mean(band$hidden_pi_C)
} else {
  lo <- 0.20
  hi <- 0.37
}
pis <- sort(unique(round(c(lo, hi), 3)))

cat("\n===== Robustness of the hidden-sAUD phenotype across the band =====\n")
for (p in pis) {
  assign_grp(p)
  cat(sprintf("\n--- threshold pi = %.3f ---\n", p))
  print(dt[!is.na(grp), .(
    n = .N,
    age = as.double(median(age_hcc, na.rm = TRUE)),
    cirr = round(100 * mean(cirr), 1),
    smoke = round(100 * mean(smoke), 1),
    viral = round(100 * mean(viral), 1),
    # metab is read from Stage 0 (single source of truth), not recomputed.
    metab = round(100 * mean(metab), 1)
  ), by = grp])
}
assign_grp(hi)        # operative pool = upper of band (pi_C); Stage E uses the band

## 3. Phenotype profile + VIRAL stratification -------------------------------
bin <- intersect(
  c(
    "cirr",
    "decomp_any",
    "liver",
    "chB",
    "chC",
    "chD",
    "other_liver",
    "smoke",
    "obes",
    "htn",
    "lipid",
    "viral"
  ),
  names(dt)
)
prof <- dt[!is.na(grp), c(.(n = .N, age = sprintf("%.0f [%.0f-%.0f]", median(age_hcc, na.rm = TRUE), quantile(age_hcc, .25, na.rm = TRUE), quantile(age_hcc, .75, na.rm = TRUE))), lapply(.SD, function(z)
                                                               round(100 * mean(z), 1))), by = grp, .SDcols = bin]
cat("\n--- 3-group profile (operative threshold) ---\n")
print(prof)
fwrite(prof, file.path(OUTDIR, "stage_d_profile.csv"))

hid_split <- dt[grp == "Hidden sAUD", .(
  n = .N,
  age = as.double(median(age_hcc, na.rm = TRUE)),
  cirr = round(100 * mean(cirr), 1),
  smoke = round(100 * mean(smoke), 1)
), by = .(viral)][order(viral)]
cat("\n--- Hidden sAUD by viral status (viral+ = alcohol x virus synergy) ---\n")
print(hid_split)

## JOINT cross-tab for interaction-aware AF in Stage E -----------------------
dt[, alc3 := fcase(
  hcc & aud,
  "coded_AUD",
  hcc & !aud & pscore >= thr,
  "hidden_alcohol",
  hcc,
  "no_alcohol_signal",
  default = NA_character_
)]
xtab <- dcast(dt[hcc == TRUE & !is.na(alc3), .N, by = .(alc3, viral)], alc3 ~ viral, value.var = "N")
setnames(xtab,
         c("FALSE", "TRUE"),
         c("viral_neg", "viral_pos"),
         skip_absent = TRUE)
cat("\n--- HCC counts: alcohol status x viral (for shared/interaction AF) ---\n")
print(xtab)
fwrite(xtab, file.path(OUTDIR, "stage_d_alcohol_viral_xtab.csv"))

## 4. SHAP subtypes within hidden sAUD (DISJOINT clinical features) -----------
hs <- which(dt$grp == "Hidden sAUD")
if (length(hs) > 2) {           # kmeans(centers=2) needs STRICTLY more rows
  # than centers (n=2 always errors even though
  # 2 >= 2 "looks" fine; verified empirically).
  sh <- predict(mod, X[hs, ], predcontrib = TRUE)
  sh <- sh[, colnames(sh) != "BIAS", drop = FALSE]
  clin <- intersect(
    c(
      "cirr_struct",
      "decomp",
      "chB",
      "chC",
      "chD",
      "other_liver",
      "smoke",
      "obes",
      "htn",
      "lipid"
    ),
    colnames(sh)
  )
  km <- kmeans(scale(sh[, clin]), centers = 2, nstart = 25)
  
  cl_shap <- as.data.table(sh[, clin])[, lapply(.SD, mean), by = .(cluster = km$cluster)]
  print(cl_shap)
  for (k in sort(unique(km$cluster))) {
    m <- unlist(cl_shap[cluster == k, -"cluster"])
    cat(sprintf(
      "Cluster %d (n=%d): top drivers = %s\n",
      k,
      sum(km$cluster == k),
      paste(names(sort(
        abs(m), decreasing = TRUE
      ))[1:3], collapse = ", ")
    ))
  }
  hd <- dt[hs]
  hd[, cluster := km$cluster]
  cat("\n--- profile per SHAP subtype (viral share shows the synergy group) ---\n")
  print(hd[, .(
    n = .N,
    viral_pct = round(100 * mean(viral), 1),
    cirr = round(100 * mean(cirr), 1),
    smoke = round(100 * mean(smoke), 1),
    age = as.double(median(age_hcc, na.rm = TRUE))
  ), by = cluster][order(cluster)])
  
  long <- melt(
    cl_shap,
    id.vars = "cluster",
    variable.name = "feature",
    value.name = "mean_shap"
  )
  long[, cluster := factor(cluster, labels = paste("Subtype", sort(unique(cluster))))]
  p_sh <- ggplot(long, aes(reorder(feature, mean_shap), mean_shap, fill =
                             cluster)) +
    geom_col(position = "dodge") + coord_flip() +
    scale_fill_viridis_d(end = 0.7, name = NULL) +
    labs(x = NULL, y = "Mean SHAP (push toward AUD)") +
    theme_lancet() + theme(legend.position = "top")
  save_fig(p_sh, "Fig_D_subtypes", width = 170, height = 127)
} else {
  cat(sprintf(
    "\nSHAP subtype clustering SKIPPED: only %d patient(s) in the operative\n",
    length(hs)))
  cat("Hidden sAUD pool -- too few for kmeans(centers=2). Fig_D_subtypes.jpg\n")
  cat("not produced this run. This is a sample-size guard, not an error.\n")
}

## ===========================================================================
## 5. aHR of the sAUD-candidate subgroup vs residual non-AUD
## ---------------------------------------------------------------------------
## NOT imputation: `thr` (operative threshold, set by assign_grp(hi) above)
## and `pscore` are already merged onto the FULL cohort (not just HCC cases),
## so this builds one fixed, deterministic 3-level grouping --
## Coded AUD / Hidden sAUD (score >= thr) / Residual non-AUD (score < thr) --
## and fits a single Cox model comparing observed HCC incidence across these
## three OBSERVED strata. No patient's exposure status is reassigned; we are
## only asking whether the subgroup whose clinical profile crosses the
## threshold ALSO carries elevated, AUD-like outcome risk -- external,
## descriptive validation of the phenotype, exactly as Stage A already does
## for its driver categories. Cirrhosis/liver are not adjusted (mediators),
## matching Stage E's design.
## ===========================================================================
dt[, driver3 := factor(fcase(
  aud,                  "Coded AUD",
  !aud & pscore >= thr,  "Hidden sAUD candidate",
  !aud,                  "Residual non-AUD",
  default =              NA_character_),
  levels = c("Residual non-AUD","Hidden sAUD candidate","Coded AUD"))]
cat("\n--- Cohort-wide N by driver3 (full cohort, not just HCC cases) ---\n")
print(dt[, .N, by = driver3])

## Per-patient export (id, sAUD-candidate flag, raw pscore) for the whole
## Per-patient export for Stage F.
fwrite(dt[, .(id, sAUD_candidate = driver3 == "Hidden sAUD candidate", pscore)],
       file.path(OUTDIR, "stage_d_grp.csv"))

dt[, ev_hcc := as.integer(hcc)]
fit_phen <- coxph(Surv(age_entry, age_hcc, ev_hcc) ~ driver3 + sex_f +
                    fdep_i + ns(cci, 3) + smoke + metab, data = dt)
cf <- coef(fit_phen); v <- vcov(fit_phen)
terms3 <- c("driver3Hidden sAUD candidate", "driver3Coded AUD")
labels3 <- c("Hidden sAUD candidate (vs residual non-AUD)",
             "Coded AUD (vs residual non-AUD)")
hr_phen <- data.table(model = "Unadjusted (cirrhosis/decomp excluded, as mediators)",
                      label = labels3, HR = exp(cf[terms3]),
                      lo95 = exp(cf[terms3] - 1.96*sqrt(diag(v)[terms3])),
                      hi95 = exp(cf[terms3] + 1.96*sqrt(diag(v)[terms3])))

## --- SENSITIVITY: cirrhosis/decompensation ADJUSTED -- the circularity
## check. The classifier's features (cirr, decomp, smoke...) are themselves
## strong HCC risk factors regardless of alcohol etiology, so an elevated
## unadjusted HR for the candidate subgroup could just mean "the model found
## sick cirrhotics", not "the model found hidden drinkers". If the elevated
## HR survives explicit adjustment for cirrhosis/decompensation, that is a
## real, non-circular validation signal; if it collapses, the phenotype
## finding is confounded by liver-disease severity, not alcohol per se. ---
fit_phen_adj <- coxph(Surv(age_entry, age_hcc, ev_hcc) ~ driver3 + sex_f +
                        fdep_i + ns(cci, 3) + smoke + metab + cirr + decomp_any,
                      data = dt)
# Severity adjustment uses etiology-neutral variables (cirrhosis_any,
# decomp_any), consistent with each other. The alcohol-free structural `decomp`
# remains the classifier feature above and must stay alcohol-free.
cfa <- coef(fit_phen_adj); va <- vcov(fit_phen_adj)
hr_phen_adj <- data.table(model = "Sensitivity: adjusted for cirrhosis + decompensation",
                          label = labels3, HR = exp(cfa[terms3]),
                          lo95 = exp(cfa[terms3] - 1.96*sqrt(diag(va)[terms3])),
                          hi95 = exp(cfa[terms3] + 1.96*sqrt(diag(va)[terms3])))
hr_phen <- rbind(hr_phen, hr_phen_adj)
cat("\n================= aHR for HCC, by driver3 (descriptive, no imputation) =================\n")
print(hr_phen)
fwrite(hr_phen, file.path(OUTDIR, "stage_d_HR.csv"))

cand_unadj <- hr_phen[model %like% "Unadjusted" & label %like% "candidate"]
cand_adj   <- hr_phen[model %like% "Sensitivity" & label %like% "candidate"]
cat(sprintf(
  "\nHidden sAUD candidate, UNADJUSTED:           aHR=%.2f [%.2f-%.2f]\n",
  cand_unadj$HR, cand_unadj$lo95, cand_unadj$hi95))
cat(sprintf(
  "Hidden sAUD candidate, cirrhosis/decomp-adjusted: aHR=%.2f [%.2f-%.2f]\n",
  cand_adj$HR, cand_adj$lo95, cand_adj$hi95))
shrink <- 100 * (1 - log(cand_adj$HR) / log(cand_unadj$HR))
cat(sprintf(
  "Shrinkage on the log-HR scale after adjustment: %.0f%%.\n", shrink))
## --- Accumulate key results into the single pipeline JSON -------------------
source("results_json.R")
save_results("stage_d", list(
  phenotype_profile = jdt(prof),
  alcohol_viral_xtab = jdt(xtab),
  cohort_driver3    = jdt(dt[, .N, by = driver3]),
  HR_phenotype      = jdt(hr_phen),
  shrinkage_pct     = round(shrink, 0)
))
