# ===========================================================================
# Stage D — Phenotype of the flagged (hidden-alcohol candidate) group +
#           Circularity & Early-Onset Sensitivity Suite (Stage D-sens)
# ---------------------------------------------------------------------------
# Primary model (V4b_early_all):
#   - Extrahepatic baseline predictors only (no liver/cirrhosis/CCI, no fu)
#   - 19 continuous early-onset scores (aa_early_*, within <=365d of entry,
#     weighted by age at onset: max(0, (85 - onset_age) / (85 - 18)))
#   - 5-fold stratified out-of-fold XGBoost predictions (zero in-sample leakage)
# In:  Doc/t2d_regression.csv, Outputs/stage_c_hidden_band.csv
# Out: Outputs/stage_d_grp.csv, stage_d_profile.csv, stage_d_HR.csv,
#      stage_d_alcohol_viral_xtab.csv, stage_d_importance.csv,
#      stage_d_subtypes.csv, stage_d_sens_summary.csv, stage_d_sens_profile.csv,
#      stage_d_sens_importance.csv, stage_d_grp_<variant>.csv, Fig_D_subtypes
# ===========================================================================

library(data.table)
library(xgboost)
library(survival)
library(splines)
library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()
source("R/aud_conditions.R")

set.seed(20260616)
OUTDIR <- "Outputs"
FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

## 0. Load & prepare data once -----------------------------------------------
PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id          = "anonyme",
  sexe        = "sexe",
  age_entry   = "age.min",
  age_hcc     = "age_outcome",
  D_entry     = "D_entry",
  D_out       = "D_outcome",
  hcc         = "hepatocellular_carcinoma",
  aud         = "alcohol_use_disorders",
  cirr        = "cirrhosis_any",
  cirr_struct = "cirrhosis",
  decomp      = "decompensated_cirrhosis",
  decomp_any  = "decompensated_cirrhosis_any",
  liver       = "liver_related_risk_factors",
  chB         = "chronic_hepatitis_B",
  chC         = "chronic_hepatitis_C",
  chD         = "chronic_hepatitis_D",
  smoke       = "smoking",
  obes        = "obesity",
  htn         = "hypertension",
  lipid       = "hyperlipemia",
  metab       = "metabolic_syndrome",
  fdep        = "fdep15_Q5",
  cci         = "wcci"
)

dt <- fread(PATH)
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)

bool_cols <- c("hcc", "aud", "cirr", "cirr_struct", "decomp", "decomp_any",
               "liver", "chB", "chC", "chD", "smoke", "obes", "htn",
               "lipid", "metab", "other_liver")
for (v in bool_cols) {
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
}

dt[, sex_f      := as.integer(sexe == 2)]
dt[, fdep_i     := as.integer(addNA(factor(fdep)))]
dt[, entry_year := as.numeric(year(as.IDate(D_entry)))]
dt[, fu         := pmax(as.numeric(as.IDate(D_out) - as.IDate(D_entry)) / 365.25, 1 / 365)]
dt[, `:=`(age_entry = as.numeric(age_entry), age_hcc = as.numeric(age_hcc))]

# Canonical restriction matching Stages A/B/C/E
dt <- dt[is.finite(age_entry) & is.finite(age_hcc) & age_hcc > age_entry]
dt[, ev_hcc := as.integer(hcc)]

viral_cols <- intersect(c("chB", "chC", "chD"), names(dt))
dt[, viral := Reduce(`|`, lapply(.SD, function(z) z %in% TRUE)), .SDcols = viral_cols]

if (!"metab" %in% names(dt)) {
  dt[, metab := (obes + htn + lipid) >= 2]
  warning("metabolic_syndrome missing in file -- regenerate via Stage 0")
}

## Derive baseline & continuous early-onset scores (aa_early_*) --------------
aa_sig   <- intersect(aa_conds("signature"), names(dt))
aa_roots <- sub("^aa_", "", aa_sig)

early_cols <- character(0)
base_cols  <- character(0)
prior_cols <- character(0)

for (r in aa_roots) {
  c_base  <- paste0("aa_", r, "_base")
  c_age   <- paste0("age_aa_", r)
  c_early <- paste0("aa_early_", r)
  c_prior <- paste0("aa_prior_yrs_", r)
  
  if (c_base %in% names(dt)) {
    dt[, (c_base) := as.numeric(as.logical(get(c_base)))]
    base_cols <- c(base_cols, c_base)
    
    onset_age <- if (c_age %in% names(dt)) as.numeric(dt[[c_age]]) else NA_real_
    is_b      <- dt[[c_base]] == 1
    
    # Continuous precocity score: 1 at age <=18, linear decay to 0 at age >=85
    prec <- fifelse(is_b & is.finite(onset_age),
                    pmax(0, (85 - onset_age) / (85 - 18)),
                    fifelse(is_b, 0.25, 0))
    dt[, (c_early) := prec]
    early_cols <- c(early_cols, c_early)
    
    # Prior years before cohort entry (for sensitivity V4e)
    pyrs <- fifelse(is_b & is.finite(onset_age),
                    pmax(0, dt$age_entry - onset_age),
                    0)
    dt[, (c_prior) := pyrs]
    prior_cols <- c(prior_cols, c_prior)
  }
}

## Helper: stratified K-fold out-of-fold XGBoost predictor -------------------
fit_oof_xgb <- function(feats, K = 5L, nrounds = 200L, seed = 20260616L) {
  set.seed(seed)
  X <- as.matrix(dt[, lapply(.SD, as.numeric), .SDcols = feats])
  y <- as.numeric(dt$aud)
  
  folds <- integer(nrow(dt))
  idx1  <- which(y == 1)
  idx0  <- which(y == 0)
  folds[idx1] <- sample(rep(seq_len(K), length.out = length(idx1)))
  folds[idx0] <- sample(rep(seq_len(K), length.out = length(idx0)))
  
  pscore <- numeric(nrow(dt))
  imp_list <- vector("list", K)
  
  for (k in seq_len(K)) {
    va <- which(folds == k)
    tr <- which(folds != k)
    # Cap majority negatives in training fold for speed while keeping all positives
    tr1 <- tr[y[tr] == 1]
    tr0 <- tr[y[tr] == 0]
    if (length(tr0) > 350000L) tr0 <- sample(tr0, 350000L)
    tr_sub <- c(tr1, tr0)
    
    mod_k <- xgb.train(
      params = list(
        objective        = "binary:logistic",
        eval_metric      = "auc",
        max_depth        = 4,
        eta              = 0.1,
        subsample        = 0.7,
        colsample_bytree = 0.7,
        scale_pos_weight = sum(y[tr_sub] == 0) / sum(y[tr_sub] == 1)
      ),
      data    = xgb.DMatrix(X[tr_sub, , drop = FALSE], label = y[tr_sub]),
      nrounds = nrounds,
      verbose = 0
    )
    pscore[va]    <- predict(mod_k, X[va, , drop = FALSE])
    imp_list[[k]] <- as.data.table(xgb.importance(model = mod_k))[, fold := k]
  }
  
  # Fit one full reference model for SHAP decomposition on the selected pool
  tr1_all <- which(y == 1)
  tr0_all <- sample(which(y == 0), min(400000L, sum(y == 0)))
  tr_all  <- c(tr1_all, tr0_all)
  mod_ref <- xgb.train(
    params = list(
      objective        = "binary:logistic",
      eval_metric      = "auc",
      max_depth        = 4,
      eta              = 0.1,
      subsample        = 0.7,
      colsample_bytree = 0.7,
      scale_pos_weight = sum(y[tr_all] == 0) / sum(y[tr_all] == 1)
    ),
    data    = xgb.DMatrix(X[tr_all, , drop = FALSE], label = y[tr_all]),
    nrounds = nrounds,
    verbose = 0
  )
  
  # Rank-based AUC (overflow-safe)
  r  <- frank(pscore, ties.method = "average")
  n1 <- as.numeric(sum(y == 1))
  n0 <- as.numeric(sum(y == 0))
  auc_oof <- (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  
  imp_agg <- rbindlist(imp_list)[, .(
    Gain      = mean(Gain),
    Cover     = mean(Cover),
    Frequency = mean(Frequency)
  ), by = Feature][order(-Gain)]
  
  list(pscore = pscore, auc_oof = auc_oof, imp = imp_agg, mod_ref = mod_ref, X = X)
}

## 1. Primary model: V4b_early_all (5-fold OOF) ------------------------------
feats_primary <- intersect(
  c("smoke", "obes", "htn", "lipid", "age_entry", "fdep_i", "sex_f", "entry_year", early_cols),
  names(dt)
)
cat(sprintf("\nFitting primary 5-fold OOF XGBoost model (V4b_early_all, %d features)...\n",
            length(feats_primary)))
oof_main <- fit_oof_xgb(feats_primary, K = 5L)
dt[, pscore := oof_main$pscore]
cat(sprintf("Primary V4b_early_all 5-fold OOF AUC = %.4f\n", oof_main$auc_oof))
fwrite(oof_main$imp, file.path(OUTDIR, "stage_d_importance.csv"))

## 2. Hidden sAUD pool, sized within sex; robustness across the Stage C band -
assign_grp <- function(p) {
  p <- min(max(p, 0.01), 0.99)
  thr_map <- dt[hcc & !aud, .(thr = quantile(pscore, 1 - p)), by = sex_f]
  dt[thr_map, thr := i.thr, on = "sex_f"]
  dt[, grp := factor(
    fcase(
      hcc & aud,               "Coded AUD",
      hcc & !aud & pscore >= thr, "Hidden sAUD",
      hcc & !aud,              "Residual non-AUD",
      default =                NA_character_
    ),
    levels = c("Coded AUD", "Hidden sAUD", "Residual non-AUD")
  )]
  invisible(p)
}

band <- tryCatch(fread(file.path(OUTDIR, "stage_c_hidden_band.csv")), error = function(e) NULL)
if (!is.null(band)) {
  lo <- mean(band$hidden_lower)
  hi <- mean(band$hidden_pi_C)
} else {
  lo <- 0.20
  hi <- 0.37
}
pis <- sort(unique(round(c(lo, hi), 3)))

cat("\n===== Robustness of the hidden-sAUD phenotype across the Stage C band =====\n")
for (p in pis) {
  assign_grp(p)
  cat(sprintf("\n--- threshold pi = %.3f ---\n", p))
  print(dt[!is.na(grp), .(
    n     = .N,
    age   = as.double(median(age_hcc, na.rm = TRUE)),
    cirr  = round(100 * mean(cirr), 1),
    smoke = round(100 * mean(smoke), 1),
    viral = round(100 * mean(viral), 1),
    metab = round(100 * mean(metab), 1)
  ), by = grp])
}
assign_grp(hi)  # operative pool = upper of band (pi_C); Stage E uses the full band

## 3. Phenotype profile + VIRAL stratification -------------------------------
bin <- intersect(
  c("cirr", "decomp_any", "liver", "chB", "chC", "chD", "other_liver",
    "smoke", "obes", "htn", "lipid", "metab", "viral"),
  names(dt)
)
prof <- dt[!is.na(grp), c(
  .(n   = .N,
    age = sprintf("%.0f [%.0f-%.0f]",
                  median(age_hcc, na.rm = TRUE),
                  quantile(age_hcc, .25, na.rm = TRUE),
                  quantile(age_hcc, .75, na.rm = TRUE))),
  lapply(.SD, function(z) round(100 * mean(z), 1))
), by = grp, .SDcols = bin]

cat("\n--- 3-group profile (operative threshold) ---\n")
print(prof)
fwrite(prof, file.path(OUTDIR, "stage_d_profile.csv"))

hid_split <- dt[grp == "Hidden sAUD", .(
  n     = .N,
  age   = as.double(median(age_hcc, na.rm = TRUE)),
  cirr  = round(100 * mean(cirr), 1),
  smoke = round(100 * mean(smoke), 1)
), by = .(viral)][order(viral)]
cat("\n--- Hidden sAUD by viral status (viral+ = alcohol x virus synergy) ---\n")
print(hid_split)

## JOINT cross-tab for interaction-aware AF in Stage E -----------------------
dt[, alc3 := fcase(
  hcc & aud,                  "coded_AUD",
  hcc & !aud & pscore >= thr, "hidden_alcohol",
  hcc,                        "no_alcohol_signal",
  default =                   NA_character_
)]
xtab <- dcast(dt[hcc == TRUE & !is.na(alc3), .N, by = .(alc3, viral)], alc3 ~ viral, value.var = "N")
setnames(xtab, c("FALSE", "TRUE"), c("viral_neg", "viral_pos"), skip_absent = TRUE)
cat("\n--- HCC counts: alcohol status x viral (for shared/interaction AF) ---\n")
print(xtab)
fwrite(xtab, file.path(OUTDIR, "stage_d_alcohol_viral_xtab.csv"))

## 4. SHAP subtypes within hidden sAUD (unscaled SHAP, non-zero variance) ----
hs <- which(dt$grp == "Hidden sAUD")
subtypes_tab <- NULL
if (length(hs) > 2) {
  sh <- predict(oof_main$mod_ref, oof_main$X[hs, , drop = FALSE], predcontrib = TRUE)
  sh <- sh[, colnames(sh) != "BIAS", drop = FALSE]
  
  # Clinical & early-onset extrahepatic features (exclude demographic controls)
  clin <- intersect(c("smoke", "obes", "htn", "lipid", early_cols), colnames(sh))
  nzv  <- clin[vapply(clin, function(cc) sd(sh[, cc]) > 1e-8, logical(1))]
  
  # Raw SHAP values are already in log-odds units -> do NOT scale()
  km <- kmeans(sh[, nzv, drop = FALSE], centers = 2, nstart = 25)
  
  cl_shap <- as.data.table(sh[, nzv, drop = FALSE])[, lapply(.SD, mean), by = .(cluster = km$cluster)]
  for (k in sort(unique(km$cluster))) {
    m <- unlist(cl_shap[cluster == k, -"cluster"])
    cat(sprintf(
      "Cluster %d (n=%d): top SHAP drivers = %s\n",
      k,
      sum(km$cluster == k),
      paste(names(sort(abs(m), decreasing = TRUE))[1:min(4, length(m))], collapse = ", ")
    ))
  }
  
  hd <- dt[hs]
  hd[, cluster := km$cluster]
  subtypes_tab <- hd[, .(
    n         = .N,
    viral_pct = round(100 * mean(viral), 1),
    cirr      = round(100 * mean(cirr), 1),
    smoke     = round(100 * mean(smoke), 1),
    metab     = round(100 * mean(metab), 1),
    age       = as.double(median(age_hcc, na.rm = TRUE))
  ), by = cluster][order(cluster)]
  
  cat("\n--- Profile per SHAP subtype ---\n")
  print(subtypes_tab)
  fwrite(subtypes_tab, file.path(OUTDIR, "stage_d_subtypes.csv"))
  
  # Plot top 12 features by max |mean_shap| across subtypes
  top_f <- names(sort(vapply(nzv, function(cc) max(abs(cl_shap[[cc]])), numeric(1)),
                      decreasing = TRUE))[seq_len(min(12, length(nzv)))]
  long <- melt(cl_shap[, c("cluster", top_f), with = FALSE],
               id.vars = "cluster", variable.name = "feature", value.name = "mean_shap")
  long[, cluster := factor(cluster, labels = paste("Subtype", sort(unique(cluster))))]
  
  p_sh <- ggplot(long, aes(reorder(feature, mean_shap), mean_shap, fill = cluster)) +
    geom_col(position = "dodge") +
    coord_flip() +
    scale_fill_viridis_d(end = 0.7, name = NULL) +
    labs(x = NULL, y = "Mean SHAP (log-odds push toward AUD)") +
    theme_lancet() +
    theme(legend.position = "top")
  save_fig(p_sh, "Fig_D_subtypes", width = 170, height = 127)
} else {
  cat(sprintf("\nSHAP subtype clustering SKIPPED: only %d patient(s) in Hidden sAUD.\n", length(hs)))
}

## 5. aHR of the sAUD-candidate subgroup vs residual non-AUD -----------------
dt[, driver3 := factor(fcase(
  aud,                   "Coded AUD",
  !aud & pscore >= thr,  "Hidden sAUD candidate",
  !aud,                  "Residual non-AUD",
  default =              NA_character_
), levels = c("Residual non-AUD", "Hidden sAUD candidate", "Coded AUD"))]

cat("\n--- Cohort-wide N by driver3 (full cohort, not just HCC cases) ---\n")
print(dt[, .N, by = driver3])

# Per-patient OOF export for Stage F
fwrite(dt[, .(id, sAUD_candidate = driver3 == "Hidden sAUD candidate", pscore)],
       file.path(OUTDIR, "stage_d_grp.csv"))

fit_phen <- coxph(Surv(age_entry, age_hcc, ev_hcc) ~ driver3 + sex_f +
                    fdep_i + ns(cci, 3) + smoke + metab, data = dt)
cf <- coef(fit_phen); v <- vcov(fit_phen)
terms3  <- c("driver3Hidden sAUD candidate", "driver3Coded AUD")
labels3 <- c("Hidden sAUD candidate (vs residual non-AUD)",
             "Coded AUD (vs residual non-AUD)")
hr_phen <- data.table(
  model = "Unadjusted (cirrhosis/decomp excluded, as mediators)",
  label = labels3,
  HR    = exp(cf[terms3]),
  lo95  = exp(cf[terms3] - 1.96 * sqrt(diag(v)[terms3])),
  hi95  = exp(cf[terms3] + 1.96 * sqrt(diag(v)[terms3]))
)

fit_phen_adj <- coxph(Surv(age_entry, age_hcc, ev_hcc) ~ driver3 + sex_f +
                        fdep_i + ns(cci, 3) + smoke + metab + cirr + decomp_any,
                      data = dt)
cfa <- coef(fit_phen_adj); va <- vcov(fit_phen_adj)
hr_phen_adj <- data.table(
  model = "Sensitivity: adjusted for cirrhosis + decompensation",
  label = labels3,
  HR    = exp(cfa[terms3]),
  lo95  = exp(cfa[terms3] - 1.96 * sqrt(diag(va)[terms3])),
  hi95  = exp(cfa[terms3] + 1.96 * sqrt(diag(va)[terms3]))
)
hr_phen <- rbind(hr_phen, hr_phen_adj)

cat("\n================= aHR for HCC, by driver3 (5-fold OOF) =================\n")
print(hr_phen)
fwrite(hr_phen, file.path(OUTDIR, "stage_d_HR.csv"))

cand_unadj <- hr_phen[model %like% "Unadjusted" & label %like% "candidate"]
cand_adj   <- hr_phen[model %like% "Sensitivity" & label %like% "candidate"]
cat(sprintf("\nHidden sAUD candidate, UNADJUSTED:                aHR=%.2f [%.2f-%.2f]\n",
            cand_unadj$HR, cand_unadj$lo95, cand_unadj$hi95))
cat(sprintf("Hidden sAUD candidate, cirrhosis/decomp-adjusted: aHR=%.2f [%.2f-%.2f]\n",
            cand_adj$HR, cand_adj$lo95, cand_adj$hi95))

shrink <- if (cand_unadj$HR > 1 && cand_adj$HR > 0) {
  100 * (1 - log(cand_adj$HR) / log(cand_unadj$HR))
} else {
  NA_real_
}
cat(sprintf("Shrinkage on the log-HR scale after adjustment: %s%%.\n",
            ifelse(is.na(shrink), "NA", round(shrink, 0))))

# Free primary matrices before sensitivity loop
rm(oof_main); gc(verbose = FALSE)

# ===========================================================================
# 6. Stage D-sens — Circularity & Early-Onset Sensitivity Suite
# ===========================================================================
cat("\n================ RUNNING STAGE D-SENSITIVITY SUITE ================\n")

base_feats <- c("cirr_struct", "decomp", "chB", "chC", "chD", "other_liver",
                "smoke", "obes", "htn", "lipid", "cci", "age_entry",
                "fu", "fdep_i", "sex_f")

variants <- list(
  V0_baseline        = base_feats,
  V1_no_cirr         = setdiff(base_feats, c("cirr_struct", "decomp")),
  V2_no_cirr_cci     = setdiff(base_feats, c("cirr_struct", "decomp", "cci", "fu")),
  V3_no_liver        = setdiff(base_feats, c("cirr_struct", "decomp", "cci", "fu",
                                             "chB", "chC", "chD", "other_liver")),
  V4_bool_base       = c("smoke", "obes", "htn", "lipid", "age_entry", "fdep_i", "sex_f", "entry_year", base_cols),
  V4b_early_all      = feats_primary,
  V4e_pure_aa_no_smk = c("age_entry", "fdep_i", "sex_f", "entry_year", early_cols, prior_cols)
)
variants <- lapply(variants, function(f) intersect(f, names(dt)))

# Shared holdout split for fast apples-to-apples variant comparison
set.seed(20260616)
tr_s <- sample(nrow(dt), min(400000L, nrow(dt)))
te_s <- setdiff(seq_len(nrow(dt)), tr_s)
te_s <- te_s[seq_len(min(length(te_s), 500000L))]

calc_auc_fast <- function(score, y) {
  r  <- frank(score, ties.method = "average")
  n1 <- as.numeric(sum(y == 1))
  n0 <- as.numeric(sum(y == 0))
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

fit_variant <- function(feats, tag) {
  Xs <- as.matrix(dt[, lapply(.SD, as.numeric), .SDcols = feats])
  ys <- as.numeric(dt$aud)
  mod <- xgb.train(
    params = list(
      objective        = "binary:logistic",
      eval_metric      = "auc",
      max_depth        = 4,
      eta              = 0.1,
      subsample        = 0.7,
      colsample_bytree = 0.7,
      scale_pos_weight = sum(ys[tr_s] == 0) / sum(ys[tr_s] == 1)
    ),
    data    = xgb.DMatrix(Xs[tr_s, , drop = FALSE], label = ys[tr_s]),
    nrounds = 200,
    verbose = 0
  )
  ps <- predict(mod, Xs)
  list(
    ps  = ps,
    auc = calc_auc_fast(ps[te_s], ys[te_s]),
    imp = as.data.table(xgb.importance(model = mod))[, variant := tag]
  )
}

flag_pool <- function(ps, p) {
  d <- data.table(sex_f = dt$sex_f, hcc = dt$hcc, aud = dt$aud, ps = ps)
  thr_v <- d[hcc & !aud, .(thr = quantile(ps, 1 - p)), by = sex_f]
  d[thr_v, thr := i.thr, on = "sex_f"]
  !dt$aud & d$ps >= d$thr
}

res <- list(); prof_s <- list(); imps <- list(); flags <- list()
for (tag in names(variants)) {
  cat("\n=====", tag, "|", length(variants[[tag]]), "features =====\n")
  f <- fit_variant(variants[[tag]], tag)
  imps[[tag]] <- f$imp
  
  for (p in c(lo, hi)) {
    fl <- flag_pool(f$ps, p)
    if (p == hi) flags[[tag]] <- fl
    dt[, flag := fl]
    dt[, driver3_s := factor(fcase(
      aud,  "Coded AUD",
      flag, "Hidden candidate",
      !aud, "Residual"
    ), levels = c("Residual", "Hidden candidate", "Coded AUD"))]
    
    fm1 <- coxph(Surv(age_entry, age_hcc, ev_hcc) ~ driver3_s + sex_f + fdep_i +
                   ns(cci, 3) + smoke + metab, data = dt)
    fm2 <- update(fm1, . ~ . + cirr + decomp_any)
    
    g <- function(m) {
      k <- "driver3_sHidden candidate"
      c(HR = exp(coef(m)[k]),
        lo = exp(coef(m)[k] - 1.96 * sqrt(vcov(m)[k, k])),
        hi = exp(coef(m)[k] + 1.96 * sqrt(vcov(m)[k, k])))
    }
    a <- g(fm1); b <- g(fm2)
    
    ref_fl <- if (!is.null(flags[["V4b_early_all"]]) && p == hi) flags[["V4b_early_all"]] else NA
    jac    <- if (length(ref_fl) > 1) sum(fl & ref_fl) / sum(fl | ref_fl) else NA_real_
    
    res[[length(res) + 1]] <- data.table(
      variant             = tag,
      pi                  = round(p, 3),
      auc_heldout         = round(f$auc, 4),
      n_flagged_hcc       = sum(fl & dt$hcc),
      n_flagged_cohort    = sum(fl),
      jaccard_vs_primary  = round(jac, 3),
      HR_unadj            = round(a[1], 2),
      HR_unadj_lo         = round(a[2], 2),
      HR_unadj_hi         = round(a[3], 2),
      HR_adjCirr          = round(b[1], 2),
      HR_adjCirr_lo       = round(b[2], 2),
      HR_adjCirr_hi       = round(b[3], 2)
    )
    
    prof_s[[length(prof_s) + 1]] <- dt[hcc & !is.na(driver3_s), .(
      variant    = tag,
      pi         = round(p, 3),
      n          = .N,
      cirr_pct   = round(100 * mean(cirr), 1),
      decomp_pct = round(100 * mean(decomp_any), 1),
      smoke_pct  = round(100 * mean(smoke), 1),
      viral_pct  = round(100 * mean(viral), 1),
      metab_pct  = round(100 * mean(metab), 1),
      age        = as.double(median(age_hcc, na.rm = TRUE))
    ), by = driver3_s]
  }
  
  fwrite(dt[, .(id, sAUD_candidate = flags[[tag]], pscore = f$ps)],
         file.path(OUTDIR, sprintf("stage_d_grp_%s.csv", tag)))
}

summ  <- rbindlist(res)
profd <- rbindlist(prof_s)
fwrite(summ, file.path(OUTDIR, "stage_d_sens_summary.csv"))
fwrite(profd, file.path(OUTDIR, "stage_d_sens_profile.csv"))
fwrite(rbindlist(imps), file.path(OUTDIR, "stage_d_sens_importance.csv"))
print(summ)

## 7. Accumulate all Stage D & D-sens results into pipeline JSON -------------
source("R/results_json.R")
save_results("stage_d", list(
  primary_model      = "V4b_early_all (5-fold OOF)",
  auc_oof            = round(dt[, {
    r <- frank(pscore, ties.method = "average")
    n1 <- as.numeric(sum(aud == 1))
    n0 <- as.numeric(sum(aud == 0))
    (sum(r[aud == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }], 4),
  feature_importance = jdt(fread(file.path(OUTDIR, "stage_d_importance.csv"))),
  phenotype_profile  = jdt(prof),
  alcohol_viral_xtab = jdt(xtab),
  cohort_driver3     = jdt(dt[, .N, by = driver3]),
  HR_phenotype       = jdt(hr_phen),
  shrinkage_pct      = round(shrink, 0),
  shap_subtypes      = if (!is.null(subtypes_tab)) jdt(subtypes_tab) else NULL,
  sens_summary       = jdt(summ),
  sens_profile       = jdt(profd)
))