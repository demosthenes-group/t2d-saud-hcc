#!/usr/bin/env Rscript
# ==============================================================================
# TEST DE LA SIGNATURE sAUD PAR ÂGE À L'ONSET (PRÉCOCITÉ À LA BASELINE)
# Objectif : Comparer l'encodage booléen (V4) vs l'âge au début (V4b/V4c/V4d)
#            sans circularité hépatique et sans biais de durée de suivi.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(xgboost)
  library(survival)
})

set.seed(2026)

PATH_DATA <- "Doc/t2d_regression.csv"
hdr <- names(fread(PATH_DATA, nrows = 0))

aa_roots <- c(
  "acute_pancreatitis", "chronic_pancreatitis", "pancreatic_cancer",
  "head_neck_cancer", "larynx_cancer", "oesophageal_cancer",
  "colorectal_cancer", "breast_cancer",
  "ischaemic_heart_disease", "congestive_heart_failure",
  "atrial_fibrillation", "ischaemic_stroke", "haemorrhagic_stroke",
  "dementia", "pneumococcal_pneumonia", "tuberculosis",
  "injury_nonintentional", "injury_selfharm", "injury_intentional_other"
)

aa_base_cols <- paste0("aa_", aa_roots, "_base")
aa_age_cols  <- paste0("age_aa_", aa_roots)

cat(sprintf("Colonnes age_aa_* trouvées : %d / %d\n",
            sum(aa_age_cols %in% hdr), length(aa_roots)))

base_cols <- c(
  "anonyme", "sexe", "age.min", "age_outcome", "D_entry", "D_outcome",
  "hepatocellular_carcinoma", "alcohol_use_disorders",
  "cirrhosis", "cirrhosis_any",
  "decompensated_cirrhosis", "decompensated_cirrhosis_any",
  "chronic_hepatitis_B", "chronic_hepatitis_C", "chronic_hepatitis_D",
  "other_cause_of_chronic_liver_disease",
  "smoking", "obesity", "hypertension", "hyperlipemia", "metabolic_syndrome",
  "fdep15_Q5", "wcci"
)

cols_to_read <- intersect(unique(c(base_cols, aa_base_cols, aa_age_cols)), hdr)
dt <- fread(PATH_DATA, select = cols_to_read)
setnames(dt, "anonyme", "id", skip_absent = TRUE)

dt[, age_entry := as.numeric(age.min)]
dt[, age_out   := as.numeric(age_outcome)]
dt <- dt[!is.na(age_entry) & !is.na(age_out) & age_out > age_entry & !is.na(fdep15_Q5)]

to_num <- function(x) as.integer(as.logical(x))
dt[, `:=`(
  aud         = as.logical(alcohol_use_disorders),
  ev_hcc      = to_num(hepatocellular_carcinoma),
  cirr_any    = to_num(cirrhosis_any),
  decomp_any  = to_num(decompensated_cirrhosis_any),
  viral       = to_num(chronic_hepatitis_B | chronic_hepatitis_C | chronic_hepatitis_D),
  other_liver = to_num(other_cause_of_chronic_liver_disease),
  smoke       = to_num(smoking),
  obes        = to_num(obesity),
  htn         = to_num(hypertension),
  lipid       = to_num(hyperlipemia),
  metab       = to_num(metabolic_syndrome),
  sex_num     = as.integer(sexe %in% c(1, "1", "M", "Male", "H", "Homme")),
  fdep_i      = as.integer(fdep15_Q5)
)]

# Construction des scores de précocité et d'ancienneté à la baseline
early_vars <- character(0)
prior_vars <- character(0)
raw_base_vars <- character(0)

for (r in aa_roots) {
  c_base <- paste0("aa_", r, "_base")
  c_age  <- paste0("age_aa_", r)
  if (!all(c(c_base, c_age) %in% names(dt))) next
  
  dt[, (c_base) := to_num(get(c_base))]
  raw_base_vars <- c(raw_base_vars, c_base)
  onset_age <- as.numeric(dt[[c_age]])
  
  c_early <- paste0("aa_early_", r)
  dt[, (c_early) := fifelse(
    get(c_base) == 1L & !is.na(onset_age),
    pmax(0, pmin(1, (85 - onset_age) / (85 - 18))),
    0
  )]
  early_vars <- c(early_vars, c_early)
  
  c_prior <- paste0("aa_prior_yrs_", r)
  dt[, (c_prior) := fifelse(
    get(c_base) == 1L & !is.na(onset_age),
    pmax(0, dt$age_entry - onset_age + 1),
    0
  )]
  prior_vars <- c(prior_vars, c_prior)
}

# Audit OR < 60 ans vs >= 60 ans
cat("\n=== AUDIT DES OR POUR L'AUD SELON L'ÂGE À L'ONSET (< 60 vs >= 60 ans) ===\n")
thr_60 <- (85 - 60) / (85 - 18)
audit_dt <- rbindlist(lapply(aa_roots, function(r) {
  c_base  <- paste0("aa_", r, "_base")
  c_early <- paste0("aa_early_", r)
  if (!c_base %in% names(dt)) return(NULL)
  
  is_present <- dt[[c_base]] == 1L
  is_early   <- is_present & (dt[[c_early]] >= thr_60)
  is_late    <- is_present & (dt[[c_early]] < thr_60)
  
  n_aud_0 <- as.numeric(sum(dt$aud & !is_present)); n_no_0 <- as.numeric(sum(!dt$aud & !is_present))
  n_aud_e <- as.numeric(sum(dt$aud & is_early));    n_no_e <- as.numeric(sum(!dt$aud & is_early))
  n_aud_l <- as.numeric(sum(dt$aud & is_late));     n_no_l <- as.numeric(sum(!dt$aud & is_late))
  
  or_early <- if (n_no_e > 0 && n_aud_0 > 0) (n_aud_e / n_no_e) / (n_aud_0 / n_no_0) else NA_real_
  or_late  <- if (n_no_l > 0 && n_aud_0 > 0) (n_aud_l / n_no_l) / (n_aud_0 / n_no_0) else NA_real_
  
  data.table(
    pathology           = r,
    n_cases_base        = sum(is_present),
    pct_early_lt60      = round(100 * sum(is_early) / pmax(1, sum(is_present)), 1),
    OR_crude_early_lt60 = round(or_early, 2),
    OR_crude_late_ge60  = round(or_late, 2),
    ratio_early_vs_late = round(or_early / or_late, 2)
  )
}))[order(-OR_crude_early_lt60)]
print(audit_dt)

# Sélection des 11 marqueurs spécifiques (OR global >= 1.5) pour tester la signature épurée
spec_roots <- audit_dt[OR_crude_late_ge60 >= 1.5 | OR_crude_early_lt60 >= 2.0, pathology]
spec_early <- paste0("aa_early_", spec_roots)
spec_prior <- paste0("aa_prior_yrs_", spec_roots)

variants <- list(
  V3_no_liver         = c("smoke", "obes", "htn", "lipid", "age_entry", "fdep_i", "sex_num"),
  V4_bool_base        = c("smoke", "obes", "htn", "lipid", "age_entry", "fdep_i", "sex_num", raw_base_vars),
  V4b_early_all       = c("smoke", "obes", "htn", "lipid", "age_entry", "fdep_i", "sex_num", early_vars),
  V4c_bool_plus_early = c("smoke", "obes", "htn", "lipid", "age_entry", "fdep_i", "sex_num",
                          raw_base_vars, early_vars, prior_vars),
  V4d_early_specific  = c("smoke", "age_entry", "fdep_i", "sex_num", spec_early, spec_prior),
  V4e_pure_aa_no_smk  = c("age_entry", "fdep_i", "sex_num", early_vars, prior_vars)
)

idx_pos <- which(dt$aud)
idx_neg <- which(!dt$aud)
tr_idx  <- c(sample(idx_pos, floor(0.7 * length(idx_pos))),
             sample(idx_neg, min(350000L, floor(0.7 * length(idx_neg)))))
val_idx <- setdiff(seq_len(nrow(dt)), tr_idx)

calc_auc <- function(y, p) {
  r <- frank(p, ties.method = "average")
  n1 <- as.numeric(sum(y == 1L))
  n0 <- as.numeric(sum(y == 0L))
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

res_summary <- list()

for (vname in names(variants)) {
  feats <- variants[[vname]]
  X_all <- as.matrix(dt[, ..feats])
  
  dtrain <- xgb.DMatrix(data = X_all[tr_idx, , drop = FALSE], label = as.integer(dt$aud[tr_idx]))
  dval   <- xgb.DMatrix(data = X_all[val_idx, , drop = FALSE], label = as.integer(dt$aud[val_idx]))
  
  mod <- xgb.train(
    params = list(
      objective = "binary:logistic",
      eval_metric = "auc",
      max_depth = 4,
      eta = 0.08,
      subsample = 0.8,
      colsample_bytree = 0.8,
      nthread = max(1L, parallel::detectCores() - 1L)
    ),
    data = dtrain,
    nrounds = 180,
    evals = list(val = dval),
    early_stopping_rounds = 20,
    verbose = 0
  )
  
  ps <- predict(mod, X_all)
  auc_val <- calc_auc(as.integer(dt$aud[val_idx]), ps[val_idx])
  nonaud_hcc <- which(!dt$aud & dt$ev_hcc == 1L)
  
  for (pi_thr in c(0.111, 0.446)) {
    q_cut <- quantile(ps[nonaud_hcc], probs = 1 - pi_thr, na.rm = TRUE)
    cand  <- (!dt$aud) & (ps >= q_cut)
    
    grp3 <- factor(fcase(
      dt$aud, "Coded AUD",
      cand,   "Hidden candidate",
      default = "Residual"
    ), levels = c("Residual", "Hidden candidate", "Coded AUD"))
    
    fit_adj <- coxph(
      Surv(age_entry, age_out, ev_hcc) ~ grp3 + sex_num + fdep_i + viral + other_liver +
        smoke + metab + cirr_any + decomp_any,
      data = dt
    )
    s_adj <- summary(fit_adj)$conf.int["grp3Hidden candidate", ]
    
    hcc_cand <- which(dt$ev_hcc == 1L & grp3 == "Hidden candidate")
    hcc_res  <- which(dt$ev_hcc == 1L & grp3 == "Residual")
    
    res_summary[[length(res_summary) + 1L]] <- data.table(
      variant       = vname,
      pi            = pi_thr,
      auc_heldout   = round(auc_val, 4),
      cirr_cand_pct = round(100 * mean(dt$cirr_any[hcc_cand]), 1),
      cirr_res_pct  = round(100 * mean(dt$cirr_any[hcc_res]), 1),
      cirr_enrich   = round(100 * (mean(dt$cirr_any[hcc_cand]) - mean(dt$cirr_any[hcc_res])), 1),
      smoke_cand    = round(100 * mean(dt$smoke[hcc_cand]), 1),
      HR_adjCirr    = round(s_adj[1], 2),
      HR_lo95       = round(s_adj[3], 2),
      HR_hi95       = round(s_adj[4], 2)
    )
  }
  
  imp <- xgb.importance(feature_names = feats, model = mod)
  cat(sprintf("\n--- Top 8 variables (%s | AUC val = %.4f) ---\n", vname, auc_val))
  print(head(imp[, .(Feature, Gain = round(Gain, 4))], 8))
}

cat("\n================ SYNTHÈSE COMPARATIVE DES SIGNATURES ================\n")
print(rbindlist(res_summary))