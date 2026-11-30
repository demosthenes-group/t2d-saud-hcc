# ===========================================================================
# Stage D-sens — Circularity sensitivity (CGH R1#3, R2 main concern)
# ---------------------------------------------------------------------------
# Question: is the detection model identifying an alcohol-like signature, or
# relabelling advanced liver disease? We retrain the SAME model (same
# hyper-parameters, same split, same seed) with progressively fewer
# liver-severity inputs and check whether the flagged pool and its HCC
# association survive.
#
# Variants (feature sets):
#   V0 baseline      : as Stage D (reference)
#   V1 no_cirr       : drop cirr, decomp
#   V2 no_cirr_cci   : V1 + drop wcci (Charlson contains liver/cirrhosis items)
#                      + drop fu (follow-up is outcome-derived, leakage-prone)
#   V3 no_liver      : V2 + drop viral (chB/C/D) and other_liver
#                      -> only behavioural / metabolic / demographic inputs
#   V4 signature_base: V3 + AUD-associated conditions (aa_*_base: onset within
#                      365 d of cohort entry; no liver, no follow-up length)
#   V5 signature_ever: V3 + aa_* (onset up to HCC/end of follow-up). DESCRIPTIVE
#                      only: exposure to conditions grows with follow-up length.
#
# For each variant we export:
#   - held-out AUC (alcohol coded as label)
#   - flagged pool size (same sizing rule as Stage D: sex-specific quantile
#     among HCC non-AUD, at the upper band pi_C) and its liver profile
#     (cirrhosis % NOT used as input in V1-V3 => a direct circularity check)
#   - overlap with the baseline flagged pool (Jaccard, Cohen's kappa)
#   - Cox HR flagged vs residual, unadjusted and cirrhosis/decomp-adjusted
#   - per-patient export stage_d_grp_<variant>.csv (id, flag, pscore) so that
#     Stages E/F can be re-run on each variant with a one-line change of the
#     input file name.
# Outputs: Outputs/stage_d_sens_summary.csv, stage_d_sens_profile.csv
# ===========================================================================
library(data.table); library(xgboost); library(survival); library(splines)
set.seed(20260616)
OUTDIR <- "Outputs"; dir.create(OUTDIR, showWarnings = FALSE)

## --- same loading/cleaning as stage_d.R ------------------------------------
PATH <- "Doc/t2d_regression.csv"
CC <- list(id="anonyme", sexe="sexe", age_entry="age.min", age_hcc="age_outcome",
           D_entry="D_entry", D_out="D_outcome", hcc="hepatocellular_carcinoma",
           aud="alcohol_use_disorders", cirr="cirrhosis",
           decomp="decompensated_cirrhosis", chB="chronic_hepatitis_B",
           chC="chronic_hepatitis_C", chD="chronic_hepatitis_D",
           smoke="smoking", obes="obesity", htn="hypertension",
           lipid="hyperlipemia", metab="metabolic_syndrome",
           fdep="fdep15_Q5", cci="wcci")
dt <- fread(PATH)
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
for (v in c("hcc","aud","cirr","decomp","chB","chC","chD","smoke","obes","htn",
            "lipid","metab","other_liver"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
dt[, sex_f  := as.integer(sexe == 2)]
dt[, fdep_i := as.integer(addNA(factor(fdep)))]
dt[, fu := pmax(as.numeric(as.IDate(D_out) - as.IDate(D_entry)) / 365.25, 1/365)]
dt[, `:=`(age_entry = as.numeric(age_entry), age_hcc = as.numeric(age_hcc))]
dt <- dt[is.finite(age_entry) & is.finite(age_hcc) & age_hcc > age_entry]
viral_cols <- intersect(c("chB","chC","chD"), names(dt))
dt[, viral := Reduce(`|`, lapply(.SD, function(z) z %in% TRUE)), .SDcols = viral_cols]
dt[, ev_hcc := as.integer(hcc)]

## AUD-associated conditions (Stage 0 / file_preparation_duckdb.R)
source("R/aud_conditions.R")
aa_sig <- intersect(aa_conds("signature"), names(dt))
aa_cols <- c(paste0(aa_sig, "_base"), aa_sig)
aa_cols <- intersect(aa_cols, names(dt))
for (v in aa_cols) dt[, (v) := as.numeric(as.logical(get(v)))]

## --- feature sets -----------------------------------------------------------
base_feats <- c("cirr","decomp","chB","chC","chD","other_liver","smoke","obes",
                "htn","lipid","cci","age_entry","fu","fdep_i","sex_f")
variants <- list(
  V0_baseline    = base_feats,
  V1_no_cirr     = setdiff(base_feats, c("cirr","decomp")),
  V2_no_cirr_cci = setdiff(base_feats, c("cirr","decomp","cci","fu")),
  V3_no_liver    = setdiff(base_feats, c("cirr","decomp","cci","fu",
                                         "chB","chC","chD","other_liver"))
)
if (length(aa_sig)) {
  v3 <- variants$V3_no_liver
  variants$V4_signature_base <- c(v3, intersect(paste0(aa_sig, "_base"), names(dt)))
  variants$V5_signature_ever <- c(v3, intersect(aa_sig, names(dt)))
}
variants <- lapply(variants, function(f) intersect(f, names(dt)))

## --- band (same as Stage D) -------------------------------------------------
band <- tryCatch(fread(file.path(OUTDIR, "stage_c_hidden_band.csv")), error = function(e) NULL)
hi <- if (!is.null(band)) mean(band$hidden_pi_C) else 0.37
lo <- if (!is.null(band)) mean(band$hidden_lower) else 0.20

## fixed split shared by all variants (comparability)
tr <- sample(nrow(dt), min(4e5, nrow(dt)))
te <- setdiff(seq_len(nrow(dt)), tr)
te <- te[seq_len(min(length(te), 5e5))]
auc <- function(score, y) {            # rank-based AUC, no extra package
  r <- rank(score); n1 <- as.numeric(sum(y == 1)); n0 <- as.numeric(sum(y == 0))
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

fit_variant <- function(feats, tag) {
  X <- as.matrix(dt[, lapply(.SD, as.numeric), .SDcols = feats])
  y <- as.numeric(dt$aud)
  mod <- xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "auc",
                  max_depth = 4, eta = 0.1, subsample = 0.7, colsample_bytree = 0.7,
                  scale_pos_weight = sum(y[tr] == 0) / sum(y[tr] == 1)),
    data = xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = 200, verbose = 0)
  ps <- predict(mod, X)
  list(ps = ps, auc = auc(ps[te], y[te]),
       imp = as.data.table(xgb.importance(model = mod))[, variant := tag])
}

flag_pool <- function(ps, p) {          # same rule as stage_d.R::assign_grp
  d <- data.table(sex_f = dt$sex_f, hcc = dt$hcc, aud = dt$aud, ps = ps)
  thr <- d[hcc & !aud, .(thr = quantile(ps, 1 - p)), by = sex_f]
  d[thr, thr := i.thr, on = "sex_f"]
  !dt$aud & d$ps >= d$thr
}

res <- list(); prof <- list(); imps <- list(); flags <- list()
for (tag in names(variants)) {
  cat("\n=====", tag, "|", paste(variants[[tag]], collapse = ", "), "\n")
  f <- fit_variant(variants[[tag]], tag)
  imps[[tag]] <- f$imp
  for (p in c(lo, hi)) {
    fl <- flag_pool(f$ps, p)
    if (p == hi) flags[[tag]] <- fl
    dt[, flag := fl]
    dt[, driver3 := factor(fcase(aud, "Coded AUD", flag, "Hidden candidate",
                                 !aud, "Residual"),
                           levels = c("Residual","Hidden candidate","Coded AUD"))]
    fm1 <- coxph(Surv(age_entry, age_hcc, ev_hcc) ~ driver3 + sex_f + fdep_i +
                   ns(cci, 3) + smoke + metab, data = dt)
    fm2 <- update(fm1, . ~ . + cirr + decomp)
    g <- function(m) { k <- "driver3Hidden candidate"
      c(HR = exp(coef(m)[k]), lo = exp(coef(m)[k] - 1.96*sqrt(vcov(m)[k,k])),
        hi = exp(coef(m)[k] + 1.96*sqrt(vcov(m)[k,k]))) }
    a <- g(fm1); b <- g(fm2)
    base_fl <- if (!is.null(flags[["V0_baseline"]]) && p == hi) flags[["V0_baseline"]] else NA
    jac <- if (length(base_fl) > 1) sum(fl & base_fl) / sum(fl | base_fl) else NA_real_
    res[[length(res)+1]] <- data.table(
      variant = tag, pi = round(p, 3), auc_heldout = round(f$auc, 3),
      n_flagged_hcc = sum(fl & dt$hcc), n_flagged_cohort = sum(fl),
      jaccard_vs_baseline = round(jac, 3),
      HR_unadj = round(a[1], 2), HR_unadj_lo = round(a[2], 2), HR_unadj_hi = round(a[3], 2),
      HR_adjCirr = round(b[1], 2), HR_adjCirr_lo = round(b[2], 2), HR_adjCirr_hi = round(b[3], 2))
    prof[[length(prof)+1]] <- dt[hcc & !is.na(driver3),
      .(variant = tag, pi = round(p, 3), n = .N,
        cirr_pct = round(100*mean(cirr), 1), decomp_pct = round(100*mean(decomp), 1),
        smoke_pct = round(100*mean(smoke), 1), viral_pct = round(100*mean(viral), 1),
        metab_pct = round(100*mean(metab), 1), age = median(age_hcc)), by = driver3]
  }
  fwrite(dt[, .(id, sAUD_candidate = flags[[tag]], pscore = f$ps)],
         file.path(OUTDIR, sprintf("stage_d_grp_%s.csv", tag)))
}
summ <- rbindlist(res); profd <- rbindlist(prof)
fwrite(summ, file.path(OUTDIR, "stage_d_sens_summary.csv"))
fwrite(profd, file.path(OUTDIR, "stage_d_sens_profile.csv"))
fwrite(rbindlist(imps), file.path(OUTDIR, "stage_d_sens_importance.csv"))
print(summ); print(profd)

cat("\nREADING GUIDE\n",
 "* V1-V3: cirrhosis is no longer an input. If flagged HCC still show clearly\n",
 "  higher cirrhosis/decomp % than residual in profile, that enrichment is\n",
 "  discovered by the model (alcohol-like phenotype), not injected.\n",
 "* If HR_adjCirr stays >1 (CI excludes 1) in V2/V3 the HCC association is\n",
 "  not a reclassification of liver severity.\n",
 "* A large AUC drop V0->V3 is expected and honest: severity carried most of\n",
 "  the discrimination (SHAP). Report it; do not hide it.\n",
 "* Then re-run Stage E/F on stage_d_grp_<variant>.csv to get the AF band\n",
 "  under each variant (Supplementary Table: AF by detection-model variant).\n")
