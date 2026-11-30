# ===========================================================================
# Stage E (v2.2) — Corrected alcohol-attributable fraction of HCC + aHR table
# ---------------------------------------------------------------------------
# Multiple-imputation (MI) engine for the unobserved exposure (hidden AUD
# status among uncoded patients), ranked by the detection propensity model
# and anchored to Stage C's drift floor:
#  (1) Imputes on the DE-BIASED posterior for an uncoded case:
#        P(true AUD | s=0, x) = ehat*(1-c) / (c*(1-ehat))
#  (2) LOWER bound anchored to Stage C's drift floor (total imputed mass = floor).
#  (3) UPPER bound uses the unscaled de-biased PU posterior.
#  (4) Headline interval = partial-identification BAND [lower, upper];
#      within-bound MC/subsample noise reported as mc_sd.
#  (5) Adjusted HRs pooled across M draws via Rubin's (1987) rules.
#
# Default detection model: V4b_early_all (extrahepatic baseline + 19 early-onset
# scores aa_early_*, zero liver leakage, zero follow-up length leakage).
# Override via: STAGE_VARIANT=V0_baseline Rscript stage_e.R
# ===========================================================================

library(data.table)
library(survival)
library(splines)
library(ggplot2)
source("theme_lancet.R")
source("R/aud_conditions.R")

set.seed(20260616)
OUTDIR <- "Outputs"
FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

VALID_VARIANTS <- c(
  "V4b_early_all", "V4_bool_base", "V4e_pure_aa_no_smk",
  "V3_no_liver", "V2_no_cirr_cci", "V1_no_cirr", "V0_baseline",
  "V5_signature_ever"
)
VARIANT <- Sys.getenv("STAGE_VARIANT", "V4b_early_all")
stopifnot(VARIANT %in% VALID_VARIANTS)
SFX <- if (VARIANT == "V4b_early_all") "" else paste0("_", VARIANT)
cat("Stage E detection-model variant:", VARIANT, "\n")

PATH     <- "Doc/t2d_regression.csv"
M        <- 20
SAMPLE_N <- 5e5

## 1. Load & prepare data ----------------------------------------------------
CC <- list(
  id        = "anonyme",
  sexe      = "sexe",
  age_entry = "age.min",
  age_out   = "age_outcome",
  D_entry   = "D_entry",
  D_out     = "D_outcome",
  hcc       = "hepatocellular_carcinoma",
  aud       = "alcohol_use_disorders",
  cirr      = "cirrhosis",
  liver     = "liver_related_risk_factors",
  chB       = "chronic_hepatitis_B",
  chC       = "chronic_hepatitis_C",
  chD       = "chronic_hepatitis_D",
  smoke     = "smoking",
  obes      = "obesity",
  htn       = "hypertension",
  lipid     = "hyperlipemia",
  metab     = "metabolic_syndrome",
  fdep      = "fdep15_Q5",
  cci       = "wcci",
  death     = "death"
)

dt <- fread(PATH)
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)

for (v in c("hcc", "aud", "cirr", "liver", "chB", "chC", "chD",
            "smoke", "obes", "htn", "lipid", "metab", "death")) {
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
}

dt[, sex_f      := as.integer(sexe == 2)]
dt[, fdep_i     := as.integer(addNA(factor(fdep)))]
dt[, entry_year := as.numeric(year(as.IDate(D_entry)))]

if (!"metab" %in% names(dt)) {
  dt[, metab := (obes + htn + lipid) >= 2]
  warning("metabolic_syndrome missing in file -- regenerate via Stage 0")
}

dt[, fu := pmax(as.numeric(as.IDate(D_out) - as.IDate(D_entry)) / 365.25, 1 / 365)]
vcol <- intersect(c("chB", "chC", "chD"), names(dt))
dt[, viral := Reduce(`|`, lapply(.SD, function(z) z %in% TRUE)), .SDcols = vcol]
dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out))]

# Canonical restriction matching Stages A/B/C/D
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]
dt[, ev_hcc := as.integer(hcc)]

## Derive baseline & continuous early-onset scores (aa_early_*) --------------
aa_sig   <- intersect(aa_conds("signature"), names(dt))
aa_roots <- sub("^aa_", "", aa_sig)

early_cols <- character(0)
base_cols  <- character(0)
ever_cols  <- character(0)

for (r in aa_roots) {
  c_ever  <- paste0("aa_", r)
  c_base  <- paste0("aa_", r, "_base")
  c_age   <- paste0("age_aa_", r)
  c_early <- paste0("aa_early_", r)
  
  if (c_ever %in% names(dt)) {
    dt[, (c_ever) := as.numeric(as.logical(get(c_ever)))]
    ever_cols <- c(ever_cols, c_ever)
  }
  if (c_base %in% names(dt)) {
    dt[, (c_base) := as.numeric(as.logical(get(c_base)))]
    base_cols <- c(base_cols, c_base)
    
    onset_age <- if (c_age %in% names(dt)) as.numeric(dt[[c_age]]) else NA_real_
    is_b      <- dt[[c_base]] == 1
    prec      <- fifelse(is_b & is.finite(onset_age),
                         pmax(0, (85 - onset_age) / (85 - 18)),
                         fifelse(is_b, 0.25, 0))
    dt[, (c_early) := prec]
    early_cols <- c(early_cols, c_early)
  }
}

## 2. Propensity -> DE-BIASED hidden-alcohol posterior -----------------------
filter_min_carriers <- function(cols, min_n = 50L) {
  cols <- intersect(cols, names(dt))
  cols[vapply(cols, function(z) sum(dt[[z]] > 0, na.rm = TRUE) >= min_n, logical(1))]
}

prop_terms <- switch(
  VARIANT,
  V0_baseline        = c("ns(log(fu),3)", "cirr", "liver", "smoke", "metab", "factor(fdep_i)", "ns(cci,3)", "sex_f"),
  V1_no_cirr         = c("ns(log(fu),3)", "liver", "smoke", "metab", "factor(fdep_i)", "ns(cci,3)", "sex_f"),
  V2_no_cirr_cci     = c("liver", "smoke", "metab", "factor(fdep_i)", "sex_f"),
  V3_no_liver        = c("smoke", "metab", "factor(fdep_i)", "sex_f"),
  V4_bool_base       = c("smoke", "obes", "htn", "lipid", "ns(age_entry,3)", "factor(fdep_i)", "sex_f", "ns(entry_year,3)", filter_min_carriers(base_cols)),
  V4b_early_all      = c("smoke", "obes", "htn", "lipid", "ns(age_entry,3)", "factor(fdep_i)", "sex_f", "ns(entry_year,3)", filter_min_carriers(early_cols)),
  V4e_pure_aa_no_smk = c("ns(age_entry,3)", "factor(fdep_i)", "sex_f", "ns(entry_year,3)", filter_min_carriers(early_cols)),
  V5_signature_ever  = c("smoke", "metab", "factor(fdep_i)", "sex_f", filter_min_carriers(ever_cols))
)

prop <- glm(reformulate(prop_terms, response = "aud"), data = dt, family = binomial)
dt[, ehat := predict(prop, newdata = dt, type = "response")]
dt[dt[aud == TRUE, .(c = mean(ehat)), by = sex_f], c_sex := i.c, on = "sex_f"]

# De-biased posterior that an UNCODED case is truly AUD: ehat*(1-c) / (c*(1-ehat))
dt[, p_hidden := pmin(pmax(ehat * (1 - c_sex) / (c_sex * (1 - ehat)), 0), 1)]

## 3. Band: drift floor (lower) from Stage C; model mean (upper) -------------
band <- tryCatch(fread(file.path(OUTDIR, "stage_c_hidden_band.csv")), error = function(e) NULL)
floor_lo <- if (!is.null(band)) mean(band$hidden_lower) else 0.12
m_post   <- dt[aud == FALSE, mean(p_hidden, na.rm = TRUE)]
scale_lo <- min(1, floor_lo / m_post)

dt[, p_lower := fifelse(aud, 1, p_hidden * scale_lo)]
dt[, p_upper := fifelse(aud, 1, p_hidden)]
cat(sprintf("Hidden-alcohol fraction among non-AUD: lower(drift)=%.3f  upper(de-biased)=%.3f\n",
            floor_lo, m_post))

## 4. AF & Rubin-pooled aHR engine -------------------------------------------
af_of <- function(fit, d, var) {
  e1 <- sum(predict(fit, d, type = "expected"), na.rm = TRUE)
  d0 <- copy(d); set(d0, j = var, value = FALSE)
  e0 <- sum(predict(fit, d0, type = "expected"), na.rm = TRUE)
  (e1 - e0) / e1
}

hr_terms  <- c("alcTRUE", "liverTRUE", "alcTRUE:liverTRUE", "smokeTRUE", "metabTRUE")
hr_labels <- c(
  alcTRUE             = "Alcohol",
  liverTRUE           = "Liver disease",
  `alcTRUE:liverTRUE` = "Alcohol x liver (interaction)",
  smokeTRUE           = "Smoking",
  metabTRUE           = "Metabolic syndrome"
)

extract_hr <- function(f) {
  cf <- coef(f); v <- vcov(f); ok <- hr_terms[hr_terms %in% names(cf)]
  data.table(term = ok, logHR = unname(cf[ok]), se = unname(sqrt(diag(v)[ok])))
}

fit_af <- function(d) {
  f <- coxph(Surv(age_entry, age_out, ev_hcc) ~ alc * liver + sex_f +
               factor(fdep_i) + ns(cci, 3) + smoke + metab, data = d)
  list(
    af = c(alcohol = af_of(f, d, "alc"), liver = af_of(f, d, "liver")),
    hr = extract_hr(f)
  )
}

rubin_pool <- function(hr_list) {
  rbindlist(hr_list, idcol = "imp")[, {
    qbar <- mean(logHR)
    Wbar <- mean(se^2)
    B    <- if (.N > 1) stats::var(logHR) else 0
    Tvar <- Wbar + B * (1 + 1 / .N)
    .(logHR = qbar, se = sqrt(Tvar))
  }, by = term]
}

run_bound <- function(pcol) {
  draws <- lapply(seq_len(M), function(m) {
    d <- dt[sample(.N, min(SAMPLE_N, .N))]
    d[, alc := aud | (runif(.N) < get(pcol))]
    fit_af(d)
  })
  af_mat <- sapply(draws, `[[`, "af")
  af_out <- data.table(
    estimand = rownames(af_mat),
    est      = rowMeans(af_mat),
    mc_sd    = apply(af_mat, 1, sd)
  )
  list(af = af_out, hr = rubin_pool(lapply(draws, `[[`, "hr")))
}

cat("LOWER bound..\n"); bound_lo <- run_bound("p_lower")
cat("UPPER bound..\n"); bound_hi <- run_bound("p_upper")
res_lo <- bound_lo$af; res_hi <- bound_hi$af

d_naive <- dt[sample(.N, min(SAMPLE_N, .N))]; d_naive[, alc := aud]
naive_fit <- fit_af(d_naive); naive <- naive_fit$af

af_tab <- rbind(
  data.table(model = "Naive (coded AUD only)", estimand = names(naive), est = naive, mc_sd = NA_real_),
  cbind(model = "Corrected LOWER (drift floor)", res_lo),
  cbind(model = "Corrected UPPER (de-biased PU)", res_hi)
)
cat("\n================= ATTRIBUTABLE FRACTIONS =================\n")
print(af_tab[order(estimand, model)])
fwrite(af_tab, file.path(OUTDIR, paste0("stage_e_AF", SFX, ".csv")))

alc <- af_tab[estimand == "alcohol"]
cat(sprintf("\nHEADLINE  AF_alcohol: naive(coded)=%.2f  ->  corrected band [%.2f , %.2f]\n",
            alc[model %like% "Naive", est],
            alc[model %like% "LOWER", est],
            alc[model %like% "UPPER", est]))
cat("The BAND is the interval; mc_sd is within-bound imputation/subsample noise only.\n")

## 5. Full-cohort naive Cox + Rubin-pooled corrected aHRs --------------------
cat("\nFitting full-cohort naive Cox model for the HR table..\n")
dn <- copy(dt); dn[, alc := aud]
fit_naive_full <- coxph(Surv(age_entry, age_out, ev_hcc) ~ alc * liver + sex_f +
                          factor(fdep_i) + ns(cci, 3) + smoke + metab, data = dn)
rm(dn); gc(verbose = FALSE)

hr_naive <- extract_hr(fit_naive_full)[, .(
  model = "Naive (coded AUD only)",
  term,
  HR    = exp(logHR),
  lo95  = exp(logHR - 1.96 * se),
  hi95  = exp(logHR + 1.96 * se)
)]
to_hr_rows <- function(pooled, lab) {
  pooled[, .(
    model = lab,
    term,
    HR    = exp(logHR),
    lo95  = exp(logHR - 1.96 * se),
    hi95  = exp(logHR + 1.96 * se)
  )]
}

hr_tab <- rbind(
  hr_naive,
  to_hr_rows(bound_lo$hr, "Corrected LOWER (drift floor)"),
  to_hr_rows(bound_hi$hr, "Corrected UPPER (de-biased PU)")
)
hr_tab[, term := factor(term, levels = hr_terms, labels = hr_labels[hr_terms])]
setorder(hr_tab, term, model)

cat("\n================= ADJUSTED HAZARD RATIOS (HCC vs HCC-free death) =================\n")
print(hr_tab)
fwrite(hr_tab, file.path(OUTDIR, paste0("stage_e_HR", SFX, ".csv")))

## 5b. Additive-scale synergy (RERI, AP, Synergy Index S -- Table S12) -------
compute_synergy_from_hr <- function(hr_dt, V3 = NULL) {
  models <- c("Naive (coded AUD only)", "Corrected LOWER (drift floor)", "Corrected UPPER (de-biased PU)")
  rbindlist(lapply(models, function(m) {
    sub <- hr_dt[model == m]
    hr10 <- sub[term == "Alcohol", HR]
    hr01 <- sub[term == "Liver disease", HR]
    hr_i <- sub[term == "Alcohol x liver (interaction)", HR]
    
    se10 <- (log(sub[term == "Alcohol", hi95]) - log(sub[term == "Alcohol", lo95])) / (2 * 1.96)
    se01 <- (log(sub[term == "Liver disease", hi95]) - log(sub[term == "Liver disease", lo95])) / (2 * 1.96)
    se_i <- (log(sub[term == "Alcohol x liver (interaction)", hi95]) - log(sub[term == "Alcohol x liver (interaction)", lo95])) / (2 * 1.96)
    
    hr11 <- hr10 * hr01 * hr_i
    reri <- hr11 - hr10 - hr01 + 1
    ap   <- reri / hr11
    den  <- (hr10 - 1) + (hr01 - 1)
    s_ix <- (hr11 - 1) / den
    
    g_reri <- c(hr11 - hr10, hr11 - hr01, hr11)
    g_ap   <- c((hr10 + hr01 - 1) / hr11, (hr10 + hr01 - 1) / hr11, (hr10 + hr01 - 1) / hr11)
    g_logs <- c(hr11 / (hr11 - 1) - hr10 / den, hr11 / (hr11 - 1) - hr01 / den, hr11 / (hr11 - 1))
    
    if (!is.null(V3) && m == "Naive (coded AUD only)") {
      se_reri <- sqrt(as.numeric(t(g_reri) %*% V3 %*% g_reri))
      se_ap   <- sqrt(as.numeric(t(g_ap)   %*% V3 %*% g_ap))
      se_logs <- sqrt(as.numeric(t(g_logs) %*% V3 %*% g_logs))
    } else {
      se_reri <- sqrt(sum((g_reri * c(se10, se01, se_i))^2))
      se_ap   <- sqrt(sum((g_ap   * c(se10, se01, se_i))^2))
      se_logs <- sqrt(sum((g_logs * c(se10, se01, se_i))^2))
    }
    
    data.table(
      model   = m,
      HR11    = round(hr11, 2),
      RERI    = round(reri, 2),
      RERI_lo = round(reri - 1.96 * se_reri, 2),
      RERI_hi = round(reri + 1.96 * se_reri, 2),
      AP      = round(ap, 3),
      AP_lo   = round(ap - 1.96 * se_ap, 3),
      AP_hi   = round(ap + 1.96 * se_ap, 3),
      S       = round(s_ix, 2),
      S_lo    = round(exp(log(s_ix) - 1.96 * se_logs), 2),
      S_hi    = round(exp(log(s_ix) + 1.96 * se_logs), 2)
    )
  }))
}

idx_int <- c("alcTRUE", "liverTRUE", "alcTRUE:liverTRUE")
syn_tab <- compute_synergy_from_hr(hr_tab, V3 = vcov(fit_naive_full)[idx_int, idx_int])
fwrite(syn_tab, file.path(OUTDIR, paste0("stage_e_interaction", SFX, ".csv")))

## 5c. Fine-Gray competing-risks subdistribution HRs (Table S13) ------------
dt[, subj_id := .I]
is_death <- if ("death" %in% names(dt)) {
  dt$death %in% TRUE & dt$ev_hcc == 0L
} else {
  (as.IDate(dt$D_out) < as.IDate("2021-12-31")) & (dt$ev_hcc == 0L)
}
dt[, status_fg := factor(fifelse(ev_hcc == 1L, "hcc", fifelse(is_death, "death", "censor")),
                         levels = c("censor", "hcc", "death"))]

fit_fg_one <- function(d, mod_lab) {
  fg <- survival::finegray(Surv(age_entry, age_out, status_fg) ~ .,
                           data = d, id = subj_id, etype = "hcc")
  f  <- coxph(Surv(fgstart, fgstop, fgstatus) ~ alc * liver + sex_f +
                factor(fdep_i) + ns(cci, 3) + smoke + metab, data = fg, weights = fgwt)
  extract_hr(f)[, model := mod_lab]
}

d_fg <- dt[sample(.N, min(200000L, .N)), .(subj_id, age_entry, age_out, status_fg,
                                           aud, p_lower, p_upper, liver, sex_f,
                                           fdep_i, cci, smoke, metab)]
fg_naive <- fit_fg_one(copy(d_fg)[, alc := aud], "Naive (coded AUD only)")
fg_lo    <- rbindlist(lapply(seq_len(10L), function(m) {
  fit_fg_one(copy(d_fg)[, alc := aud | (runif(.N) < p_lower)], "Corrected LOWER (drift floor)")
}))[, .(logHR = mean(logHR), se = sqrt(mean(se^2) + stats::var(logHR) * 1.1)), by = .(model, term)]
fg_hi    <- rbindlist(lapply(seq_len(10L), function(m) {
  fit_fg_one(copy(d_fg)[, alc := aud | (runif(.N) < p_upper)], "Corrected UPPER (de-biased PU)")
}))[, .(logHR = mean(logHR), se = sqrt(mean(se^2) + stats::var(logHR) * 1.1)), by = .(model, term)]

fg_tab <- rbind(fg_naive, fg_lo, fg_hi)[, .(
  model,
  term = factor(term, levels = hr_terms, labels = hr_labels[hr_terms]),
  sHR  = round(exp(logHR), 2),
  lo95 = round(exp(logHR - 1.96 * se), 2),
  hi95 = round(exp(logHR + 1.96 * se), 2)
)]
setorder(fg_tab, term, model)
fwrite(fg_tab, file.path(OUTDIR, paste0("stage_e_fine_gray", SFX, ".csv")))

## 6. Case-mix decomposition (DESCRIPTIVE head-count of HCC cases) -----------
hc <- dt[hcc == TRUE]
frac_up <- hc[aud == FALSE, mean(p_hidden, na.rm = TRUE)]
hc[, thr := quantile(p_hidden, 1 - frac_up, na.rm = TRUE), by = sex_f]
hc[, hidden := !aud & p_hidden >= thr]
hc[, category := factor(fcase(
  aud,                             "Alcohol, coded",
  hidden,                          "Alcohol, hidden",
  !aud & !hidden & liver,          "Liver disease (viral/other)",
  !aud & !hidden & !liver & metab, "Metabolic only (MASLD)",
  default =                        "None identified"
), levels = c("Alcohol, coded", "Alcohol, hidden", "Liver disease (viral/other)",
              "Metabolic only (MASLD)", "None identified"))]

dec <- hc[, .N, by = category]
dec <- merge(data.table(category = factor(levels(hc$category), levels = levels(hc$category))),
             dec, by = "category", all.x = TRUE)
dec[is.na(N), N := 0]
setnames(dec, "N", "n")
dec[, pct := round(100 * n / sum(n), 1)]
print(dec)
fwrite(dec, file.path(OUTDIR, paste0("stage_e_burden", SFX, ".csv")))

dec[, category := factor(category, levels = rev(levels(hc$category)))]
p_b <- ggplot(dec, aes(x = "", y = n, fill = category)) +
  geom_col(width = .6) +
  coord_flip() +
  geom_text(aes(label = paste0(pct, "%")), position = position_stack(vjust = .5),
            colour = "white", size = 3.4) +
  scale_fill_viridis_d(name = NULL, direction = -1) +
  labs(x = NULL, y = "HCC cases") +
  theme_lancet() +
  theme(legend.position = "bottom", axis.text.y = element_blank())
save_fig(p_b, paste0("Fig_E_burden", SFX), width = 170, height = 85)

## 7. Accumulate primary variant results into pipeline JSON ------------------
if (VARIANT == "V4b_early_all") {
  source("R/results_json.R")
  save_results("stage_e", list(
    variant           = VARIANT,
    af_table          = jdt(af_tab),
    hr_table          = jdt(hr_tab),
    interaction_table = jdt(syn_tab),
    fine_gray         = jdt(fg_tab),
    case_mix          = jdt(dec)
  ))
}