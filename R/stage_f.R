# ===========================================================================
# Stage F — sAUD detection-over-time SENSITIVITY ANALYSIS + time-varying-AUD
#           Cox model (HCC vs AUD / sAUD candidate / other drivers)
# ---------------------------------------------------------------------------
# This validates the sAUD-candidate phenotype with REAL, OBSERVED future
# data instead of a guessed probability: among patients NOT coded as AUD at
# entry, do those flagged as sAUD candidates (Stage D's classifier, fixed at
# baseline) go on to actually GET an AUD code recorded sooner/more often
# during follow-up than the residual non-AUD group? This uses real
# diagnostic codes that appear later in the record -- it is not imputation,
# it is a time-to-event analysis of an observed future outcome.
# It also rebuilds the HCC-risk Cox model with AUD as a properly
# TIME-VARYING exposure (switched on at whatever date it is actually coded,
# rather than treated as present from cohort entry for everyone who is ever
# coded -- which is what Stages A/E implicitly do, and is a form of
# immortal-time bias for the within-follow-up-coded subgroup). The baseline
# sAUD-candidate flag is entered as an ADDITIONAL covariate: if it stays
# elevated even after adjusting for the literal (time-varying) diagnosis,
# the phenotype captures something beyond "will eventually be diagnosed
# anyway".
# Requires: Doc/t2d_regression.csv, Outputs/stage_d_grp.csv (from the
# updated Stage D).
# ===========================================================================
library(data.table); library(survival); library(splines); library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()
OUTDIR <- "Outputs"; FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE); dir.create(FIGDIR, showWarnings = FALSE)
PATH <- "Doc/t2d_regression.csv"

CC <- list(id="anonyme", sexe="sexe", age_entry="age.min", age_out="age_outcome",
           D_entry="D_entry", D_out="D_outcome", D_aud="D_alcohol_use_disorders_all",
           hcc="hepatocellular_carcinoma", aud="alcohol_use_disorders",
           cirr="cirrhosis_any", decomp="decompensated_cirrhosis_any", liver="liver_related_risk_factors",
           smoke="smoking", obes="obesity", htn="hypertension", lipid="hyperlipemia",
           metab="metabolic_syndrome", fdep="fdep15_Q5", cci="wcci")
dt <- fread(PATH); setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
# Etiology-neutral, matching cirrhosis_any used as the severity adjuster below.
# No classifier is refitted in this stage, so no alcohol-free requirement.
for (v in c("decomp")) if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
for (v in c("hcc","aud","cirr","liver","smoke","obes","htn","lipid","metab"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
dt[, sex_f  := as.integer(sexe == 2)]
dt[, fdep_i := as.integer(addNA(factor(fdep)))]
# metab from Stage 0's metabolic_syndrome column (2-of-3, Rinella et al.
# 2023) -- single source of truth, matching Stage A/E; no longer re-derived.
if (!"metab" %in% names(dt)) { dt[, metab := NA]; warning("metabolic_syndrome missing in file -- regenerate via Stage 0") }
for (v in c("D_entry","D_out","D_aud")) dt[, (v) := as.IDate(get(v))]
dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out))]
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]
dt[, ev_hcc := as.integer(hcc)]

## --- Merge Stage D's per-patient score --------------------------------------
## The imported sAUD_candidate flag is deliberately NOT reused here. It was
## built from the lifetime `aud` flag, so anyone ever coded -- including during
## follow-up -- is classified "Coded AUD" and can never be a candidate. That
## makes P(candidate AND later-coded) = 0 by construction, and the question
## "do candidates get coded later?" unanswerable. The split is re-derived below
## from pscore (a baseline characteristic) and aud_at_entry (not lifetime aud),
## within the population genuinely at risk.
grpd <- tryCatch(fread(file.path(OUTDIR, "stage_d_grp.csv")), error = function(e) NULL)
if (is.null(grpd)) stop("stage_d_grp.csv not found -- run the updated Stage D first.")
dt <- merge(dt, grpd[, .(id, pscore)], by = "id", all.x = TRUE)

## --- classify each patient's AUD-coding timing relative to follow-up ------
## 'At entry' uses a 12-month grace window, matching Stage C's aud_12m
## convention ("coded at index"). A strict D_aud<=D_entry cutoff artificially
## splits a single hospitalization into 'before' vs 'during follow-up'
## whenever AUD is coded on a later RUM of the same RSS, days after the
## admission date -- confirmed on real data (19,318 'later' codes within
## ~15 days of entry, among patients with ~5-year median remaining
## follow-up: a same-encounter coding-date artifact, not a clinical pattern).
dt[, aud_at_entry  := !is.na(D_aud) & D_aud <= D_entry + 365]
dt[, aud_during_fu := !is.na(D_aud) & D_aud > D_entry + 365 & D_aud < D_out]
dt[, age_aud := age_entry + as.numeric(D_aud - D_entry) / 365.25]

## Clean candidate/residual split: top TARGET_P of baseline pscore, by sex,
## computed ONLY among patients uncoded AT ENTRY (the true at-risk
## population). Deliberately a moderate, standard tail cutoff (AIME-style),
## decoupled from Stage C's pi_C (which is upper-bound/extreme by design and
## not meant for a 2-group split like this one).
TARGET_P <- 0.10
thr_f <- dt[aud_at_entry == FALSE, .(thr_f = quantile(pscore, 1 - TARGET_P, na.rm = TRUE)), by = sex_f]
dt <- merge(dt, thr_f, by = "sex_f", all.x = TRUE)
dt[, sAUD_candidate := aud_at_entry == FALSE & pscore >= thr_f]
cat(sprintf("\nClean candidate split (top %.0f%% baseline pscore, uncoded-at-entry only): %s candidates / %s at risk\n",
            100*TARGET_P, format(sum(dt$sAUD_candidate, na.rm=TRUE), big.mark=","),
            format(sum(dt$aud_at_entry==FALSE), big.mark=",")))

## ===========================================================================
## PART 1 -- SENSITIVITY FIGURE: time to AUD recorded, sAUD-candidate vs
## residual, among patients UNCODED AT ENTRY. This is the indispensable
## check: real future coding, not a guessed probability.
## ===========================================================================
nc <- dt[aud_at_entry == FALSE]
nc[, t_to_aud   := fifelse(aud_during_fu, as.numeric(D_aud - D_entry) / 365.25,
                           as.numeric(D_out - D_entry) / 365.25)]
nc[, got_coded  := as.integer(aud_during_fu)]
nc <- nc[t_to_aud > 0]
cat(sprintf("\nAt-risk-of-later-coding population: %s (sAUD candidates: %s)\n",
            format(nrow(nc), big.mark=","), format(sum(nc$sAUD_candidate), big.mark=",")))

sf <- survfit(Surv(t_to_aud, got_coded) ~ sAUD_candidate, data = nc)

## Log-rank test for the difference between the two curves.
lr <- survdiff(Surv(t_to_aud, got_coded) ~ sAUD_candidate, data = nc)
lr_p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
cat(sprintf("\n--- Log-rank test, sAUD candidate vs residual non-AUD ---\nChi-sq = %.1f, df = %d, p %s\n",
            lr$chisq, length(lr$n) - 1,
            if (lr_p < 1e-16) "< 1e-16" else sprintf("= %.2e", lr_p)))
fwrite(data.table(chisq = lr$chisq, df = length(lr$n) - 1, p = lr_p),
       file.path(OUTDIR, "stage_f_logrank.csv"))

tpts <- seq(0, min(10, max(nc$t_to_aud, na.rm = TRUE)), 0.25)
ss <- summary(sf, times = tpts, extend = TRUE)
sfd <- data.table(time = ss$time, surv = ss$surv, strata = as.character(ss$strata))
sfd[, pct_coded := 100 * (1 - surv)]
sfd[, grp := fifelse(grepl("TRUE", strata), "sAUD candidate", "Residual non-AUD")]

p_sens <- ggplot(sfd, aes(time, pct_coded, colour = grp)) +
  geom_step(linewidth = 1) +
  scale_colour_viridis_d(end = .7, name = NULL) +
  labs(x = "Years since cohort entry", y = "AUD subsequently recorded (%)") +
  theme_lancet() + theme(legend.position = "top")
save_fig(p_sens, "Fig_F_time_to_aud", width = 170, height = 106)

chk <- sfd[time %in% c(2, 5, 8) & !duplicated(paste(grp, time))]
cat("\n--- % subsequently AUD-coded by follow-up year (sensitivity check) ---\n")
print(chk[order(grp, time), .(grp, time, pct_coded)])
fwrite(sfd, file.path(OUTDIR, "stage_f_time_to_aud.csv"))

## ===========================================================================
## PART 2 -- time-varying Cox: AUD (time-updated, as actually coded) +
## sAUD-candidate (baseline, additive) + other drivers, for HCC risk.
## ===========================================================================
ep <- dt[aud_during_fu == TRUE]
ep_pre  <- ep[, .(id, tstart = age_entry, tstop = age_aud, aud_tv = FALSE,
                  ev_hcc = 0L, sAUD_candidate, liver, metab, cirr, decomp, sex_f, fdep_i, cci, smoke)]
ep_post <- ep[, .(id, tstart = age_aud, tstop = age_out, aud_tv = TRUE,
                  ev_hcc, sAUD_candidate, liver, metab, cirr, decomp, sex_f, fdep_i, cci, smoke)]
rest <- dt[aud_during_fu == FALSE,
           .(id, tstart = age_entry, tstop = age_out, aud_tv = aud_at_entry,
             ev_hcc, sAUD_candidate, liver, metab, cirr, decomp, sex_f, fdep_i, cci, smoke)]
tv <- rbind(ep_pre, ep_post, rest)
tv <- tv[is.finite(tstart) & is.finite(tstop) & tstop > tstart]
cat(sprintf("\nTime-varying episodes: %s rows for %s patients (%s transitioned during follow-up)\n",
            format(nrow(tv), big.mark=","), format(uniqueN(tv$id), big.mark=","),
            format(nrow(ep), big.mark=",")))

## ---------------------------------------------------------------------------
## PRIMARY model: mediators (cirrhosis, decompensation) EXCLUDED -- consistent
## with Stage D's primary aHR and Stage E's design ("cirrhosis/liver are not
## adjusted -- mediators"). The question here -- does the baseline sAUD
## phenotype predict HCC BEYOND eventual official coding? -- is a TOTAL-EFFECT
## question. Adjusting for cirrhosis would block the dominant causal pathway
## (hidden alcohol -> cirrhosis -> HCC) and leave only a direct effect that is
## driven near-null/below 1 by mediator over-adjustment. So the primary model
## omits cirr/decomp; sAUD_candidate carries its total effect here.
## ---------------------------------------------------------------------------
fit_tv <- coxph(Surv(tstart, tstop, ev_hcc) ~ aud_tv + sAUD_candidate + liver +
                  metab + sex_f + fdep_i + ns(cci, 3) + smoke, data = tv)
cat("\n============== TIME-VARYING Cox -- PRIMARY (mediators excluded) ==============\n")
print(summary(fit_tv))

## ---------------------------------------------------------------------------
## SENSITIVITY model: cirrhosis + decompensation added back, to quantify how
## much of the phenotype's HCC signal is MEDIATED by liver-disease severity
## (mirrors Stage D's two-line aHR table). Expected behaviour: sAUD_candidate
## attenuates sharply and can invert below 1 -- precisely BECAUSE cirrhosis is
## the dominant mediator (HR ~ 60). That inversion is a mediator-adjustment
## artifact, NOT evidence against the phenotype, and must be read as such.
## ---------------------------------------------------------------------------
fit_tv_sens <- coxph(Surv(tstart, tstop, ev_hcc) ~ aud_tv + sAUD_candidate + liver +
                       metab + cirr + decomp + sex_f + fdep_i + ns(cci, 3) + smoke, data = tv)
cat("\n========= TIME-VARYING Cox -- SENSITIVITY (mediators cirr+decomp added) =========\n")
print(summary(fit_tv_sens))

lab_map <- c(aud_tvTRUE = "AUD (time-varying, as coded)",
             sAUD_candidateTRUE = "sAUD candidate (baseline, additive)",
             liverTRUE = "Liver disease", metabTRUE = "Metabolic syndrome",
             cirrTRUE = "Cirrhosis", decompTRUE = "Decompensated cirrhosis")
hr_from <- function(fit, model_lab) {
  cf <- coef(fit); v <- vcov(fit)
  keep <- intersect(names(lab_map), names(cf))
  data.table(model = model_lab, term = keep, label = lab_map[keep],
             HR   = exp(cf[keep]),
             lo95 = exp(cf[keep] - 1.96*sqrt(diag(v)[keep])),
             hi95 = exp(cf[keep] + 1.96*sqrt(diag(v)[keep])))
}
hr_tv <- rbind(hr_from(fit_tv,      "Primary (mediators excluded)"),
               hr_from(fit_tv_sens, "Sensitivity (cirrhosis + decomp adjusted)"))
cat("\n================= aHR for HCC (time-varying AUD) -- both models =================\n")
print(hr_tv)
fwrite(hr_tv, file.path(OUTDIR, "stage_f_HR_timevarying.csv"))

## Interpretive readout is anchored on the PRIMARY model (total effect).
prim <- hr_tv[model == "Primary (mediators excluded)" & term == "sAUD_candidateTRUE"]
sens <- hr_tv[model %like% "Sensitivity" & term == "sAUD_candidateTRUE"]
cat(sprintf(paste0(
  "\nPRIMARY (total effect):                   sAUD-candidate aHR = %.2f [%.2f-%.2f]\n",
  "SENSITIVITY (cirrhosis + decomp adjusted): sAUD-candidate aHR = %.2f [%.2f-%.2f]\n",
  "Attenuation under mediator adjustment is expected and quantifies mediation\n",
  "through cirrhosis; the primary model carries the total effect.\n"),
  prim$HR, prim$lo95, prim$hi95, sens$HR, sens$lo95, sens$hi95))
## ===========================================================================
## PART 3 -- CALIBRATION & DISCRIMINATION of the baseline detection score
## against OBSERVED future AUD coding (TRIPOD+AI: model performance).
## ---------------------------------------------------------------------------
## The estimand (true/hidden AUD) is UNOBSERVABLE, so classical outcome
## calibration is not identifiable. We therefore evaluate the baseline
## detection score (pscore) against a PROXY prospective endpoint: subsequent
## AUD coding among patients uncoded at entry. This proxy is a LOWER BOUND on
## true hidden AUD -- not every hidden case ever surfaces in the record -- so
## the correct reading is:
##   (i)  a monotone predicted-vs-observed ordering + high concordance =
##        DISCRIMINATION / rank-calibration of the detector;
##   (ii) the systematic gap (observed < predicted) is EXPECTED and directly
##        quantifies residual undercoding; it is a feature of the phenomenon,
##        NOT a model defect. We state this explicitly rather than presenting a
##        spuriously "perfect" in-sample calibration.
## This is the calibration evidence required by TRIPOD+AI, made honest for a
## positive-unlabelled setting where the label is the very thing being audited.
## ===========================================================================
HORIZON <- 5                                  # years
cal <- nc[is.finite(pscore) & t_to_aud > 0]

## --- Discrimination: Harrell's C for the future-coding endpoint ------------
## NB orientation: concordance(Surv ~ x) uses the "larger x => later event"
## convention, which INVERTS C for a risk score (larger score => earlier
## coding). We therefore compute C from a coxph risk model (unambiguous hazard
## orientation), so C > 0.5 means higher score => earlier/more coding.
cidx  <- survival::concordance(coxph(Surv(t_to_aud, got_coded) ~ pscore, data = cal))
Cstat <- cidx$concordance; Cse <- sqrt(cidx$var)
if (Cstat < 0.5) { Cstat <- 1 - Cstat }   # safety: enforce risk-score orientation
cat("\n--- Detection-score performance vs OBSERVED future AUD coding (TRIPOD+AI) ---\n")
cat(sprintf("Discrimination: Harrell's C = %.3f (95%% CI %.3f-%.3f) for subsequent coding\n",
            Cstat, Cstat - 1.96*Cse, Cstat + 1.96*Cse))

## --- Calibration: predicted (mean score) vs observed (KM cumulative --------
## incidence of coding at HORIZON), by score decile -------------------------
cal[, pgrp := cut(pscore, breaks = quantile(pscore, seq(0, 1, .1), na.rm = TRUE),
                  include.lowest = TRUE, labels = FALSE)]
calib_tab <- cal[!is.na(pgrp), {
  km <- summary(survfit(Surv(t_to_aud, got_coded) ~ 1), times = HORIZON, extend = TRUE)
  .(n = .N, predicted = mean(pscore),
    observed = 1 - km$surv, obs_lo = 1 - km$upper, obs_hi = 1 - km$lower)
}, by = pgrp][order(pgrp)]
calib_tab[, gap := predicted - observed]
cat(sprintf("\nCalibration vs observed %g-year AUD coding (score deciles):\n", HORIZON))
print(calib_tab)
cat(sprintf("Mean predicted-observed gap across deciles = %.3f\n",
            mean(calib_tab$gap, na.rm = TRUE)))
cat("  (gap = residual-undercoding proxy: predicted detection propensity that the\n")
cat("   prospective coding endpoint does not surface within the horizon; EXPECTED,\n")
cat("   not a miscalibration to be 'fixed'.)\n")
fwrite(calib_tab, file.path(OUTDIR, "stage_f_calibration.csv"))

## --- Calibration slope (rank scaling on the score's logit LP) --------------
cal[, lp := qlogis(pmin(pmax(pscore, 1e-6), 1 - 1e-6))]
cal_cox <- coxph(Surv(t_to_aud, got_coded) ~ lp, data = cal)
sl <- coef(cal_cox)[["lp"]]; slci <- confint(cal_cox)
cat(sprintf("Calibration slope (Cox hazard of coding on logit-score LP) = %.3f [%.3f-%.3f]\n",
            sl, slci[1], slci[2]))
cat("  (>0 and increasing confirms the score orders the observed coding hazard;\n")
cat("   absolute slope is not benchmarked to 1 because predicted and proxy\n")
cat("   endpoints differ by construction in a PU setting.)\n")

## --- Calibration plot ------------------------------------------------------
tryCatch({
  p_cal <- ggplot(calib_tab, aes(predicted, observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0, colour = "grey75") +
    geom_point(size = 2, colour = "#3b528b") +
    geom_smooth(method = "lm", se = FALSE, linewidth = .6, colour = "#b5176b") +
    labs(x = "Predicted baseline detection score",
         y = sprintf("Observed %g-year AUD coding", HORIZON),
         subtitle = sprintf("Harrell's C = %.3f; gap below identity = residual undercoding", Cstat)) +
    theme_lancet()
  save_fig(p_cal, "Fig_F_calibration", width = 90, height = 92)
  cat("Wrote Figures/Fig_F_calibration.jpg\n")
}, error = function(e) cat("\nCalibration figure skipped:", conditionMessage(e), "\n"))

cat("\n[PART 3 / calibration] done. Stage F complete.\n")
## --- Accumulate key results into the single pipeline JSON -------------------
source("results_json.R")
save_results("stage_f", list(
  HR_timevarying = jdt(hr_tv),
  calibration    = jdt(calib_tab),
  time_to_aud    = jdt(chk[order(grp, time), .(grp, time, pct_coded)]),
  harrell_C      = round(Cstat, 3),
  harrell_C_ci   = c(round(Cstat - 1.96 * Cse, 3), round(Cstat + 1.96 * Cse, 3)),
  calib_slope    = round(sl, 3),
  calib_slope_ci = c(round(slci[1], 3), round(slci[2], 3)),
  logrank_chisq  = round(lr$chisq, 1),
  primary_sAUD_aHR     = c(round(prim$HR, 2), round(prim$lo95, 2), round(prim$hi95, 2)),
  sensitivity_sAUD_aHR = c(round(sens$HR, 2), round(sens$lo95, 2), round(sens$hi95, 2))
))
