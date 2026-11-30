# ===========================================================================
# Stage F — sAUD detection-over-time SENSITIVITY ANALYSIS + time-varying-AUD
#           Cox model (HCC vs AUD / sAUD candidate / other drivers)
# ---------------------------------------------------------------------------
# Primary model: V4b_early_all (reads Outputs/stage_d_grp.csv).
# Override via: STAGE_VARIANT=V0_baseline Rscript stage_f_3.R
# ===========================================================================
library(data.table)
library(survival)
library(splines)
library(ggplot2)
source("theme_lancet.R")

OUTDIR <- "Outputs"
FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

VARIANT  <- Sys.getenv("STAGE_VARIANT", "V4b_early_all")
SFX      <- if (VARIANT == "V4b_early_all") "" else paste0("_", VARIANT)
GRP_FILE <- if (VARIANT == "V4b_early_all") "stage_d_grp.csv" else sprintf("stage_d_grp_%s.csv", VARIANT)
cat("Stage F detection-model variant:", VARIANT, "->", GRP_FILE, "\n")

PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id         = "anonyme",
  sexe       = "sexe",
  age_entry  = "age.min",
  age_out    = "age_outcome",
  D_entry    = "D_entry",
  D_out      = "D_outcome",
  D_aud      = "D_alcohol_use_disorders_all",
  hcc        = "hepatocellular_carcinoma",
  aud        = "alcohol_use_disorders",
  cirr_any   = "cirrhosis_any",
  decomp_any = "decompensated_cirrhosis_any",
  liver      = "liver_related_risk_factors",
  smoke      = "smoking",
  obes       = "obesity",
  htn        = "hypertension",
  lipid      = "hyperlipemia",
  metab      = "metabolic_syndrome",
  fdep       = "fdep15_Q5",
  cci        = "wcci"
)

hdr <- names(fread(PATH, nrows = 0))
dt  <- fread(PATH, select = intersect(unlist(CC), hdr))
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)

for (v in c("hcc", "aud", "cirr_any", "decomp_any", "liver", "smoke", "obes", "htn", "lipid", "metab"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]

dt[, sex_f  := as.integer(sexe == 2)]
dt[, fdep_i := as.integer(addNA(factor(fdep)))]
if (!"metab" %in% names(dt)) {
  dt[, metab := (obes + htn + lipid) >= 2]
  warning("metabolic_syndrome missing in file -- regenerate via Stage 0")
}

for (v in c("D_entry", "D_out", "D_aud")) dt[, (v) := as.IDate(get(v))]
dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out))]
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]
dt[, ev_hcc := as.integer(hcc)]

## Merge Stage D's per-patient OOF score -------------------------------------
grpd <- tryCatch(fread(file.path(OUTDIR, GRP_FILE)), error = function(e) NULL)
if (is.null(grpd)) stop(GRP_FILE, " not found -- run Stage D first.")
dt <- merge(dt, grpd[, .(id, pscore)], by = "id", all.x = TRUE)

## Classify AUD-coding timing relative to follow-up (12m grace window) -------
dt[, aud_at_entry  := !is.na(D_aud) & D_aud <= D_entry + 365]
dt[, aud_during_fu := !is.na(D_aud) & D_aud > D_entry + 365 & D_aud < D_out]
dt[, age_aud       := age_entry + as.numeric(D_aud - D_entry) / 365.25]

## Clean candidate/residual split among patients uncoded AT ENTRY ------------
TARGET_P <- 0.10
thr_f <- dt[aud_at_entry == FALSE, .(thr_f = quantile(pscore, 1 - TARGET_P, na.rm = TRUE)), by = sex_f]
dt <- merge(dt, thr_f, by = "sex_f", all.x = TRUE)
dt[, sAUD_candidate := aud_at_entry == FALSE & pscore >= thr_f]

cat(sprintf("\nClean candidate split (top %.0f%% baseline pscore, uncoded-at-entry only): %s candidates / %s at risk\n",
            100 * TARGET_P,
            format(sum(dt$sAUD_candidate, na.rm = TRUE), big.mark = ","),
            format(sum(dt$aud_at_entry == FALSE), big.mark = ",")))

## PART 1 — Time to subsequent AUD code recorded during follow-up ------------
nc <- dt[aud_at_entry == FALSE]
nc[, t_to_aud  := fifelse(aud_during_fu,
                          as.numeric(D_aud - D_entry) / 365.25,
                          as.numeric(D_out - D_entry) / 365.25)]
nc[, got_coded := as.integer(aud_during_fu)]
nc <- nc[t_to_aud > 0]

cat(sprintf("\nAt-risk-of-later-coding population: %s (sAUD candidates: %s)\n",
            format(nrow(nc), big.mark = ","),
            format(sum(nc$sAUD_candidate), big.mark = ",")))

sf   <- survfit(Surv(t_to_aud, got_coded) ~ sAUD_candidate, data = nc)
lr   <- survdiff(Surv(t_to_aud, got_coded) ~ sAUD_candidate, data = nc)
lr_p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)

cat(sprintf("\n--- Log-rank test, sAUD candidate vs residual non-AUD ---\nChi-sq = %.1f, df = %d, p %s\n",
            lr$chisq, length(lr$n) - 1,
            if (lr_p < 1e-16) "< 1e-16" else sprintf("= %.2e", lr_p)))
fwrite(data.table(chisq = lr$chisq, df = length(lr$n) - 1, p = lr_p),
       file.path(OUTDIR, paste0("stage_f_logrank", SFX, ".csv")))

tpts <- seq(0, min(10, max(nc$t_to_aud, na.rm = TRUE)), 0.25)
ss   <- summary(sf, times = tpts, extend = TRUE)
sfd  <- data.table(time = ss$time, surv = ss$surv, strata = as.character(ss$strata))
sfd[, pct_coded := 100 * (1 - surv)]
sfd[, grp := fifelse(grepl("TRUE", strata), "sAUD candidate", "Residual non-AUD")]

p_sens <- ggplot(sfd, aes(time, pct_coded, colour = grp)) +
  geom_step(linewidth = 0.9) +
  scale_colour_viridis_d(end = .7, name = NULL) +
  labs(x = "Years since cohort entry", y = "AUD subsequently recorded (%)") +
  theme_lancet() +
  theme(legend.position = "top")
save_fig(p_sens, paste0("Fig_F_time_to_aud", SFX), width = 170, height = 100)

chk <- sfd[time %in% c(2, 5, 8) & !duplicated(paste(grp, time))]
cat("\n--- % subsequently AUD-coded by follow-up year (sensitivity check) ---\n")
print(chk[order(grp, time), .(grp, time, pct_coded)])
fwrite(sfd, file.path(OUTDIR, paste0("stage_f_time_to_aud", SFX, ".csv")))

rm(nc); gc(verbose = FALSE)

## PART 2 — Time-varying AUD + baseline sAUD-candidate Cox model -------------
ep <- dt[aud_during_fu == TRUE]
ep_pre  <- ep[, .(id, tstart = age_entry, tstop = age_aud, aud_tv = FALSE,
                  ev_hcc = 0L, sAUD_candidate, liver, metab, cirr_any, decomp_any, sex_f, fdep_i, cci, smoke)]
ep_post <- ep[, .(id, tstart = age_aud, tstop = age_out, aud_tv = TRUE,
                  ev_hcc, sAUD_candidate, liver, metab, cirr_any, decomp_any, sex_f, fdep_i, cci, smoke)]
rest    <- dt[aud_during_fu == FALSE,
              .(id, tstart = age_entry, tstop = age_out, aud_tv = aud_at_entry,
                ev_hcc, sAUD_candidate, liver, metab, cirr_any, decomp_any, sex_f, fdep_i, cci, smoke)]

tv <- rbind(ep_pre, ep_post, rest)
tv <- tv[is.finite(tstart) & is.finite(tstop) & tstop > tstart]

cat(sprintf("\nTime-varying episodes: %s rows for %s patients (%s transitioned during follow-up)\n",
            format(nrow(tv), big.mark = ","),
            format(uniqueN(tv$id), big.mark = ","),
            format(nrow(ep), big.mark = ",")))

fit_tv <- coxph(Surv(tstart, tstop, ev_hcc) ~ aud_tv + sAUD_candidate + liver +
                  metab + cirr_any + decomp_any + sex_f + factor(fdep_i) + ns(cci, 3) + smoke,
                data = tv)

cf <- coef(fit_tv); v <- vcov(fit_tv)
lab_map <- c(
  aud_tvTRUE         = "AUD (time-varying, as coded)",
  sAUD_candidateTRUE = "sAUD candidate (baseline, additive)",
  liverTRUE          = "Liver disease",
  metabTRUE          = "Metabolic syndrome",
  cirr_anyTRUE       = "Cirrhosis (any)",
  decomp_anyTRUE     = "Decompensated cirrhosis (any)"
)
keep <- intersect(names(lab_map), names(cf))
hr_tv <- data.table(
  term  = keep,
  label = lab_map[keep],
  HR    = exp(cf[keep]),
  lo95  = exp(cf[keep] - 1.96 * sqrt(diag(v)[keep])),
  hi95  = exp(cf[keep] + 1.96 * sqrt(diag(v)[keep]))
)

cat("\n================= aHR for HCC (time-varying AUD, cirrhosis-adjusted) =================\n")
print(hr_tv)
fwrite(hr_tv, file.path(OUTDIR, paste0("stage_f_HR_timevarying", SFX, ".csv")))

if (VARIANT == "V4b_early_all") {
  source("R/results_json.R")
  save_results("stage_f", list(
    variant         = VARIANT,
    logrank         = list(chisq = round(lr$chisq, 1), p = lr_p),
    time_to_aud_chk = jdt(chk[order(grp, time), .(grp, time, pct_coded = round(pct_coded, 2))]),
    HR_timevarying  = jdt(hr_tv)
  ))
}

## PART 3 — Decile calibration of baseline pscore vs 10-year AUD coding ------
cal_nc <- dt[aud_at_entry == FALSE & is.finite(pscore)]
cal_nc[, `:=`(
  t_to_aud  = fifelse(aud_during_fu,
                      as.numeric(D_aud - D_entry) / 365.25,
                      as.numeric(D_out - D_entry) / 365.25),
  got_coded = as.integer(aud_during_fu)
)]
cal_nc <- cal_nc[t_to_aud > 0]
cal_nc[, decile := cut(pscore,
                       breaks = quantile(pscore, probs = seq(0, 1, 0.1), na.rm = TRUE),
                       include.lowest = TRUE, labels = paste0("D", 1:10))]

cal_dt <- cal_nc[, {
  km  <- survfit(Surv(t_to_aud, got_coded) ~ 1)
  s10 <- summary(km, times = 10, extend = TRUE)
  .(
    n_patients      = .N,
    events_aud      = sum(got_coded),
    mean_pred_score = round(mean(pscore), 4),
    obs_10y_pct     = round(100 * (1 - s10$surv), 2),
    obs_10y_lo95    = round(100 * (1 - s10$upper), 2),
    obs_10y_hi95    = round(100 * (1 - s10$lower), 2)
  )
}, by = decile][order(decile)]

cat("\n--- Decile calibration (baseline pscore vs 10-year incident AUD coding) ---\n")
print(cal_dt)
fwrite(cal_dt, file.path(OUTDIR, paste0("stage_f_calibration", SFX, ".csv")))
rm(cal_nc); gc(verbose = FALSE)

if (VARIANT == "V4b_early_all") {
  source("R/results_json.R")
  save_results("stage_f", list(
    variant             = VARIANT,
    logrank             = list(chisq = round(lr$chisq, 1), p = lr_p),
    time_to_aud_chk     = jdt(chk[order(grp, time), .(grp, time, pct_coded = round(pct_coded, 2))]),
    HR_timevarying      = jdt(hr_tv),
    calibration_deciles = jdt(cal_dt)
  ))
}