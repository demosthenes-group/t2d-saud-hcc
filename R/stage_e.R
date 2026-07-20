# ===========================================================================
# Stage E (COMPLETE) — Corrected alcohol-attributable fraction of HCC,
#                      aHR table, case-mix burden  (PART 1, the AF engine)
#                  +   Competing-risk interaction analysis (PART 2 = E2/E2b/E3)
# ---------------------------------------------------------------------------
# PART 1 builds `dt`, writes stage_e_AF.csv / stage_e_HR.csv / stage_e_burden.csv
#        and Fig_E_burden.jpg  (the headline AF band + 68.8% case-mix).
# PART 2 reuses `dt` to test the alcohol x liver interaction on the additive
#        scale (RERI) and against competing risk, writing stage_e2_interaction.csv,
#        stage_e2b_reri.csv (+ diagnostics) and Fig_E2c_reri.jpg.
# RUN ORDER:  Stage 0 -> a -> b -> c -> d -> THIS FILE -> f -> knit.
#
# MI imputes the EXPOSURE (hidden alcohol for uncoded cases), never a covariate;
# covariates (sex, deprivation, comorbidity) are fully coded / addNA(), never
# imputed. Lower bound anchored to Stage C's separability-free drift floor;
# headline interval = the partial-identification band [lower, upper].
# ===========================================================================

library(data.table); library(survival); library(splines); library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()
set.seed(20260616); OUTDIR <- "Outputs"; FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE); dir.create(FIGDIR, showWarnings = FALSE)
PATH <- "Doc/t2d_regression.csv"
M <- 20; SAMPLE_N <- 5e5

## CONFIG + load -------------------------------------------------------------
CC <- list(id="anonyme", sexe="sexe", age_entry="age.min", age_out="age_outcome",
           D_entry="D_entry", D_out="D_outcome",
           hcc="hepatocellular_carcinoma", aud="alcohol_use_disorders",
           cirr="cirrhosis", liver="liver_related_risk_factors",
           chB="chronic_hepatitis_B", chC="chronic_hepatitis_C", chD="chronic_hepatitis_D",
           smoke="smoking", obes="obesity", htn="hypertension", lipid="hyperlipemia",
           metab="metabolic_syndrome", fdep="fdep15_Q5", cci="wcci")
dt <- fread(PATH); setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
for (v in c("hcc","aud","cirr","liver","chB","chC","chD","smoke","obes","htn","lipid","metab"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
dt[, sex_f  := as.integer(sexe == 2)]
dt[, fdep_i := as.integer(addNA(factor(fdep)))]      # missing deprivation = its own level
if (!"metab" %in% names(dt)) { dt[, metab := NA]; warning("metabolic_syndrome missing -- regenerate via Stage 0") }
dt[, fu     := pmax(as.numeric(as.IDate(D_out) - as.IDate(D_entry))/365.25, 1/365)]
vcol <- intersect(c("chB","chC","chD"), names(dt))
dt[, viral := Reduce(`|`, lapply(.SD, function(z) z %in% TRUE)), .SDcols = vcol]
# Viral hepatitis split for the clinical-validity check (E2c): HCV carries the
# strong alcohol synergy, HBV/HDV a weaker one. Mutually exclusive: a co-infected
# HCV+HBV patient is counted as HCV. hcv | viral_bd reconstitutes `viral` exactly.
dt[, hcv := chC %in% TRUE]
dt[, viral_bd := ((chB %in% TRUE) | (chD %in% TRUE)) & !(chC %in% TRUE)]
dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out))]
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]
dt[, ev_hcc := as.integer(hcc)]

## Propensity -> DE-BIASED hidden-alcohol posterior --------------------------
prop <- glm(aud ~ ns(log(fu),3) + cirr + liver + smoke + metab +
              factor(fdep_i) + ns(cci,3) + sex_f, data = dt, family = binomial)
dt[, ehat := predict(prop, newdata = dt, type = "response")]
dt[dt[aud == TRUE, .(c = mean(ehat)), by = sex_f], c_sex := i.c, on = "sex_f"]
dt[, p_hidden := pmin(pmax(ehat*(1 - c_sex) / (c_sex*(1 - ehat)), 0), 1)]

## Band: drift floor (lower) from Stage C; model mean (upper) ----------------
band <- tryCatch(fread(file.path(OUTDIR, "stage_c_hidden_band.csv")),
                 error = function(e) NULL)
floor_lo <- if (!is.null(band)) mean(band$hidden_lower) else 0.12
m_post   <- dt[aud == FALSE, mean(p_hidden)]
scale_lo <- min(1, floor_lo / m_post)
dt[, p_lower := fifelse(aud, 1, p_hidden * scale_lo)]
dt[, p_upper := fifelse(aud, 1, p_hidden)]
cat(sprintf("Hidden-alcohol fraction among non-AUD: lower(drift)=%.3f  upper(de-biased)=%.3f\n",
            floor_lo, m_post))

## AF engine (model-based, type="expected"; interaction-aware) ---------------
# DEGENERACY GUARD (02/07/2026): when the counterfactual (exposure set to FALSE
# for everyone) removes essentially all expected events (e0/e1 -> 0), the AF
# collapses to ~1.0 with a vanishing MC-SD. This is NOT a credible "100%
# attributable" finding; it is model extrapolation into a region with almost no
# unexposed events (near-separation), which arises specifically for the
# decompensation endpoint under the de-biased PU upper bound where imputed
# alcohol becomes near-deterministic for the outcome. We flag it as
# non-identifiable (NA) rather than report a spurious point estimate, and keep
# the design-based lower bound + naive as the reportable decomp AF. This is
# consistent with the project-wide decision to anchor on the drift-based lower
# bound and treat the PU upper bound as exploratory.
AF_DEGENERACY_EPS <- 0.05   # e0/e1 below this => AF > 0.95 => treat as degenerate
af_of <- function(fit, d, var) {
  e1 <- sum(predict(fit, d, type = "expected"), na.rm = TRUE)
  d0 <- copy(d); set(d0, j = var, value = FALSE)
  e0 <- sum(predict(fit, d0, type = "expected"), na.rm = TRUE)
  if (!is.finite(e1) || e1 <= 0) return(NA_real_)
  if (e0 / e1 < AF_DEGENERACY_EPS) return(NA_real_)   # non-identifiable upper
  (e1 - e0) / e1
}
hr_terms  <- c("alcTRUE","liverTRUE","alcTRUE:liverTRUE","smokeTRUE","metabTRUE")
# label fix: 'liver' = viral U other (not cirrhosis); harmonised with manuscript
hr_labels <- c(alcTRUE="Alcohol",
               liverTRUE="Concomitant liver-related risk factors (viral B/C/D or other)",
               `alcTRUE:liverTRUE`="Alcohol x liver-related risk factors (interaction)",
               smokeTRUE="Smoking", metabTRUE="Metabolic syndrome")
extract_hr <- function(f) {
  cf <- coef(f); v <- vcov(f); ok <- hr_terms[hr_terms %in% names(cf)]
  data.table(term = ok, logHR = unname(cf[ok]), se = unname(sqrt(diag(v)[ok])))
}
fit_af <- function(d) {
  f <- coxph(Surv(age_entry, age_out, ev_hcc) ~ alc * liver + sex_f +
               fdep_i + ns(cci, 3) + smoke + metab, data = d)
  list(af = c(alcohol = af_of(f, d, "alc"), liver = af_of(f, d, "liver")),
       hr = extract_hr(f))
}
rubin_pool <- function(hr_list) {
  rbindlist(hr_list, idcol = "imp")[, {
    qbar <- mean(logHR); Wbar <- mean(se^2)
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
  n_degen <- apply(af_mat, 1, function(z) sum(!is.finite(z)))
  if (any(n_degen > 0))
    cat(sprintf("  [note] %s: degenerate/non-identifiable AF draws dropped (of %d): %s\n",
                pcol, M, paste(sprintf("%s=%d", rownames(af_mat), n_degen), collapse=", ")))
  af_out <- data.table(estimand = rownames(af_mat),
                       est   = rowMeans(af_mat, na.rm = TRUE),
                       mc_sd = apply(af_mat, 1, sd, na.rm = TRUE))
  list(af = af_out, hr = rubin_pool(lapply(draws, `[[`, "hr")))
}
cat("LOWER bound..\n"); bound_lo <- run_bound("p_lower")
cat("UPPER bound..\n"); bound_hi <- run_bound("p_upper")
res_lo <- bound_lo$af; res_hi <- bound_hi$af
d_naive <- dt[sample(.N, min(SAMPLE_N,.N))]; d_naive[, alc := aud]
naive_fit <- fit_af(d_naive); naive <- naive_fit$af

af_tab <- rbind(
  data.table(model="Naive (coded AUD only)", estimand=names(naive), est=naive, mc_sd=NA),
  cbind(model="Corrected LOWER (drift floor)", res_lo),
  cbind(model="Corrected UPPER (de-biased PU)", res_hi))
cat("\n================= ATTRIBUTABLE FRACTIONS =================\n")
print(af_tab[order(estimand, model)])
fwrite(af_tab, file.path(OUTDIR, "stage_e_AF.csv"))

alc <- af_tab[estimand == "alcohol"]
cat(sprintf("\nHEADLINE  AF_alcohol: naive(coded)=%.2f  ->  corrected band [%.2f , %.2f]\n",
            alc[model %like% "Naive", est],
            alc[model %like% "LOWER", est], alc[model %like% "UPPER", est]))

## Adjusted hazard ratios (cause-specific; HCC-free death/decompensation censored)
cat("\nFitting full-cohort naive Cox model for the HR table (one extra fit)..\n")
fit_naive_full <- coxph(Surv(age_entry, age_out, ev_hcc) ~ alc * liver + sex_f +
                          fdep_i + ns(cci, 3) + smoke + metab,
                        data = { dn <- copy(dt); dn[, alc := aud]; dn })
hr_naive <- extract_hr(fit_naive_full)[, .(model = "Naive (coded AUD only)",
                                           term, HR = exp(logHR), lo95 = exp(logHR - 1.96*se), hi95 = exp(logHR + 1.96*se))]
to_hr_rows <- function(pooled, lab) pooled[, .(model = lab, term,
                                               HR = exp(logHR), lo95 = exp(logHR - 1.96*se), hi95 = exp(logHR + 1.96*se))]
hr_tab <- rbind(hr_naive,
                to_hr_rows(bound_lo$hr, "Corrected LOWER (drift floor)"),
                to_hr_rows(bound_hi$hr, "Corrected UPPER (de-biased PU)"))
hr_tab[, term := factor(term, levels = hr_terms, labels = hr_labels[hr_terms])]
setorder(hr_tab, term, model)
cat("\n========== ADJUSTED HAZARD RATIOS (cause-specific; HCC-free death/decompensation censored) ==========\n")
print(hr_tab)
fwrite(hr_tab, file.path(OUTDIR, "stage_e_HR.csv"))

## Case-mix decomposition (DESCRIPTIVE head-count; same hierarchy as Stage A,
## alcohol split coded/hidden so the novel hidden contribution is visible). ---
hc <- dt[hcc == TRUE]
frac_up <- hc[aud == FALSE, mean(p_hidden, na.rm = TRUE)]
hc[, thr := quantile(p_hidden, 1 - frac_up, na.rm = TRUE), by = sex_f]
hc[, hidden := !aud & p_hidden >= thr]
hc[, category := factor(fcase(
  aud,                          "Alcohol, coded",
  hidden,                       "Alcohol, hidden",
  !aud & !hidden & liver,       "Liver disease (viral/other)",
  !aud & !hidden & !liver & metab, "Metabolic only (MASLD)",
  default =                    "None identified"),
  levels = c("Alcohol, coded","Alcohol, hidden","Liver disease (viral/other)",
             "Metabolic only (MASLD)","None identified"))]
dec <- hc[, .N, by = category]
dec <- merge(data.table(category = factor(levels(hc$category), levels = levels(hc$category))),
             dec, by = "category", all.x = TRUE)
dec[is.na(N), N := 0]; setnames(dec, "N", "n")
dec[, pct := round(100*n/sum(n), 1)]; print(dec)
fwrite(dec, file.path(OUTDIR, "stage_e_burden.csv"))

dec[, category := factor(category, levels = rev(levels(hc$category)))]
p_b <- ggplot(dec, aes(x="", y=n, fill=category)) +
  geom_col(width=.6) + coord_flip() +
  geom_text(aes(label=paste0(pct,"%")), position=position_stack(vjust=.5),
            colour="white", size=3.4) +
  scale_fill_viridis_d(name=NULL, direction=-1) +
  labs(x = NULL, y = "HCC cases") +
  theme_lancet() +
  theme(legend.position="bottom", axis.text.y=element_blank())
save_fig(p_b, "Fig_E_burden", width = 170, height = 76)
cat("\n[PART 1 / AF engine] done.\n")

# ===========================================================================
# ===========================================================================
# PART 2 — Competing-risk interaction analysis (E2 build + E2b + E3)
#          Reuses `dt` built above. Exposure = coded alcohol (aud);
#          L axis = viral | other. Diagnostics (routing/at-risk/Fig_E2b)
#          are written but NOT used by the manuscript.
# ===========================================================================
# ===========================================================================
stopifnot(exists("dt"))

## --- E2: disjoint liver components + competing-risk outcome -----------------
dt[, viral := if ("viral" %in% names(dt)) viral else viral_hepatitis %in% TRUE]
if ("other_liver" %in% names(dt)) {
  dt[, other := other_liver %in% TRUE]
} else {
  dt[, other := (liver %in% TRUE) & !(viral %in% TRUE)]
  warning("other_liver not found -- derived as liver & !viral")
}
dt[, alc := aud %in% TRUE]
dt[, hcv := if ("hcv" %in% names(dt)) hcv else chC %in% TRUE]
dt[, viral_bd := if ("viral_bd" %in% names(dt)) viral_bd
   else ((chB %in% TRUE)|(chD %in% TRUE)) & !(chC %in% TRUE)]
stopifnot(all((dt$hcv | dt$viral_bd) == dt$viral))   # exact partition of viral

if (!"age_decompensated_cirrhosis_any" %in% names(dt))
  stop("age_decompensated_cirrhosis_any missing -- re-export it from Stage 0 (it is in `keep`).")
if (!"id" %in% names(dt))
  stop("patient id column 'id' missing in dt.")

# Etiology-neutral decompensation: this is the competing endpoint, and the
# exposure of interest is alcohol. An alcohol-exclusive flag would drop
# decompensations coded only as alcoholic cirrhosis and bias the interaction.
dt[, decompensated_cirrhosis_any := as.logical(decompensated_cirrhosis_any)]
dt[, age_decompensated_cirrhosis_any := as.numeric(age_decompensated_cirrhosis_any)]
dt[, decomp_hccfree := (decompensated_cirrhosis_any %in% TRUE) & (hcc %in% FALSE) &
     is.finite(age_decompensated_cirrhosis_any) &
     age_decompensated_cirrhosis_any >  age_entry &
     age_decompensated_cirrhosis_any <= age_out]

# ---------------------------------------------------------------------------
# FOUR-STATE COMPETING-RISK MACHINE (02/07/2026): the full trajectory space.
# First event on the age scale from age_entry determines the terminal state:
#   HCC     : hcc == TRUE               (exit = age_out = age at HCC)
#   decomp  : decomp_hccfree            (exit = age at DC-any, before any HCC)
#   death   : no liver event, died      (exit = age_out = age.max = age at death)
#   censor  : no liver event, alive     (exit = age_out = age.max = last contact)
# Rationale for using age_out as the death/censor exit: Stage 0 sets
# age_outcome = age at HCC if hcc, else age.max; for every non-HCC patient
# age.max is the age at last observed hospital contact, i.e. age at death for
# decedents and age at censoring for survivors. The `death` flag (death |
# palliative_care, built in Stage 0) separates the two. This splits the former
# lumped "censor" state so the manuscript can show the complete disposition
# (HCC vs decompensation vs competing death vs administrative censoring) and so
# absolute-risk (CIF) curves account for the competing mortality that removes
# patients from being at risk of a liver event.
if (!"death" %in% names(dt))
  stop("`death` column missing from t2d_regression.csv -- it is in Stage 0's keep list; re-export.")
dt[, death_flag := as.logical(death) %in% TRUE]

dt[, t_exit_cr := fcase(
  hcc %in% TRUE,  age_out,
  decomp_hccfree, age_decompensated_cirrhosis_any,
  default =       age_out)]
dt[, status_cr := factor(fcase(
  hcc %in% TRUE,                                 "HCC",
  decomp_hccfree,                                "decomp",
  !(hcc %in% TRUE) & !decomp_hccfree & death_flag, "death",
  default =                                       "censor"),
  levels = c("censor", "HCC", "decomp", "death"))]
d_cr <- dt[is.finite(t_exit_cr) & t_exit_cr > age_entry]
stopifnot(!anyDuplicated(d_cr$id))

cat(sprintf(paste0("\n[E2] four-state risk set: N=%s | HCC=%s | HCC-free decompensation=%s",
                   " | competing death=%s | censored=%s\n"),
            format(nrow(d_cr), big.mark=","),
            format(sum(d_cr$status_cr=="HCC"),    big.mark=","),
            format(sum(d_cr$status_cr=="decomp"), big.mark=","),
            format(sum(d_cr$status_cr=="death"),  big.mark=","),
            format(sum(d_cr$status_cr=="censor"), big.mark=",")))

RHS_DEC <- ~ alc*viral + alc*other + sex_f + fdep_i + ns(cci, 3) + smoke + metab
int_terms2 <- c("alcTRUE:viralTRUE", "alcTRUE:otherTRUE")
cox_int <- function(event) {
  f <- update(RHS_DEC, reformulate(".", response =
                                     sprintf("Surv(age_entry, t_exit_cr, status_cr=='%s')", event)))
  fit <- coxph(f, data = d_cr)
  cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  ok <- intersect(int_terms2, names(cf))
  data.table(outcome = event, term = ok, HR = exp(cf[ok]),
             lo95 = exp(cf[ok] - 1.96*se[ok]), hi95 = exp(cf[ok] + 1.96*se[ok]),
             p = 2*pnorm(-abs(cf[ok]/se[ok])))
}
cat("[E2] fitting cause-specific interaction models..\n")
int_tab <- rbind(cox_int("HCC"), cox_int("decomp"))
int_tab[, term := factor(term, levels = int_terms2,
                         labels = c("Alcohol x viral hepatitis", "Alcohol x other liver disease"))]
setorder(int_tab, term, outcome)
print(int_tab[, .(term, outcome, HR = round(HR,3),
                  CI = sprintf("%.2f-%.2f", lo95, hi95), p = signif(p,2))])
fwrite(int_tab, file.path(OUTDIR, "stage_e2_interaction.csv"))

## --- E2c: viral hepatitis split (HCV vs HBV/HDV vs other) -------------------
## Clinical-validity check. HCV in France is heavily co-morbid with alcohol
## (Schwarzinger et al, J Hepatol 2017); HBV/HDV much less so. If the model
## captures real co-exposure, the alcohol interaction should be carried by HCV.
RHS_HCV <- ~ alc*hcv + alc*viral_bd + alc*other + sex_f + fdep_i + ns(cci,3) + smoke + metab
it3 <- c("alcTRUE:hcvTRUE","alcTRUE:viral_bdTRUE","alcTRUE:otherTRUE")
cox_split <- function(event){
  f <- update(RHS_HCV, reformulate(".", response =
                                     sprintf("Surv(age_entry, t_exit_cr, status_cr=='%s')", event)))
  fit <- coxph(f, data = d_cr); cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  ok <- intersect(it3, names(cf))
  data.table(outcome = event, term = ok, HR = exp(cf[ok]),
             lo95 = exp(cf[ok]-1.96*se[ok]), hi95 = exp(cf[ok]+1.96*se[ok]),
             p = 2*pnorm(-abs(cf[ok]/se[ok])),
             n_exposed = c(sum(d_cr$alc & d_cr$hcv),
                           sum(d_cr$alc & d_cr$viral_bd),
                           sum(d_cr$alc & d_cr$other))[match(ok, it3)])
}
cat("\n[E2c] viral split: alcohol x HCV vs HBV/HDV vs other..\n")
int_split <- rbind(cox_split("HCC"), cox_split("decomp"))
int_split[, term := factor(term, levels = it3,
                           labels = c("Alcohol x HCV","Alcohol x HBV/HDV","Alcohol x other liver disease"))]
setorder(int_split, term, outcome)
print(int_split[, .(term, outcome, HR = round(HR,3),
                    CI = sprintf("%.2f-%.2f", lo95, hi95),
                    p = signif(p,2), n_exp = n_exposed)])
fwrite(int_split, file.path(OUTDIR, "stage_e2c_viral_split.csv"))

## --- E2b ------------------------------------------------------------------
d_cr[, L := (viral %in% TRUE) | (other %in% TRUE)]
d_cr[, cell4 := factor(fcase(alc &  L, "A+L+", alc & !L, "A+L-",
                             !alc &  L, "A-L+", default = "A-L-"),
                       levels = c("A-L-", "A+L-", "A-L+", "A+L+"))]
COV <- "+ sex_f + fdep_i + ns(cci, 3) + smoke + metab"

route <- d_cr[, .(n = .N,
                  HCC    = sum(status_cr == "HCC"),
                  decomp = sum(status_cr == "decomp"),
                  death  = sum(status_cr == "death"),
                  censor = sum(status_cr == "censor")), by = cell4]
route[, any_liver := HCC + decomp]
# Among first LIVER events only (HCC vs decomp): the trajectory split.
route[, pct_routed_to_decomp := round(100 * decomp / any_liver, 1)]
# Full disposition (of everyone in the cell): where does each exposure group go?
route[, `:=`(pct_HCC    = round(100 * HCC    / n, 1),
             pct_decomp = round(100 * decomp / n, 1),
             pct_death  = round(100 * death  / n, 1),
             pct_censor = round(100 * censor / n, 1))]
setorder(route, cell4)
cat("\n========== (1a) ROUTING: first LIVER endpoint by cell (HCC vs decomp) ==========\n")
print(route[, .(cell4, n, HCC, decomp, pct_routed_to_decomp)])
cat("\n========== (1b) FULL DISPOSITION by cell (4-state, % of cell) ==========\n")
print(route[, .(cell4, n, pct_HCC, pct_decomp, pct_death, pct_censor)])
fwrite(route, file.path(OUTDIR, "stage_e2b_routing.csv"))

reri_of <- function(event) {
  f <- as.formula(sprintf("Surv(age_entry, t_exit_cr, status_cr=='%s') ~ cell4 %s",
                          event, COV))
  fit <- coxph(f, data = d_cr, id = id)
  nm <- c("cell4A+L-", "cell4A-L+", "cell4A+L+")
  b <- coef(fit)[nm]; V <- vcov(fit)[nm, nm]
  H10 <- exp(b[1]); H01 <- exp(b[2]); H11 <- exp(b[3])
  reri <- H11 - H10 - H01 + 1
  g  <- c(-H10, -H01, H11); se <- sqrt(as.numeric(t(g) %*% V %*% g))
  data.table(outcome = event, HR_alc_only = round(H10, 2),
             HR_liver_only = round(H01, 2), HR_both = round(H11, 2),
             RERI = round(reri, 2),
             RERI_lo = round(reri - 1.96*se, 2), RERI_hi = round(reri + 1.96*se, 2))
}
cat("\n========== (2) RERI (additive-scale synergy) ==========\n")
reri_tab <- rbind(reri_of("HCC"), reri_of("decomp")); print(reri_tab)
fwrite(reri_tab, file.path(OUTDIR, "stage_e2b_reri.csv"))

fg_tab <- tryCatch({
  if (!requireNamespace("survival", quietly = TRUE))
    stop("package 'survival' not available")
  # survival::finegray() on the time-since-entry scale. The age scale has only
  # ~65 distinct integer values, so left truncation makes crprep expand
  # intractably; time since entry removes the truncation. Death enters as a
  # genuine competing cause. Robustness check only: the age-scale cause-specific
  # models above remain the primary analysis.
  d_fg <- copy(d_cr)
  d_fg[, fu := t_exit_cr - age_entry]
  d_fg <- d_fg[is.finite(fu) & fu > 0]
  d_fg[, status_fg := factor(as.character(status_cr),
                             levels = c("censor","HCC","decomp","death"))]
  fgHCC <- survival::finegray(
    Surv(fu, status_fg) ~ alc + viral + other + sex_f + fdep_i + cci + smoke + metab,
    data = as.data.frame(d_fg), etype = "HCC")
  fg <- coxph(Surv(fgstart, fgstop, fgstatus) ~ alc*viral + alc*other +
                sex_f + fdep_i + ns(cci, 3) + smoke + metab,
              data = fgHCC, weights = fgwt)
  cf <- coef(fg); se <- sqrt(diag(vcov(fg)))
  nm <- intersect(c("alcTRUE:viralTRUE", "alcTRUE:otherTRUE"), names(cf))
  data.table(model = "Fine-Gray subdistribution (HCC; death as competing cause)",
             term = nm, sHR = round(exp(cf[nm]), 3),
             lo95 = round(exp(cf[nm] - 1.96*se[nm]), 3),
             hi95 = round(exp(cf[nm] + 1.96*se[nm]), 3))
}, error = function(e) { cat("\nFine-Gray skipped:", conditionMessage(e), "\n"); NULL })
if (!is.null(fg_tab)) {
  cat("\n========== (3) FINE-GRAY subdistribution interaction (HCC) ==========\n")
  print(fg_tab); fwrite(fg_tab, file.path(OUTDIR, "stage_e2b_finegray.csv"))
}

ages <- seq(20, 85, by = 5)
atrisk <- rbindlist(lapply(ages, function(a)
  d_cr[, .(age = a, n_atrisk = sum(age_entry < a & t_exit_cr >= a)), by = cell4]))
atrisk <- dcast(atrisk, age ~ cell4, value.var = "n_atrisk")
fwrite(atrisk, file.path(OUTDIR, "stage_e2b_atrisk.csv"))

tryCatch({
  sf <- survfit(Surv(age_entry, t_exit_cr, status_cr) ~ cell4, data = d_cr, id = id)
  st <- sf$strata; grp <- sub("^cell4=", "", rep(names(st), st))
  cif <- data.table(age = sf$time, cell4 = grp)
  for (j in seq_along(sf$states)) cif[[ sf$states[j] ]] <- sf$pstate[, j]
  cif_long <- melt(cif, id.vars = c("age","cell4"),
                   measure.vars = intersect(c("HCC","decomp","death"), names(cif)),
                   variable.name = "event", value.name = "cif")
  cif_long[, event := factor(event, c("HCC","decomp","death"),
                             c("HCC", "HCC-free decompensated cirrhosis",
                               "Death without prior liver event"))]
  p <- ggplot(cif_long[age >= 40], aes(age, cif, colour = cell4)) +
    geom_step(linewidth = .7) + facet_wrap(~ event) +
    scale_colour_viridis_d(name = NULL, end = .9) +
    labs(x = "Age (years)", y = "Cumulative incidence") +
    theme_lancet() + theme(legend.position = "bottom")
  save_fig(p, "Fig_E2b_routing", width = 170, height = 81)
}, error = function(e) cat("\nDiagnostic figure skipped:", conditionMessage(e), "\n"))
cat("\n[E2b] done.\n")

## --- E3: honest additive-attribution figure -------------------------------
reri <- fread(file.path(OUTDIR, "stage_e2b_reri.csv"))
comp <- reri[, .(
  outcome,
  `Baseline`                   = 1,
  `Excess: alcohol`            = HR_alc_only   - 1,
  `Excess: liver risk factors` = HR_liver_only - 1,
  `Excess: interaction (RERI)` = RERI,
  HR_both, RERI, RERI_lo, RERI_hi,
  mult_int = round(HR_both / (HR_alc_only * HR_liver_only), 2)
)]
lev <- c("Baseline","Excess: alcohol","Excess: liver risk factors","Excess: interaction (RERI)")
long <- melt(comp, id.vars = "outcome", measure.vars = lev,
             variable.name = "component", value.name = "contribution")
long[, component := factor(component, levels = rev(lev))]
long[, outcome := factor(outcome, levels = c("HCC","decomp"),
                         labels = c("HCC", "HCC-free\ndecompensation"))]
lab <- comp[, .(outcome = factor(outcome, levels = c("HCC","decomp"),
                                 labels = c("HCC","HCC-free\ndecompensation")),
                HR_both, RERI, RERI_lo, RERI_hi, mult_int)]
cols <- c("Baseline" = "grey80", "Excess: alcohol" = "#3b528b",
          "Excess: liver risk factors" = "#21918c",
          "Excess: interaction (RERI)" = "#b5176b")
p <- ggplot(long, aes(outcome, contribution, fill = component)) +
  geom_col(width = .62, colour = "white", linewidth = .3) +
  geom_text(data = lab, inherit.aes = FALSE,
            aes(outcome, HR_both, label = sprintf("joint HR %.1f", HR_both)),
            vjust = -0.6, size = 3.6, fontface = "bold") +
  geom_text(data = lab, inherit.aes = FALSE,
            aes(outcome, HR_both * 0.5,
                label = sprintf("RERI %.1f\n(%.1f–%.1f)\nmult. int. %.2f",
                                RERI, RERI_lo, RERI_hi, mult_int)),
            colour = "white", size = 3.0, lineheight = .9) +
  scale_fill_manual(values = cols, name = NULL,
                    breaks = lev, guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Cause-specific hazard ratio vs unexposed (A−L−)") +
  theme_lancet() +
  theme(legend.position = "bottom", plot.subtitle = element_text(size = 8.5),
        panel.grid.major.x = element_blank())
save_fig(p, "Fig_E2c_reri", width = 170, height = 105)
cat("Wrote Figures/Fig_E2c_reri.jpg\n")
print(comp[, .(outcome, HR_both, RERI, RERI_lo, RERI_hi, mult_int)])
cat("\n[PART 2 / competing-risk] done. Stage E complete.\n")
## --- Accumulate key results into the single pipeline JSON -------------------
source("results_json.R")
save_results("stage_e", list(
  AF                = jdt(af_tab),
  HR                = jdt(hr_tab),
  burden            = jdt(dec),
  interaction_cs    = jdt(int_tab),
  interaction_viral_split = jdt(int_split),
  routing           = jdt(route),
  reri              = jdt(reri_tab),
  finegray          = if (!is.null(fg_tab)) jdt(fg_tab) else NULL,
  risk_set = list(
    N       = nrow(d_cr),
    HCC     = sum(d_cr$status_cr == "HCC"),
    decomp  = sum(d_cr$status_cr == "decomp"),
    death   = sum(d_cr$status_cr == "death"),
    censor  = sum(d_cr$status_cr == "censor")),
  hidden_lower = round(floor_lo, 3),
  hidden_upper = round(m_post, 3)
))