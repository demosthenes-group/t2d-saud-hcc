# ===========================================================================
# Stage G — HCC versus HCC-free decompensated cirrhosis (two-trajectory framing)
# ---------------------------------------------------------------------------
# Self-contained (or reuses Stage E objects if sourced in the same session).
# Builds the competing-risk first-liver-event dataset (`d_cr`, `t_exit_cr`,
# `status_cr`: HCC vs HCC-free decompensation vs extrahepatic death vs censor)
# and evaluates:
#   (A) Routing hypothesis: Hidden sAUD vs Coded AUD (HCC-first vs decomp-first)
#   (B) Attributable fraction & Rubin-pooled aHRs for decompensation
#   (C) Cause-specific incidence by driver on shared person-time denominator
# In:  Doc/t2d_regression.csv, Outputs/stage_d_grp.csv, Outputs/stage_e_AF.csv
# Out: Outputs/stage_g_disposition_by_driver3.csv, stage_g_routing_by_driver3.csv,
#      stage_g_routing_OR.csv, stage_g_AF_decomp.csv, stage_g_AF_comparison.csv,
#      stage_g_incidence_by_driver.csv, stage_g_incidence_by_driver_sex.csv
# ===========================================================================

library(data.table)
library(survival)
library(splines)

set.seed(20260616)
OUTDIR <- "Outputs"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
if (!exists("M"))        M        <- 20
if (!exists("SAMPLE_N")) SAMPLE_N <- 5e5

cat("\n===========================================================\n")
cat("STAGE G -- HCC vs HCC-free decompensation, mirrored analysis\n")
cat("===========================================================\n")

## 0. Load & construct competing-risks first-event dataset (`d_cr`) ----------
PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id          = "anonyme",
  sexe        = "sexe",
  age_entry   = "age.min",
  age_out     = "age_outcome",
  age_decomp  = "age_decompensated_cirrhosis_any",
  hcc         = "hepatocellular_carcinoma",
  decomp_any  = "decompensated_cirrhosis_any",
  death       = "death",
  aud         = "alcohol_use_disorders",
  liver       = "liver_related_risk_factors",
  smoke       = "smoking",
  metab       = "metabolic_syndrome",
  fdep        = "fdep15_Q5",
  cci         = "wcci"
)

hdr  <- names(fread(PATH, nrows = 0))
d_cr <- fread(PATH, select = intersect(unlist(CC), hdr))
setnames(d_cr, unlist(CC), names(CC), skip_absent = TRUE)

for (v in c("hcc", "decomp_any", "death", "aud", "liver", "smoke", "metab"))
  if (v %in% names(d_cr)) d_cr[, (v) := as.logical(get(v))]

d_cr[, sex_f  := as.integer(sexe == 2)]
d_cr[, fdep_i := as.integer(addNA(factor(fdep)))]
d_cr[, `:=`(
  age_entry  = as.numeric(age_entry),
  age_out    = as.numeric(age_out),
  age_decomp = as.numeric(age_decomp)
)]
d_cr <- d_cr[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]

# Competing-risks first-event exit time & status (decompensation prior to HCC)
has_prior_decomp <- d_cr$decomp_any & is.finite(d_cr$age_decomp) &
  d_cr$age_decomp > d_cr$age_entry & d_cr$age_decomp < d_cr$age_out

d_cr[, t_exit_cr := fifelse(has_prior_decomp, age_decomp, age_out)]
d_cr[, status_cr := factor(fcase(
  has_prior_decomp, "decomp",
  hcc,              "HCC",
  death,            "death",
  default =         "censor"
), levels = c("censor", "HCC", "decomp", "death"))]
d_cr[, alc := aud]

## Merge Stage D's OOF scores & group flags ----------------------------------
grp <- fread(file.path(OUTDIR, "stage_d_grp.csv"))
d_cr2 <- merge(d_cr, grp, by = "id", all.x = TRUE)
if (anyNA(d_cr2$sAUD_candidate))
  warning(sprintf("%d patients in d_cr have no match in stage_d_grp.csv.",
                  sum(is.na(d_cr2$sAUD_candidate))))

d_cr2[, driver3 := factor(fcase(
  alc,                             "Coded AUD",
  !alc & sAUD_candidate %in% TRUE, "Hidden sAUD candidate",
  !alc,                            "Residual non-AUD",
  default =                        NA_character_
), levels = c("Residual non-AUD", "Hidden sAUD candidate", "Coded AUD"))]

## (A0) Full four-state disposition by driver3 -------------------------------
dispo     <- d_cr2[!is.na(driver3), .N, by = .(driver3, status_cr)]
dispo_w   <- dcast(dispo, driver3 ~ status_cr, value.var = "N", fill = 0)
tot       <- d_cr2[!is.na(driver3), .N, by = driver3]
dispo_pct <- merge(dispo_w, tot, by = "driver3")
for (s in c("HCC", "decomp", "death", "censor"))
  if (s %in% names(dispo_pct))
    dispo_pct[, (paste0("pct_", s)) := round(100 * get(s) / N, 1)]

cat("\n--- (A0) Full four-state disposition by driver3 (% of group) ---\n")
print(dispo_pct[, c("driver3", "N", grep("^pct_", names(dispo_pct), value = TRUE)), with = FALSE])
fwrite(dispo_pct, file.path(OUTDIR, "stage_g_disposition_by_driver3.csv"))

## (A) Routing hypothesis among patients experiencing a first liver event ----
route_h <- d_cr2[status_cr %in% c("HCC", "decomp")]
route_h[, first_event := factor(as.character(status_cr), levels = c("decomp", "HCC"))]

tab_route <- route_h[, .N, by = .(driver3, first_event)]
tab_route[, pct := round(100 * N / sum(N), 1), by = driver3]
cat("\n--- Routing (first liver event) by driver3 ---\n")
print(dcast(tab_route, driver3 ~ first_event, value.var = c("N", "pct")))

sub <- droplevels(route_h[driver3 %in% c("Coded AUD", "Hidden sAUD candidate")])
ct  <- table(sub$driver3, sub$first_event)
cat("\n--- Contingency table (Coded AUD vs Hidden sAUD candidate) ---\n")
print(ct); print(round(100 * prop.table(ct, margin = 1), 1))
cat("\nChi-squared test of homogeneity:\n"); print(chisq.test(ct))

fit_route <- glm(first_event == "HCC" ~ driver3 + sex_f + factor(fdep_i) + ns(cci, 3) + smoke + metab,
                 data = sub, family = binomial())
cf_r <- coef(fit_route); se_r <- sqrt(diag(vcov(fit_route)))
or_tab <- data.table(
  term = names(cf_r),
  OR   = exp(cf_r),
  lo95 = exp(cf_r - 1.96 * se_r),
  hi95 = exp(cf_r + 1.96 * se_r)
)
cat("\n--- Adjusted OR of routing to HCC (vs decomp), Hidden sAUD vs Coded AUD ref ---\n")
print(or_tab[term %like% "driver3"])
fwrite(tab_route, file.path(OUTDIR, "stage_g_routing_by_driver3.csv"))
fwrite(or_tab,    file.path(OUTDIR, "stage_g_routing_OR.csv"))

## (B) Attributable fraction for decompensation ------------------------------
# Construct p_lower / p_upper on d_cr using Stage C's band and Stage D's OOF pscore
band <- tryCatch(fread(file.path(OUTDIR, "stage_c_hidden_band.csv")), error = function(e) NULL)
floor_lo <- if (!is.null(band)) mean(band$hidden_lower) else 0.12
upper_hi <- if (!is.null(band)) mean(band$hidden_pi_C)  else 0.37

d_cr <- merge(d_cr, grp[, .(id, pscore)], by = "id", all.x = TRUE)
d_cr[, rk := frank(pscore, ties.method = "average") / .N, by = .(aud, sex_f)]
# Calibrate smooth probabilities on non-AUD matching the lower and upper mass
m_rk <- d_cr[aud == FALSE, mean(rk, na.rm = TRUE)]
d_cr[, p_lower := fifelse(aud, 1, pmin(1, rk * (floor_lo / m_rk)))]
d_cr[, p_upper := fifelse(aud, 1, pmin(1, rk * (upper_hi / m_rk)))]

af_of <- function(fit, d, var) {
  e1 <- sum(predict(fit, d, type = "expected"), na.rm = TRUE)
  d0 <- copy(d); set(d0, j = var, value = FALSE)
  e0 <- sum(predict(fit, d0, type = "expected"), na.rm = TRUE)
  (e1 - e0) / e1
}

hr_terms  <- c("alcTRUE", "liverTRUE", "alcTRUE:liverTRUE", "smokeTRUE", "metabTRUE")
extract_hr <- function(f) {
  cf <- coef(f); v <- vcov(f); ok <- hr_terms[hr_terms %in% names(cf)]
  data.table(term = ok, logHR = unname(cf[ok]), se = unname(sqrt(diag(v)[ok])))
}
rubin_pool <- function(hr_list) {
  rbindlist(hr_list, idcol = "imp")[, {
    qbar <- mean(logHR); Wbar <- mean(se^2)
    B    <- if (.N > 1) stats::var(logHR) else 0
    Tvar <- Wbar + B * (1 + 1 / .N)
    .(logHR = qbar, se = sqrt(Tvar))
  }, by = term]
}

fit_af_decomp <- function(d) {
  f <- coxph(Surv(age_entry, t_exit_cr, status_cr == "decomp") ~ alc * liver + sex_f +
               factor(fdep_i) + ns(cci, 3) + smoke + metab, data = d)
  list(af = c(alcohol = af_of(f, d, "alc"), liver = af_of(f, d, "liver")),
       hr = extract_hr(f))
}

run_bound_decomp <- function(pcol) {
  draws <- lapply(seq_len(M), function(m) {
    d <- d_cr[sample(.N, min(SAMPLE_N, .N))]
    d[, alc := aud | (runif(.N) < get(pcol))]
    fit_af_decomp(d)
  })
  af_mat <- sapply(draws, `[[`, "af")
  af_out <- data.table(
    estimand = rownames(af_mat),
    est      = rowMeans(af_mat, na.rm = TRUE),
    mc_sd    = apply(af_mat, 1, sd, na.rm = TRUE)
  )
  list(af = af_out, hr = rubin_pool(lapply(draws, `[[`, "hr")))
}

cat("\nDECOMP -- LOWER bound..\n"); bound_lo_dc <- run_bound_decomp("p_lower")
cat("DECOMP -- UPPER bound..\n");  bound_hi_dc <- run_bound_decomp("p_upper")
res_lo_dc <- bound_lo_dc$af; res_hi_dc <- bound_hi_dc$af

d_naive_dc <- d_cr[sample(.N, min(SAMPLE_N, .N))]; d_naive_dc[, alc := aud]
naive_dc <- fit_af_decomp(d_naive_dc)$af

af_tab_dc <- rbind(
  data.table(model = "Naive (coded AUD only)", estimand = names(naive_dc), est = naive_dc, mc_sd = NA_real_),
  cbind(model = "Corrected LOWER (drift floor)", res_lo_dc),
  cbind(model = "Corrected UPPER (de-biased PU)", res_hi_dc)
)
cat("\n================= ATTRIBUTABLE FRACTIONS -- DECOMPENSATION =================\n")
print(af_tab_dc[order(estimand, model)])
fwrite(af_tab_dc, file.path(OUTDIR, "stage_g_AF_decomp.csv"))

af_tab_hcc <- fread(file.path(OUTDIR, "stage_e_AF.csv"))
compare_af <- rbind(cbind(outcome = "HCC", af_tab_hcc), cbind(outcome = "Decompensation", af_tab_dc))
setorder(compare_af, estimand, outcome, model)
cat("\n========== AF COMPARISON: HCC vs Decompensation, side by side ==========\n")
print(compare_af[estimand == "alcohol"])
fwrite(compare_af, file.path(OUTDIR, "stage_g_AF_comparison.csv"))

## (C) Cause-specific incidence by driver -- shared person-time denominator --
d_cr[, driver := factor(fcase(
  aud,                   "Alcohol (coded)",
  !aud & liver,          "Liver disease (viral/other)",
  !aud & !liver & metab, "Metabolic only (MASLD)",
  default =              "None identified"
), levels = c("Alcohol (coded)", "Liver disease (viral/other)",
              "Metabolic only (MASLD)", "None identified"))]
d_cr[, pt := t_exit_cr - age_entry]

inc_tab <- d_cr[, .(
  n                    = .N,
  person_years         = round(sum(pt), 0),
  HCC                  = sum(status_cr == "HCC"),
  decomp               = sum(status_cr == "decomp"),
  death                = sum(status_cr == "death"),
  inc_HCC_per1000py    = round(1000 * sum(status_cr == "HCC")    / sum(pt), 2),
  inc_decomp_per1000py = round(1000 * sum(status_cr == "decomp") / sum(pt), 2),
  inc_death_per1000py  = round(1000 * sum(status_cr == "death")  / sum(pt), 2)
), by = driver]
setorder(inc_tab, -inc_HCC_per1000py)
cat("\n========== Cause-specific incidence by driver (shared person-time) ==========\n")
print(inc_tab)
fwrite(inc_tab, file.path(OUTDIR, "stage_g_incidence_by_driver.csv"))

inc_tab_sex <- d_cr[, .(
  n                    = .N,
  person_years         = round(sum(pt), 0),
  inc_HCC_per1000py    = round(1000 * sum(status_cr == "HCC")    / sum(pt), 2),
  inc_decomp_per1000py = round(1000 * sum(status_cr == "decomp") / sum(pt), 2)
), by = .(driver, sex_f)]
setorder(inc_tab_sex, driver, sex_f)
fwrite(inc_tab_sex, file.path(OUTDIR, "stage_g_incidence_by_driver_sex.csv"))

cat("\n[Stage G] done.\n")
source("R/results_json.R")
save_results("stage_g", list(
  disposition_by_driver = jdt(dispo_pct),
  routing_OR            = jdt(or_tab[term %like% "driver3"]),
  AF_decomp             = jdt(af_tab_dc),
  AF_comparison         = jdt(compare_af),
  incidence_by_driver   = jdt(inc_tab)
))