# Stage G — HCC versus HCC-free decompensated cirrhosis.
# Must be sourced in the same session, after stage_e.R: it reuses `d_cr`,
# `t_exit_cr`, `status_cr`, `p_lower`, `p_upper` and the AF/HR engine
# (`af_of`, `extract_hr`, `rubin_pool`) rather than recomputing them.
# In:  Outputs/stage_d_grp.csv (+ Stage E objects in session)
# Out: stage_g_AF_decomp.csv, stage_g_AF_comparison.csv,
#      stage_g_incidence_by_driver.csv, stage_g_routing_OR.csv

stopifnot(exists("d_cr"), exists("af_of"), exists("extract_hr"),
          exists("rubin_pool"), exists("hr_terms"), exists("hr_labels"),
          exists("M"), exists("SAMPLE_N"), exists("OUTDIR"))

cat("\n===========================================================\n")
cat("STAGE G -- HCC vs HCC-free decompensation, mirrored analysis\n")
cat("===========================================================\n")

## ===========================================================================
## (A) ROUTING HYPOTHESIS: Hidden sAUD vs Coded AUD -- which trajectory?
## ===========================================================================

grp <- fread(file.path(OUTDIR, "stage_d_grp.csv"))          # id, sAUD_candidate, pscore
d_cr2 <- merge(d_cr, grp, by = "id", all.x = TRUE)
if (anyNA(d_cr2$sAUD_candidate))
  warning(sprintf("%d patients in d_cr have no match in stage_d_grp.csv -- check id type/consistency.",
                  sum(is.na(d_cr2$sAUD_candidate))))

d_cr2[, driver3 := factor(fcase(
  alc,                              "Coded AUD",
  !alc & sAUD_candidate %in% TRUE,  "Hidden sAUD candidate",
  !alc,                             "Residual non-AUD",
  default =                         NA_character_),
  levels = c("Residual non-AUD", "Hidden sAUD candidate", "Coded AUD"))]

## (A0) FULL four-state disposition by driver3 (everyone, not just liver events)
## -- the complete trajectory picture: HCC / decomp / competing death / censor.
dispo <- d_cr2[!is.na(driver3), .N, by = .(driver3, status_cr)]
dispo_w <- dcast(dispo, driver3 ~ status_cr, value.var = "N", fill = 0)
tot <- d_cr2[!is.na(driver3), .N, by = driver3]
dispo_pct <- merge(dispo_w, tot, by = "driver3")
for (s in c("HCC","decomp","death","censor"))
  if (s %in% names(dispo_pct)) dispo_pct[, (paste0("pct_", s)) := round(100 * get(s) / N, 1)]
cat("\n--- (A0) Full four-state disposition by driver3 (% of group) ---\n")
print(dispo_pct[, c("driver3","N", grep("^pct_", names(dispo_pct), value = TRUE)), with = FALSE])
fwrite(dispo_pct, file.path(OUTDIR, "stage_g_disposition_by_driver3.csv"))

## (A) Among patients who actually experienced a first LIVER event, which one?
## (censored / death-without-liver-event patients carry no routing information).
route_h <- d_cr2[status_cr %in% c("HCC", "decomp")]
route_h[, first_event := factor(as.character(status_cr), levels = c("decomp", "HCC"))]

tab_route <- route_h[, .N, by = .(driver3, first_event)]
tab_route[, pct := round(100 * N / sum(N), 1), by = driver3]
cat("\n--- Routing (first liver event) by driver3 ---\n")
print(dcast(tab_route, driver3 ~ first_event, value.var = c("N", "pct")))

## Direct pairwise test: Hidden sAUD vs Coded AUD, HCC-first vs decomp-first
sub <- droplevels(route_h[driver3 %in% c("Coded AUD", "Hidden sAUD candidate")])
ct <- table(sub$driver3, sub$first_event)
cat("\n--- Contingency table (Coded AUD vs Hidden sAUD candidate) ---\n")
print(ct); print(round(100 * prop.table(ct, margin = 1), 1))
cat("\nChi-squared test of homogeneity:\n"); print(chisq.test(ct))

fit_route <- glm(first_event == "HCC" ~ driver3 + sex_f + fdep_i + ns(cci, 3) + smoke + metab,
                 data = sub, family = binomial())
or_tab <- as.data.table(exp(cbind(OR = coef(fit_route), confint(fit_route))), keep.rownames = "term")
cat("\n--- Adjusted OR of routing to HCC (vs decomp), Hidden sAUD vs Coded AUD ref ---\n")
print(or_tab[term %like% "driver3"])
fwrite(tab_route, file.path(OUTDIR, "stage_g_routing_by_driver3.csv"))
fwrite(or_tab, file.path(OUTDIR, "stage_g_routing_OR.csv"))

## --- (B) Attributable fraction for decompensation ---------------------------
## Same engine as Stage E Part 1,
##     refit on the competing-risk-aware sample (censored at HCC).
## ===========================================================================

fit_af_decomp <- function(d) {
  f <- coxph(Surv(age_entry, t_exit_cr, status_cr == "decomp") ~ alc * liver + sex_f +
               fdep_i + ns(cci, 3) + smoke + metab, data = d)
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
  n_degen <- apply(af_mat, 1, function(z) sum(!is.finite(z)))
  if (any(n_degen > 0))
    cat(sprintf("  [note] decomp %s: non-identifiable AF draws (of %d): %s\n",
                pcol, M, paste(sprintf("%s=%d", rownames(af_mat), n_degen), collapse=", ")))
  af_out <- data.table(estimand = rownames(af_mat),
                       est   = rowMeans(af_mat, na.rm = TRUE),
                       mc_sd = apply(af_mat, 1, sd, na.rm = TRUE))
  list(af = af_out, hr = rubin_pool(lapply(draws, `[[`, "hr")))
}

cat("\nDECOMP -- LOWER bound..\n"); bound_lo_dc <- run_bound_decomp("p_lower")
cat("DECOMP -- UPPER bound..\n");  bound_hi_dc <- run_bound_decomp("p_upper")
res_lo_dc <- bound_lo_dc$af; res_hi_dc <- bound_hi_dc$af

d_naive_dc <- d_cr[sample(.N, min(SAMPLE_N, .N))]; d_naive_dc[, alc := aud]
naive_dc <- fit_af_decomp(d_naive_dc)$af

af_tab_dc <- rbind(
  data.table(model = "Naive (coded AUD only)", estimand = names(naive_dc), est = naive_dc, mc_sd = NA),
  cbind(model = "Corrected LOWER (drift floor)", res_lo_dc),
  cbind(model = "Corrected UPPER (de-biased PU)", res_hi_dc))
cat("\n================= ATTRIBUTABLE FRACTIONS -- DECOMPENSATION =================\n")
print(af_tab_dc[order(estimand, model)])
fwrite(af_tab_dc, file.path(OUTDIR, "stage_g_AF_decomp.csv"))

alc_dc <- af_tab_dc[estimand == "alcohol"]
up_dc <- alc_dc[model %like% "UPPER", est]
if (!is.finite(up_dc)) {
  cat(sprintf(paste0("\nHEADLINE  AF_alcohol(decomp): naive=%.2f  ->  design-based LOWER bound %.2f\n",
                     "  (PU de-biased UPPER bound non-identifiable for decompensation: model-based\n",
                     "   attribution degenerates to ~1.0 under near-deterministic imputed exposure;\n",
                     "   report the drift-anchored lower bound as the headline, per project policy.)\n"),
              alc_dc[model %like% "Naive", est], alc_dc[model %like% "LOWER", est]))
} else {
  cat(sprintf("\nHEADLINE  AF_alcohol(decomp): naive=%.2f  ->  corrected band [%.2f , %.2f]\n",
              alc_dc[model %like% "Naive", est],
              alc_dc[model %like% "LOWER", est], up_dc))
}

## Side-by-side comparison table -- THE key deliverable for the two-trajectory framing
af_tab_hcc <- fread(file.path(OUTDIR, "stage_e_AF.csv"))
compare_af <- rbind(cbind(outcome = "HCC", af_tab_hcc), cbind(outcome = "Decompensation", af_tab_dc))
setorder(compare_af, estimand, outcome, model)
cat("\n========== AF COMPARISON: HCC vs Decompensation, side by side ==========\n")
print(compare_af[estimand == "alcohol"])
fwrite(compare_af, file.path(OUTDIR, "stage_g_AF_comparison.csv"))

## ===========================================================================
## (C) Cause-specific incidence by driver -- shared person-time denominator
##     (mirrors Stage A's incidence table, extended to both endpoints)
## ===========================================================================

d_cr[, driver := factor(fcase(
  aud,                          "Alcohol (coded)",
  !aud & liver,                 "Liver disease (viral/other)",
  !aud & !liver & metab,        "Metabolic only (MASLD)",
  default =                     "None identified"),
  levels = c("Alcohol (coded)","Liver disease (viral/other)",
             "Metabolic only (MASLD)","None identified"))]
d_cr[, pt := t_exit_cr - age_entry]

inc_tab <- d_cr[, .(
  n = .N,
  person_years          = round(sum(pt), 0),
  HCC                   = sum(status_cr == "HCC"),
  decomp                = sum(status_cr == "decomp"),
  death                 = sum(status_cr == "death"),
  inc_HCC_per1000py     = round(1000 * sum(status_cr == "HCC")    / sum(pt), 2),
  inc_decomp_per1000py  = round(1000 * sum(status_cr == "decomp") / sum(pt), 2),
  inc_death_per1000py   = round(1000 * sum(status_cr == "death")  / sum(pt), 2)
), by = driver]
setorder(inc_tab, -inc_HCC_per1000py)
cat("\n========== Cause-specific incidence by driver (shared person-time) ==========\n")
print(inc_tab)
fwrite(inc_tab, file.path(OUTDIR, "stage_g_incidence_by_driver.csv"))

inc_tab_sex <- d_cr[, .(
  n = .N, person_years = round(sum(pt), 0),
  inc_HCC_per1000py    = round(1000 * sum(status_cr == "HCC")    / sum(pt), 2),
  inc_decomp_per1000py = round(1000 * sum(status_cr == "decomp") / sum(pt), 2)
), by = .(driver, sex_f)]
setorder(inc_tab_sex, driver, sex_f)
cat("\n--- By sex ---\n"); print(inc_tab_sex)
fwrite(inc_tab_sex, file.path(OUTDIR, "stage_g_incidence_by_driver_sex.csv"))

cat("\n[Stage G] done.\n")
## --- Accumulate key results into the single pipeline JSON -------------------
source("results_json.R")
save_results("stage_g", list(
  disposition_by_driver = jdt(dispo_pct),
  routing_OR            = jdt(or_tab[term %like% "driver3"]),
  AF_decomp             = jdt(af_tab_dc),
  AF_comparison         = jdt(compare_af),
  incidence_by_driver   = jdt(inc_tab)
))
