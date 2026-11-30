# Stage C — ascertainment of coded AUD, PU class prior, and the design-based
# lower bound on the hidden fraction.
# In:  Doc/t2d_regression.csv, Outputs/stage_b_viral_sensitivity.csv
# Out: Outputs/stage_c_hidden_band.csv, Outputs/stage_c_pu.csv, Outputs/triangulation_BC.csv

library(data.table)
library(splines)
library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()

set.seed(20260616)
OUTDIR <- "Outputs"
FIGDIR <- "Figures"
B_BOOT <- 500
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id        = "anonyme",
  sexe      = "sexe",
  age_entry = "age.min",
  age_out   = "age_outcome",
  D_entry   = "D_entry",
  D_out     = "D_outcome",
  D_aud     = "D_alcohol_use_disorders_all",
  hcc       = "hepatocellular_carcinoma",
  aud       = "alcohol_use_disorders",
  cirr      = "cirrhosis",
  liver     = "liver_related_risk_factors",
  smoke     = "smoking",
  obes      = "obesity",
  htn       = "hypertension",
  lipid     = "hyperlipemia",
  metab     = "metabolic_syndrome",
  fdep      = "fdep15_Q5",
  cci       = "wcci"
)

hdr <- names(fread(PATH, nrows = 0))
dt  <- fread(PATH, select = intersect(unlist(CC), hdr))
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
stopifnot(all(c("D_entry", "D_out", "D_aud") %in% names(dt)))

for (v in c("hcc", "aud", "cirr", "liver", "smoke", "obes", "htn", "lipid", "metab"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]

dt[, sex := factor(sexe, c(1, 2), c("Male", "Female"))]
if (!"metab" %in% names(dt))
  dt[, metab := (obes + htn + lipid) >= 2]   # defensive 2-of-3 fallback

for (v in c("D_entry", "D_out", "D_aud"))
  dt[, (v) := as.IDate(get(v))]

dt[, fu   := pmax(as.numeric(D_out - D_entry) / 365.25, 1 / 365)]
dt[, fdep := addNA(factor(fdep))]   # missing deprivation kept as explicit level
dt[, `:=`(age_entry = as.numeric(age_entry),
          age_out   = as.numeric(age_out))]

# Canonical restriction matching Stages A/B/E
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]

# PART 1 — ascertainment at index --------------------------------------------
dt[, entry_year := year(D_entry)]
dt[, aud_12m := !is.na(D_aud) &
     D_aud >= D_entry & as.numeric(D_aud - D_entry) <= 365]

coh <- dt[fu >= 1 & entry_year <= 2019 & (is.na(D_aud) | D_aud >= D_entry)]
cat(sprintf(
  "Cohort for ascertainment model: %s (AUD <=12m: %s)\n",
  format(nrow(coh), big.mark = ","),
  format(sum(coh$aud_12m), big.mark = ",")
))

fit_drift <- glm(
  aud_12m ~ ns(entry_year, 3) + sex + cirr + liver + smoke + metab + ns(age_entry, 3),
  data = coh,
  family = binomial
)

ref <- CJ(
  entry_year = 2011:2019,
  sex        = c("Male", "Female"),
  cirr       = FALSE,
  liver      = FALSE,
  smoke      = FALSE,
  metab      = FALSE,
  age_entry  = 65,
  unique     = TRUE
)
ref[, p_coded := predict(fit_drift, ref, type = "response")]
print(dcast(ref, entry_year ~ sex, value.var = "p_coded"))

p_drift <- ggplot(ref, aes(entry_year, 100 * p_coded, colour = sex)) +
  geom_line(linewidth = 1) +
  geom_point() +
  scale_x_continuous(breaks = 2011:2019) +
  scale_colour_viridis_d(end = 0.7, name = NULL) +
  labs(x = "Year of cohort entry", y = "AUD coded within 12m of entry (%)") +
  theme_lancet() +
  theme(legend.position = "top")
save_fig(p_drift, "Fig_C_drift", width = 170, height = 106)

rm(coh); gc(verbose = FALSE)

# PART 2 — PU class prior (Elkan-Noto) ---------------------------------------
# Note: Here `cirr`, `liver`, and `fu` model clinical ascertainment probability
# P(S=1 | Y=1, X) per Elkan-Noto (observational propensity), unlike Stage D's
# etiological risk classifier which excludes liver variables and `fu`.
prop <- glm(
  aud ~ ns(log(fu), 3) + cirr + liver + smoke + metab + fdep + ns(cci, 3) + sex,
  data = dt,
  family = binomial
)
dt[, ehat := predict(prop, newdata = dt, type = "response")]

hccd <- dt[hcc == TRUE & is.finite(ehat)]
en_est <- function(ey, en) {
  c_s <- mean(ey)
  c(c = c_s, pi = mean(pmin(en / c_s, 1)))
}

pu <- rbindlist(lapply(c("Male", "Female"), function(s) {
  d   <- hccd[sex == s]
  e_y <- d[aud == TRUE, ehat]
  e_n <- d[aud == FALSE, ehat]
  pt  <- en_est(e_y, e_n)
  bt  <- replicate(B_BOOT, en_est(sample(e_y, length(e_y), TRUE), sample(e_n, length(e_n), TRUE)))
  qci <- function(v) quantile(v, c(.025, .975), na.rm = TRUE)
  cci <- qci(bt["c", ])
  pci <- qci(bt["pi", ])
  data.table(
    sex      = s,
    n_nonaud = length(e_n),
    n_aud    = length(e_y),
    c_sex    = pt["c"],
    c_lo     = cci[1],
    c_hi     = cci[2],
    pi_C     = pt["pi"],
    pi_C_lo  = pci[1],
    pi_C_hi  = pci[2]
  )
}))
print(pu)
fwrite(pu, file.path(OUTDIR, "stage_c_pu.csv"))

# TRIANGULATION (Stage B age ceilings vs Stage C PU prior) -------------------
fB <- file.path(OUTDIR, "stage_b_viral_sensitivity.csv")
if (file.exists(fB)) {
  b <- fread(fB)[stratum %in% c("Male", "Female"), .(
    sex           = stratum,
    pi_B_ceiling  = pi_upper_all,
    pi_B_nonviral = pi_upper_nonviral
  )]
  tri <- merge(pu[, .(sex, pi_C, pi_C_lo, pi_C_hi, c_sex)], b, by = "sex")
  tri[, under_ceiling := pi_C <= pi_B_ceiling]
  cat("\n========== TRIANGULATION  B (age ceilings) vs C (PU) ==========\n")
  print(tri)
  fwrite(tri, file.path(OUTDIR, "triangulation_BC.csv"))
} else {
  cat("\n(stage_b_viral_sensitivity.csv not found - run Stage B first)\n")
}

# ---- Separability diagnostic and sex-specific design-based lower bound -----
overlap <- function(a, b, n = 512) {
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  rng <- range(c(a, b))
  bw  <- mean(c(bw.nrd0(a), bw.nrd0(b)))
  fa  <- density(a, from = rng[1], to = rng[2], n = n, bw = bw)$y
  fb  <- density(b, from = rng[1], to = rng[2], n = n, bw = bw)$y
  sum(pmin(fa, fb)) * diff(rng) / (n - 1)
}

sep <- rbindlist(lapply(c("Male", "Female"), function(s) {
  d <- hccd[sex == s]
  data.table(sex = s, ehat_overlap = round(overlap(d[aud == TRUE, ehat], d[aud == FALSE, ehat]), 3))
}))
cat("\n--- Propensity-score overlap among HCC (1 = no separability) ---\n")
print(sep)

hcc_all <- dt[hcc == TRUE]
hcc_all[, entry_year := pmin(entry_year, 2019L)]          # stay in spline domain
g_t <- predict(fit_drift, hcc_all, type = "response")
g_p <- predict(fit_drift, copy(hcc_all)[, entry_year := 2019L], type = "response")
hcc_all[, missed_cases := pmax(0, g_p - g_t)]

lower_drift_overall <- sum(hcc_all$missed_cases, na.rm = TRUE) / nrow(hcc_all[aud == FALSE])
cat(sprintf("\nDrift-based LOWER bound on hidden fraction (overall) = %.3f\n", lower_drift_overall))

drift_by_sex <- hcc_all[, .(
  hidden_lower = round(sum(missed_cases, na.rm = TRUE) / sum(!aud), 3)
), by = sex]

band <- pu[, .(
  sex,
  hidden_pi_C = round(pi_C, 3),
  c_sex       = round(c_sex, 3)
)]
band <- merge(drift_by_sex, band, by = "sex")
band <- merge(band, sep, by = "sex")

cat("\n===== Hidden-alcohol fraction: partially-identified band =====\n")
print(band)
fwrite(band, file.path(OUTDIR, "stage_c_hidden_band.csv"))

## --- Accumulate key results into the single pipeline JSON -------------------
source("R/results_json.R")
save_results("stage_c", list(
  pu          = jdt(pu),
  hidden_band = jdt(band),
  drift_lower = round(lower_drift_overall, 3)
))