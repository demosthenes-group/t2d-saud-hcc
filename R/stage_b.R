# =============================================================================
# Stage B (consolidated) — descriptive age structure of HCC
# -----------------------------------------------------------------------------
# ONE self-contained file:
#   1. build `hcc` (age_hcc, aud, sex, viral_hepatitis) + full cohort `dt`
#   2. competing-risks CIF of HCC by AUD x sex   -> Fig_2_cif  (load-bearing)
#   3. anchored loose age-ceiling pi_upper (DESCRIPTIVE; not the operative prior)
#   4. viral sensitivity + 3-way age-density split
# Operative hidden-alcohol prior is Stage C's pi_C, NOT anything here.
# =============================================================================

library(data.table)
library(survival)
library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()

set.seed(20260616)
OUTDIR <- "Outputs"
FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

## --- 1. load only needed columns + build hcc (WITH viral_hepatitis) ---------
PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id        = "anonyme",
  is_hcc    = "hepatocellular_carcinoma",
  aud       = "alcohol_use_disorders",
  sexe      = "sexe",
  age_entry = "age.min",
  age_out   = "age_outcome",
  death     = "death",
  decomp    = "decompensated_cirrhosis_any",
  viral     = "viral_hepatitis"
)

hdr <- names(fread(PATH, nrows = 0))
if (!"viral_hepatitis" %in% hdr)
  stop("viral_hepatitis missing - regenerate t2d_regression.csv with Stage 0.")

dt <- fread(PATH, select = intersect(unlist(CC), hdr))
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)

for (v in c("is_hcc", "aud", "death", "decomp", "viral"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]

dt[, sex := factor(sexe, c(1, 2), c("Male", "Female"))]
dt[, `:=`(age_entry = as.numeric(age_entry),
          age_out   = as.numeric(age_out))]

# Canonical restriction (matches Stages A/E), applied before `hcc` is built.
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]

hcc <- dt[is_hcc == TRUE & is.finite(age_out) & !is.na(sex),
          .(age_hcc = as.numeric(age_out), aud, sex, viral_hepatitis = viral)]

message(
  sprintf(
    "HCC cases: %s | AUD-coded: %s (%.1f%%) | viral (all HCC): %.1f%% | viral (non-AUD HCC): %.1f%%",
    format(nrow(hcc), big.mark = ","),
    format(sum(hcc$aud, na.rm = TRUE), big.mark = ","),
    100 * mean(hcc$aud, na.rm = TRUE),
    100 * mean(hcc$viral_hepatitis, na.rm = TRUE),
    100 * mean(hcc$viral_hepatitis[!hcc$aud], na.rm = TRUE)
  )
)

## --- 2. competing-risks CIF of HCC by AUD x sex (Fig_2_cif) ------------------
dt[, ev := factor(
  fcase(
    is_hcc,                   "HCC",
    !is_hcc & decomp & death, "HCC-free liver death",
    !is_hcc & !decomp & death,"Extrahepatic death",
    default =                 "censor"
  ),
  levels = c("censor", "HCC", "HCC-free liver death", "Extrahepatic death")
)]
dt[, aud_lab := factor(aud, c(FALSE, TRUE), c("No AUD", "AUD"))]

fit_cif <- survfit(Surv(age_entry, age_out, ev) ~ aud_lab + sex,
                   data = dt,
                   id = id)
idx <- match("HCC", fit_cif$states)
cif_dt <- data.table(
  time    = fit_cif$time,
  cif     = as.numeric(fit_cif$pstate[, idx]),
  stratum = rep(names(fit_cif$strata), fit_cif$strata)
)
cif_dt[, aud := sub(".*aud_lab=([^,]+).*", "\\1", stratum)]
cif_dt[, sex := sub(".*sex=([^,]+).*", "\\1", stratum)]

p_cif <- ggplot(cif_dt[time >= 40 & time <= 90], aes(time, cif, colour = aud)) +
  geom_step(linewidth = .8) +
  facet_wrap(~ sex) +
  scale_colour_viridis_d(end = .7, name = NULL) +
  labs(x = "Age", y = "Cumulative incidence of HCC") +
  theme_lancet() +
  theme(legend.position = "top")
save_fig(p_cif, "Fig_2_cif", width = 170, height = 94)

rm(dt, fit_cif, cif_dt); gc(verbose = FALSE)

## --- 3. anchored loose age-ceiling (DESCRIPTIVE) ----------------------------
pi_upper <- function(a_no, a_yes, n = 1024, floor_frac = 0.05) {
  if (length(a_no) < 30 || length(a_yes) < 30) return(NA_real_)
  rng   <- range(c(a_no, a_yes))
  bw    <- stats::bw.nrd0(a_yes)
  d_no  <- density(a_no,  from = rng[1], to = rng[2], n = n, bw = bw)$y
  d_yes <- density(a_yes, from = rng[1], to = rng[2], n = n, bw = bw)$y
  keep  <- d_yes >= floor_frac * max(d_yes)
  min(d_no[keep] / d_yes[keep])
}

B_BOOT <- 500
boot_ci <- function(an, ay) {
  quantile(
    replicate(B_BOOT, tryCatch(
      pi_upper(sample(an, length(an), TRUE), sample(ay, length(ay), TRUE)),
      error = function(e) NA_real_
    )),
    c(.025, .975),
    na.rm = TRUE
  )
}

## --- 4. viral sensitivity + split (the addendum) ----------------------------
viral_sens <- rbindlist(lapply(c("Overall", "Male", "Female"), function(s) {
  d   <- if (s == "Overall") hcc else hcc[sex == s]
  ay  <- d[aud == TRUE, age_hcc]
  an  <- d[aud == FALSE, age_hcc]
  anv <- d[aud == FALSE & viral_hepatitis == FALSE, age_hcc]
  ua  <- pi_upper(an, ay)
  uv  <- pi_upper(anv, ay)
  ca  <- boot_ci(an, ay)
  cv  <- boot_ci(anv, ay)
  data.table(
    stratum             = s,
    n_nonAUD            = length(an),
    n_nonAUD_nonviral   = length(anv),
    pct_viral_in_nonAUD = round(100 * mean(d[aud == FALSE, viral_hepatitis], na.rm = TRUE), 1),
    pi_upper_all        = ua,
    all_lo              = ca[1],
    all_hi              = ca[2],
    pi_upper_nonviral   = uv,
    nv_lo               = cv[1],
    nv_hi               = cv[2],
    viral_gap           = ua - uv
  )
}))
print(viral_sens)
fwrite(viral_sens, file.path(OUTDIR, "stage_b_viral_sensitivity.csv"))

pd <- rbind(
  data.table(age = hcc[aud == TRUE, age_hcc], grp = "Coded AUD (anchor)"),
  data.table(age = hcc[aud == FALSE & viral_hepatitis == TRUE, age_hcc], grp = "Non-AUD, viral"),
  data.table(age = hcc[aud == FALSE & viral_hepatitis == FALSE, age_hcc], grp = "Non-AUD, non-viral")
)
p_split <- ggplot(pd[is.finite(age) & age >= 40 & age <= 95], aes(age, colour = grp, fill = grp)) +
  geom_density(linewidth = .8, alpha = .12) +
  scale_colour_manual(
    values = c("#1b6ca8", "#d1495b", "#3b7a57"),
    name = NULL,
    aesthetics = c("colour", "fill")
  ) +
  labs(x = "Age at HCC", y = "Density") +
  theme_lancet() +
  theme(legend.position = "top")

save_fig(p_split, "Fig_2_viral_split", width = 170, height = 96)

cat("\nStage B done: hcc built (with viral_hepatitis), CIF + viral split saved.\n")

## --- Accumulate key results into the single pipeline JSON -------------------
source("R/results_json.R")
save_results("stage_b", list(
  viral_sensitivity = jdt(viral_sens)
))