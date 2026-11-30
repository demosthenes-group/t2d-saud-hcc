# ===========================================================================
# Stage H — Overlap of alcohol / metabolic dysfunction / viral / other liver
# among incident HCC (multi-label, no hierarchy).
# Outputs: Outputs/stage_h_overlap.csv, Figures/Fig_H_overlap.jpg
# ===========================================================================
library(data.table)
library(ggplot2)
source("theme_lancet.R")

OUTDIR <- "Outputs"
FIGDIR <- "Figures"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

PATH <- "Doc/t2d_regression.csv"
CC <- list(
  id        = "anonyme",
  hcc       = "hepatocellular_carcinoma",
  aud       = "alcohol_use_disorders",
  chB       = "chronic_hepatitis_B",
  chC       = "chronic_hepatitis_C",
  chD       = "chronic_hepatitis_D",
  metab     = "metabolic_syndrome",
  liver     = "liver_related_risk_factors",
  age_entry = "age.min",
  age_out   = "age_outcome"
)

hdr <- names(fread(PATH, nrows = 0))
dt  <- fread(PATH, select = intersect(unlist(CC), hdr))
setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)

for (v in c("hcc", "aud", "chB", "chC", "chD", "metab", "liver"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v)) %in% TRUE]

dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out))]
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]

dt[, viral       := (chB | chC | chD)]
dt[, other_liver := liver & !viral]

hc <- dt[hcc == TRUE]
hc[, combo := paste0(
  fifelse(aud, "Alcohol", ""),
  fifelse(aud & (metab | viral | other_liver), " + ", ""),
  fifelse(metab, "Metabolic", ""),
  fifelse(metab & (viral | other_liver), " + ", ""),
  fifelse(viral, "Viral", ""),
  fifelse(viral & other_liver, " + ", ""),
  fifelse(other_liver, "Other liver", "")
)]
hc[combo == "", combo := "None recorded"]

tab <- hc[, .N, by = combo][order(-N)][, pct := round(100 * N / sum(N), 1)]
print(tab)
fwrite(tab, file.path(OUTDIR, "stage_h_overlap.csv"))

marg <- hc[, .(
  alcohol     = round(100 * mean(aud), 1),
  metabolic   = round(100 * mean(metab), 1),
  viral       = round(100 * mean(viral), 1),
  other_liver = round(100 * mean(other_liver), 1)
)]
cat("\nMarginal prevalence among HCC (multi-label, %):\n"); print(marg)

hc[, k := aud + metab + viral + other_liver]
k_tab <- hc[, .(n = .N, pct = round(100 * .N / nrow(hc), 1)), by = k][order(k)]
cat("\nNumber of concurrent drivers:\n"); print(k_tab)

p <- ggplot(tab[1:min(.N, 12)], aes(reorder(combo, N), N)) +
  geom_col(fill = "#1b6ca8") +
  coord_flip() +
  labs(x = NULL, y = "Incident HCC cases") +
  theme_lancet()
save_fig(p, "Fig_H_overlap", width = 170, height = 105)

source("R/results_json.R")
save_results("stage_h", list(
  overlap_combinations = jdt(tab),
  marginal_prevalence  = jdt(marg),
  concurrent_drivers   = jdt(k_tab)
))