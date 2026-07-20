# ===========================================================================
# Stage A — Descriptive burden of HCC by driver category (SLD framing) - final
# ---------------------------------------------------------------------------
# The descriptive foundation of the results, in nomenclature terms:
#   - incidence of HCC per 1000 py by driver (non-exclusive), overall + by sex
#   - cause-specific CIF of HCC, competing-risks correct (HCC / HCC-free
#     liver death / extrahepatic death / censor), by a mutually-exclusive
#     driver hierarchy
# metab comes from Stage 0's metabolic_syndrome column: (obesity + HTA +
# dyslipidaemia) >= 2 -- Rinella ME, et al. (2023). A multisociety Delphi
# consensus statement on new fatty liver disease nomenclature. J Hepatol.
# ===========================================================================

library(data.table); library(survival); library(ggplot2)
source("theme_lancet.R")  # pub-ready theme + save_fig()
set.seed(20260616); OUTDIR <- "Outputs"; FIGDIR <- "Figures"
PATH <- "Doc/t2d_regression.csv"

CC <- list(id="anonyme", sexe="sexe", age_entry="age.min", age_out="age_outcome",
           D_entry="D_entry", D_out="D_outcome",
           hcc="hepatocellular_carcinoma", aud="alcohol_use_disorders",
           cirr="cirrhosis_any", liver="liver_related_risk_factors",
           smoke="smoking", obes="obesity", htn="hypertension", lipid="hyperlipemia",
           metab="metabolic_syndrome", death="death",
           decomp="decompensated_cirrhosis_any")
# decomp is etiology-neutral here: it only classifies cause of death, and is
# not a classifier feature at this stage.
dt <- fread(PATH); setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
for (v in c("hcc","aud","cirr","liver","smoke","obes","htn","lipid","metab","death","decomp"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
dt[, sex := factor(sexe, c(1,2), c("Male","Female"))]
# metab now comes straight from Stage 0's metabolic_syndrome column (fixed
# there to the 2-of-3 criterion, Rinella et al. 2023) -- no longer
# re-derived here from obes/htn/lipid, to keep a single source of truth.
if (!"metab" %in% names(dt)) { dt[, metab := NA]; warning("metabolic_syndrome missing in file -- regenerate via Stage 0") }
dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out),
          ev_hcc = as.integer(hcc))]
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]
dt[, py := age_out - age_entry]                           # person-years (age scale)

## 1. Incidence of HCC per 1000 py by mutually-exclusive driver, exact Poisson CI
inc <- function(d) {
  e <- sum(d$ev_hcc); pt <- sum(d$py); r <- 1000*e/pt
  lo <- 1000*qchisq(.025, 2*e)/2/pt
  hi <- 1000*qchisq(.975, 2*(e+1))/2/pt
  sprintf("%.2f (%.2f-%.2f)", r, lo, hi)
}
# Mutually-exclusive driver hierarchy (matches Stage G and the case-mix):
# a patient with both coded alcohol and viral hepatitis counts as alcohol,
# not liver disease, so "Liver disease" here means viral/other WITHOUT alcohol.
dt[, driver_inc := factor(fcase(
  aud,                   "Coded AUD",
  !aud & liver,          "Liver disease",
  !aud & !liver & metab, "Metabolic syndrome",
  default =              "No identified driver"),
  levels = c("Coded AUD","Liver disease","Metabolic syndrome","No identified driver"))]

inc_tab <- rbindlist(lapply(c("Overall", levels(dt$driver_inc)), function(nm) {
  d <- if (nm == "Overall") dt else dt[driver_inc == nm]
  data.table(driver  = nm,
             Overall = inc(d),
             Male    = inc(d[sex == "Male"]),
             Female  = inc(d[sex == "Female"]))
}))
cat("\n--- HCC incidence / 1000 py (95% CI), by mutually-exclusive driver and sex ---\n")
print(inc_tab)
fwrite(inc_tab, file.path(OUTDIR, "stage_a_incidence.csv"))

## 2. Mutually-exclusive driver hierarchy -> cause-specific CIF ---------------
dt[, driver := factor(fcase(
  aud,                         "Alcohol (coded)",
  !aud & liver,                "Liver disease (viral/other)",
  !aud & !liver & metab,       "Metabolic only (MASLD)",
  default =                    "None identified"),
  levels = c("Alcohol (coded)","Liver disease (viral/other)",
             "Metabolic only (MASLD)","None identified"))]
cat("\n--- HCC case mix by mutually-exclusive driver ---\n")
print(dt[hcc==TRUE, .(n=.N, pct=round(100*.N/sum(dt$hcc),1)), by=driver][order(-n)])

# Competing-risks event status, matching Stage B's construction exactly:
# decomp/death distinguish liver-related death from extrahepatic death, so
# the CIF for HCC correctly accounts for competing mortality (a 2-level
# event factor -- HCC vs everything-else-as-"cens" -- reduces mathematically
# to plain Kaplan-Meier 1-S(t) and OVERESTIMATES cumulative incidence when a
# competing risk is present; this is why the previous version's CIF, despite
# its "competing-risks correct" subtitle, was not actually correct).
dt[, ev := factor(fcase(
  hcc,                          "HCC",
  !hcc & decomp & death,        "HCC-free liver death",
  !hcc & !decomp & death,       "Extrahepatic death",
  default =                     "censor"
), levels = c("censor", "HCC", "HCC-free liver death", "Extrahepatic death"))]

fit <- survfit(Surv(age_entry, age_out, ev) ~ driver + sex, data = dt, id = id)

idx <- match("HCC", fit$states)
str_lab <- rep(names(fit$strata), fit$strata)
cifd <- data.table(time = fit$time, cif = as.numeric(fit$pstate[, idx]),
                   stratum = str_lab)
cifd[, driver := sub(".*driver=([^,]+).*", "\\1", stratum)]
cifd[, sex    := sub(".*sex=([^,]+).*",     "\\1", stratum)]

p_a <- ggplot(cifd[time >= 40 &
                     time <= 90], aes(time, cif, colour = driver)) +
  geom_step(linewidth = .8) + facet_wrap( ~ sex) +
  scale_colour_viridis_d(end = .85, name = NULL) +
  labs(x = "Age", y = "Cumulative incidence of HCC") +
  theme_lancet() + theme(legend.position = "top")
save_fig(p_a, "Fig_A_burden_by_driver", width = 170, height = 85)

# ===========================================================================
# Stage A — Table 1: baseline characteristics by driver category (+ SMD)
# ---------------------------------------------------------------------------
# Self-contained. Overall + 4 mutually-exclusive driver groups.
# No p-values (uninformative at N ~ 2.8M); instead the maximum pairwise
# standardized mean difference (|SMD|) across the 4 driver groups, which is
# sample-size independent. Continuous |SMD| uses mean/SD (tableone convention)
# even though the cells display median [IQR]; binary uses proportions.
# A single `spec` drives both the displayed cell and the SMD so they cannot drift.
# ===========================================================================

library(data.table)
OUTDIR <- "Outputs"; PATH <- "Doc/t2d_regression.csv"

CC <- list(sexe="sexe", age_entry="age.min", age_out="age_outcome",
           hcc="hepatocellular_carcinoma", aud="alcohol_use_disorders",
           cirr="cirrhosis_any", liver="liver_related_risk_factors",
           smoke="smoking", obes="obesity", htn="hypertension", lipid="hyperlipemia",
           metab="metabolic_syndrome")
dt <- fread(PATH); setnames(dt, unlist(CC), names(CC), skip_absent = TRUE)
for (v in c("hcc","aud","cirr","liver","smoke","obes","htn","lipid","metab",
            "viral_hepatitis","other_liver","death","fdep15_Q5_cat"))
  if (v %in% names(dt)) dt[, (v) := as.logical(get(v))]
dt[, sex := factor(sexe, c(1,2), c("Male","Female"))]
# metab from Stage 0's metabolic_syndrome column (2-of-3, Rinella et al.
# 2023) -- single source of truth, not re-derived here.
if (!"metab" %in% names(dt)) { dt[, metab := NA]; warning("metabolic_syndrome missing in file -- regenerate via Stage 0") }
dt[, `:=`(age_entry = as.numeric(age_entry), age_out = as.numeric(age_out))]
n_before <- nrow(dt)
dt <- dt[is.finite(age_entry) & is.finite(age_out) & age_out > age_entry]
n_after <- nrow(dt); n_hcc_after <- sum(dt$hcc, na.rm = TRUE)
cat(sprintf("\nage_out > age_entry restriction: %s -> %s (-%s, -%.1f%%) | HCC retained: %s\n",
            format(n_before, big.mark=","), format(n_after, big.mark=","),
            format(n_before - n_after, big.mark=","), 100*(n_before-n_after)/n_before,
            format(n_hcc_after, big.mark=",")))
f0 <- "Outputs/stage_0_flow.csv"
flow_step <- data.table(step = "Analysis restriction: age_out > age_entry",
                        n = n_after, n_hcc = n_hcc_after)
if (file.exists(f0)) {
  prev <- fread(f0)[step != flow_step$step]   # replace, don't duplicate, if re-run
  fwrite(rbind(prev, flow_step), f0)
} else fwrite(flow_step, f0)

## --- STROBE cohort-flow diagram (needs the full 5-row cascade now on disk) -
flow_full <- tryCatch(
  fread(f0),
  error = function(e)
    NULL
)
if (!is.null(flow_full) && nrow(flow_full) == 5) {
  fl <- copy(flow_full)
  fl[, label := c(
    "T2D diagnosis codes (E1x)",
    "T2D only",
    "Adults, age >=18",
    "3-year diagnostic washout",
    "Positive follow-up only"
  )]
  fl[, step_type := c(rep("source", 4), "analysis")]
  fl[, y := 5:1]
  fl[, excl := c(NA, -diff(n))]
  fl[, txt := sprintf(
    "%s\nN = %s%s",
    label,
    format(n, big.mark = " ", trim = TRUE),
    fifelse(is.na(n_hcc), "", sprintf(
      "\nHCC = %s", format(n_hcc, big.mark = " ", trim = TRUE)
    ))
  )]
  fl[, excl_txt := fifelse(is.na(excl), "", paste0("-", format(
    excl, big.mark = " ", trim = TRUE
  )))]
  
  p_flow <- ggplot(fl, aes(x = 1, y = y)) +
    geom_tile(
      aes(fill = step_type),
      width = 3.2,
      height = 0.78,
      colour = "grey45",
      linewidth = .3
    ) +
    scale_fill_manual(values = c(source = "grey90", analysis = "#9FE1CB"),
                      guide = "none") +
    # 1. Ajout de family dans le geom_text principal
    geom_text(aes(label = txt), size = 3.1, lineheight = 1.15, family = "serif") +
    geom_segment(
      data = fl[-1],
      aes(
        x = 1,
        xend = 1,
        y = y + 1 - 0.39,
        yend = y + 0.39
      ),
      arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
      linewidth = .35,
      colour = "grey40"
    ) +
    # 2. Ajout de family dans le geom_text des exclusions
    geom_text(
      data = fl[-1],
      aes(x = 2.0, y = y + 0.5, label = excl_txt),
      hjust = 0,
      size = 2.9,
      colour = "grey35",
      family = "serif"
    ) +
    xlim(-0.7, 3.0) + ylim(0.3, 5.7) +
    theme_void() +
    # 3. Forcer la police globale dans le thème au cas où des éléments textuels y seraient rajoutés
    theme(text = element_text(family = "serif"))
  
  save_fig(p_flow,
           "Fig_S1_strobe_flow",
           width = 165,
           height = 178)
  cat("\nFig_S1_strobe_flow.jpg written.\n")
} else {
  cat(
    "\nSTROBE flow diagram skipped: need all 5 cascade rows in stage_0_flow.csv\n",
    "(run Stage 0 fresh, without clearing Outputs/, then Stage A).\n"
  )
}

dt[, py := age_out - age_entry]
dt[, driver := factor(fcase(
  aud,                   "Alcohol (coded)",
  !aud & liver,          "Liver disease (viral/other)",
  !aud & !liver & metab, "Metabolic only (MASLD)",
  default =              "None identified"),
  levels = c("Alcohol (coded)","Liver disease (viral/other)",
             "Metabolic only (MASLD)","None identified"))]
for (v in c("viral_hepatitis","other_liver","wcci","fdep15_Q5_cat","death"))
  if (!v %in% names(dt)) { dt[[v]] <- NA; warning(v, " missing in file") }

## --- single spec: label, type, accessor -------------------------------------
spec <- list(
  list("Age at inclusion, median [IQR]", "cont", function(d) d$age_entry),
  list("Female sex",                     "bin",  function(d) d$sex == "Female"),
  list("Smoking",                        "bin",  function(d) d$smoke),
  list("Obesity",                        "bin",  function(d) d$obes),
  list("Hypertension",                   "bin",  function(d) d$htn),
  list("Hyperlipaemia",                  "bin",  function(d) d$lipid),
  list("Metabolic syndrome",             "bin",  function(d) d$metab),
  list("Viral hepatitis (B/C/D)",        "bin",  function(d) d$viral_hepatitis),
  list("Other chronic liver disease",    "bin",  function(d) d$other_liver),
  list("Cirrhosis",                      "bin",  function(d) d$cirr),
  list("Charlson index, median [IQR]",   "cont", function(d) d$wcci),
  list("High deprivation (FDep Q4-Q5)",  "bin",  function(d) d$fdep15_Q5_cat),
  list("Follow-up, years, median [IQR]", "cont", function(d) d$py),
  list("HCC (outcome)",                  "bin",  function(d) d$hcc),
  list("Death",                          "bin",  function(d) d$death))

## --- formatters & SMD -------------------------------------------------------
fmt <- function(x, type) {
  if (type == "cont") { x <- x[is.finite(x)]; if (!length(x)) return("\u2014")
  sprintf("%.0f [%.0f-%.0f]", median(x), quantile(x,.25), quantile(x,.75)) }
  else { x <- as.logical(x); d <- sum(!is.na(x)); n <- sum(x, na.rm=TRUE)
  if (!d) return("\u2014"); sprintf("%s (%.1f%%)", format(n, big.mark=","), 100*n/d) }
}
stat <- function(x, type) if (type == "cont")
  list(m = mean(x, na.rm=TRUE), s = sd(x, na.rm=TRUE)) else
    list(p = mean(as.logical(x), na.rm=TRUE))
pair_smd <- function(a, b, type) {
  if (type == "bin") { den <- sqrt((a$p*(1-a$p) + b$p*(1-b$p))/2)
  if (is.na(den) || den == 0) return(if (isTRUE(a$p == b$p)) 0 else NA_real_); abs(a$p - b$p)/den }
  else { den <- sqrt((a$s^2 + b$s^2)/2)
  if (is.na(den) || den == 0) return(if (isTRUE(a$m == b$m)) 0 else NA_real_); abs(a$m - b$m)/den }
}
max_smd <- function(stats, type) {
  k <- length(stats); v <- c()
  for (i in 1:(k-1)) for (j in (i+1):k) v <- c(v, pair_smd(stats[[i]], stats[[j]], type))
  if (all(is.na(v))) return(NA_real_); max(v, na.rm = TRUE)
}

## --- assemble ---------------------------------------------------------------
glist <- split(dt, dt$driver)                       # 4 driver groups for SMD
cols  <- c(list(Overall = dt), glist)
rows  <- lapply(spec, function(s) {
  lab <- s[[1]]; type <- s[[2]]; f <- s[[3]]
  cells <- vapply(cols, function(d) fmt(f(d), type), character(1))
  smd   <- max_smd(lapply(glist, function(d) stat(f(d), type)), type)
  c(Variable = lab, cells, `max|SMD|` = sprintf("%.2f", smd))
})
t1 <- rbindlist(lapply(rows, as.list))
n_row <- as.list(c(Variable = "N",
                   vapply(cols, function(d) format(nrow(d), big.mark=","), character(1)),
                   `max|SMD|` = ""))
t1 <- rbind(as.data.table(n_row), t1)

cat("\n=== Table 1. Baseline characteristics by driver category ===\n")
print(t1, right = FALSE)
fwrite(t1, file.path(OUTDIR, "stage_a_table1.csv"))
## --- Accumulate key results into the single pipeline JSON -------------------
source("results_json.R")
save_results("stage_a", list(
  incidence   = jdt(inc_tab),
  case_mix    = jdt(dt[hcc == TRUE, .(n = .N, pct = round(100 * .N / sum(dt$hcc), 1)),
                       by = driver][order(-n)]),
  table1      = jdt(t1),
  n_analytic  = n_after,
  n_hcc       = n_hcc_after,
  restriction = list(n_before = n_before, n_after = n_after,
                     dropped = n_before - n_after,
                     pct_dropped = round(100 * (n_before - n_after) / n_before, 1))
))
