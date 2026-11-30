# Stage 0 — data preparation.
# In:  Doc/t2d_ready_age_date_full.csv, Doc/code_geo17_FDEP15.csv
# Out: Doc/t2d_regression.csv, Outputs/stage_0_flow.csv

library(data.table)
library(dplyr)
library(tidyr)
library(lubridate)
library(hablar)


rm(list = ls())
t2d <- fread("Doc/t2d_ready_age_date_full.csv")
# t2d <- rationalize(t2d) %>% as.data.table() inutile avec duckdb

## --- Liver risk factors -----------------------------------------------------
t2d[, chronic_hepatitis_C := !is.na(D_chronic_hepatitis_C_all)]
t2d[, chronic_hepatitis_B := !is.na(age_chronic_hepatitis_B_all)]
t2d[, chronic_hepatitis_D := !is.na(D_chronic_hepatitis_D_all)]
t2d[, other_cause_of_chronic_liver_disease := !is.na(D_other_cause_of_chronic_liver_disease_all)]
# disjoint decomposition (use EITHER the aggregate OR these two, never both + components)
t2d[, viral_hepatitis := chronic_hepatitis_B |
      chronic_hepatitis_C | chronic_hepatitis_D]
t2d[, other_liver     := other_cause_of_chronic_liver_disease]
t2d[, liver_related_risk_factors := viral_hepatitis | other_liver]


## --- Liver cancer subtypes --------------------------------------------------
t2d[, intrahepatic_bile_duct_carcinoma := is.na(age_hepatocellular_carcinoma_all) &
      !is.na(age_intrahepatic_bile_duct_carcinoma_dp_dr)]
t2d[, hepatocellular_carcinoma := (!intrahepatic_bile_duct_carcinoma &
                                     !is.na(age_hepatocellular_carcinoma_dp_dr)) |
      (!is.na(age_hepatocellular_carcinoma_all) &
         (!is.na(age_cirrhosis_all) | !is.na(age_alcoholic_cirrhosis_all)))]
# ^ HCC confirmation by cirrhosis: keep BOTH non-alcoholic (age_cirrhosis_all,
#   now K70.3-free upstream) AND alcoholic cirrhosis (age_alcoholic_cirrhosis_all).
#   HCC is an OUTCOME, not a model feature -> using the alcohol code here is NOT
#   leakage, and dropping it would lose alcohol-related HCC (N would fall < 14,591).
t2d[, other_primary_liver_cancer := !is.na(age_other_primary_liver_cancer_all)]


t2d[, `:=`(
  age_hepatocellular_carcinoma = fifelse(
    hepatocellular_carcinoma,
    age_hepatocellular_carcinoma_all,
    NA_real_
  ),
  D_hepatocellular_carcinoma   = fifelse(
    hepatocellular_carcinoma,
    D_hepatocellular_carcinoma_all,
    D_hepatocellular_carcinoma_all[NA_integer_]
  ),
  age_intrahepatic_bile_duct_carcinoma = fifelse(
    intrahepatic_bile_duct_carcinoma,
    age_intrahepatic_bile_duct_carcinoma_all,
    NA_real_
  ),
  D_intrahepatic_bile_duct_carcinoma   = fifelse(
    intrahepatic_bile_duct_carcinoma,
    D_intrahepatic_bile_duct_carcinoma_all,
    D_intrahepatic_bile_duct_carcinoma_all[NA_integer_]
  )
)]

## --- Cirrhosis stage --------------------------------------------------------
t2d[, compensated_cirrhosis := (!is.na(age_cirrhosis_all) &
                                  is.na(age_decompensated_cirrhosis_all)) |
      (age_cirrhosis_all < age_decompensated_cirrhosis_all)]
t2d[is.na(compensated_cirrhosis), compensated_cirrhosis := FALSE]
t2d[, decompensated_cirrhosis := (!is.na(age_cirrhosis_all) &
                                    !is.na(age_decompensated_cirrhosis_all)) &
      (
        is.na(age_hepatocellular_carcinoma) |
          age_decompensated_cirrhosis_all < age_hepatocellular_carcinoma
      )]
t2d[, age_decompensated_cirrhosis := fifelse(decompensated_cirrhosis,
                                             age_decompensated_cirrhosis_all,
                                             NA_real_)]
t2d[, D_decompensated_cirrhosis   := fifelse(
  decompensated_cirrhosis,
  D_decompensated_cirrhosis_all,
  D_decompensated_cirrhosis_all[NA_integer_]
)]

## --- Decompensation, ETIOLOGY-NEUTRAL ---------------------------------------
## Mirror of decompensated_cirrhosis but gated on ANY cirrhosis (structural OR
## alcoholic). Decompensation codes (R17/R18/K72/K767/I85/K65...) are NOT
## alcohol-attributed, so broadening the gate introduces NO leakage. Used for
## the 3-year washout, the competing endpoint (Stage E) and the severity
## adjuster `decomp_any` (Stage D/F). The structural version above stays the
## alcohol-free classifier FEATURE.
t2d[, decompensated_cirrhosis_any := (
  (!is.na(age_cirrhosis_all) | !is.na(age_alcoholic_cirrhosis_all)) &
    !is.na(age_decompensated_cirrhosis_all)) &
    (
      is.na(age_hepatocellular_carcinoma) |
        age_decompensated_cirrhosis_all < age_hepatocellular_carcinoma
    )]
t2d[, age_decompensated_cirrhosis_any := fifelse(decompensated_cirrhosis_any,
                                                 age_decompensated_cirrhosis_all,
                                                 NA_real_)]
t2d[, D_decompensated_cirrhosis_any   := fifelse(
  decompensated_cirrhosis_any,
  D_decompensated_cirrhosis_all,
  D_decompensated_cirrhosis_all[NA_integer_]
)]

t2d[, cirrhosis := compensated_cirrhosis | decompensated_cirrhosis]
# ^ Already alcohol-free: K70.3 was removed UPSTREAM from the cirrhosis code
#   vector, so age_cirrhosis_all no longer carries alcoholic cirrhosis. The old
#   "& is.na(age_alcoholic_cirrhosis_all)" clause is now redundant AND harmful --
#   it would re-drop patients coded K74 (non-alcoholic) who later also got K70.3.
#   Model FEATURE (Stage C/D) reads this alcohol-free `cirrhosis`.

t2d[, cirrhosis_any := cirrhosis | !is.na(age_alcoholic_cirrhosis_all)]
# ^ Etiology-neutral: re-adds alcoholic cirrhosis. Used for clinical description
#   (Table 1) and as the severity adjuster in the survival models (Stage A/D/F).

## --- Liver transplantation --------------------------------------------------
t2d[, liver_transplantation := !is.na(age_liver_transplantation_all) &
      (
        is.na(age_hepatocellular_carcinoma) |
          age_liver_transplantation_all < age_hepatocellular_carcinoma
      )]

## --- Composite progression endpoint -----------------------------------------
t2d[, liver_disease_progression := hepatocellular_carcinoma |
      intrahepatic_bile_duct_carcinoma |
      decompensated_cirrhosis_any | liver_transplantation]
# ^ uses decompensated_cirrhosis_any (etiology-neutral): the washout/endpoint
#   must exclude/count alcoholic decompensation too, not just structural.

## --- Alcohol ----------------------------------------------------------------
t2d[, alcohol_use_disorders := !is.na(D_alcohol_use_disorders_all)]  # K70 inclusive
t2d[, alcoholic_liver_disease := !is.na(age_alcoholic_liver_disease_all)]
t2d[, alcoholic_cirrhosis     := !is.na(age_alcoholic_cirrhosis_all)]
t2d[, alcohol_rehabilitation := fcase(
  D_alcohol_rehabilitation_all < D_hepatocellular_carcinoma_all |
    (
      !is.na(D_alcohol_rehabilitation_all) &
        is.na(D_hepatocellular_carcinoma_all)
    ),
  TRUE,
  default = FALSE
)]

## --- Diabetes ---------------------------------------------------------------
t2d[, type_1_diabetes_mellitus := !is.na(age_type_1_diabetes_mellitus_all)]
t2d[, type_2_diabetes_mellitus := !is.na(age_type_2_diabetes_mellitus_all)]
t2d[, other_diabetes_mellitus  := !is.na(age_other_diabetes_mellitus_all)]
t2d[, diabetes_mellitus_complicated := !is.na(age_diabetes_mellitus_complicated_all)]

## --- Metabolic / other risk factors -----------------------------------------
t2d[, obesity      := !is.na(age_obesity_all)]
t2d[, hyperlipemia := !is.na(age_hyperlipemia_all)]
t2d[, hypertension := !is.na(age_hypertension_all)]
t2d[, smoking      := !is.na(age_smoking_all)]


# 2-of-3 criterion (Rinella et al, J Hepatol 2023).

t2d[, metabolic_syndrome := (obesity + hypertension + hyperlipemia) >= 2] # Rinella ME, et al. (2023). 
# A multisociety Delphi consensus statement on new fatty liver disease nomenclature. 
# Journal of Hepatology.

t2d[, connective_tissue_disorder := !is.na(age_connective_tissue_disorder_all)]
t2d[, aids := !is.na(age_aids_all)]
t2d[, myocardial_infarction := !is.na(age_myocardial_infarction_all)]
t2d[, chronic_kidney_disease_advanced := !is.na(age_chronic_kidney_disease_advanced_all)]
t2d[, transplant_recipient_without_liver := !is.na(age_transplant_recipient_without_liver_all)]
t2d[, solid_tumor_localised_without_liver := fifelse(
  !is.na(age_solid_tumor_localised_without_liver_dp_dr) &
    is.na(age_solid_tumor_metastatic_all),
  TRUE,
  FALSE
)]
t2d[, solid_tumor_metastatic := !is.na(age_solid_tumor_metastatic_all)]
t2d[, hematological_cancer := !is.na(age_leukemia_dp_dr) |
      !is.na(age_lymphoma_dp_dr)]
t2d[, cancer := solid_tumor_localised_without_liver |
      solid_tumor_metastatic | hematological_cancer]

t2d[, chemotherapy_for_cancer := cancer &
      !is.na(age_chemotherapy_for_cancer_all)]

t2d[, non_liver_related_risk_factors := aids |
      chemotherapy_for_cancer | connective_tissue_disorder |
      myocardial_infarction | chronic_kidney_disease_advanced]

## --- Conditions associated with AUD (file_preparation_duckdb.R) ---------------
## Each aa_* condition arrives as age_aa_*_all / D_aa_*_all (first coded stay).
## Per condition we derive:  aa_x       onset on or before the HCC date (Charlson rule;
##                                      for patients without HCC: any time in follow-up)
##                           aa_x_base  onset within 365 d of cohort entry (baseline window,
##                                      independent of follow-up length -> no leakage)
##                           age_aa_x   age at onset
## role "signature" = candidate predictor of the detection model;
## role "direct"    = alcohol-specific code outside the AUD target (audit only).
aa_out <- character(0)
aa_dates <- grep("^D_aa_.*_all$", names(t2d), value = TRUE)
if (length(aa_dates)) {
  source("R/aud_conditions.R")                # roles come from the locked dictionary
  aa_all   <- sub("^D_(aa_.*)_all$", "\\1", aa_dates)
  Hd       <- as.IDate(t2d$D_hepatocellular_carcinoma_all)
  entry    <- as.IDate(t2d$D_entry)
  for (p in aa_all) {
    d <- as.IDate(t2d[[paste0("D_", p, "_all")]])
    set(t2d, j = p,                  value = !is.na(d) & (is.na(Hd) | d <= Hd))
    set(t2d, j = paste0(p, "_base"), value = !is.na(d) & d <= entry + 365L)
    set(t2d, j = paste0("age_", p),  value = t2d[[paste0("age_", p, "_all")]])
  }
  sig <- intersect(aa_conds("signature"), aa_all)
  aa_dir <- intersect(aa_conds("direct"),    aa_all)
  t2d[, aa_n      := rowSums(.SD), .SDcols = sig]
  t2d[, aa_n_base := rowSums(.SD), .SDcols = paste0(sig, "_base")]
  t2d[, aa_direct_any := FALSE]
  if (length(aa_dir)) t2d[, aa_direct_any := rowSums(.SD) > 0, .SDcols = aa_dir]
  t2d[, age_aa_first := NA_real_]
  if (length(sig)) t2d[, age_aa_first := do.call(pmin, c(lapply(paste0("age_", sig), function(z) as.numeric(.SD[[z]])), na.rm = TRUE)),
                       .SDcols = paste0("age_", sig)]
  aa_out <- c(aa_all, paste0(aa_all, "_base"), paste0("age_", aa_all),
              "aa_n", "aa_n_base", "aa_direct_any", "age_aa_first")
}

## --- Outcomes ---------------------------------------------------------------
t2d[, age_outcome := if_else(hepatocellular_carcinoma,
                             age_hepatocellular_carcinoma_all,
                             as.double(age.max))]
t2d[, palliative_care := !is.na(age_palliative_care_all)]
t2d[, death := death |
      palliative_care][, death := lapply(.SD, replace_na, FALSE), .SDcols = "death"]
t2d[, D_discharge := pmax(D_discharge, D_death, na.rm = TRUE)]
t2d[, D_outcome := if_else(hepatocellular_carcinoma,
                           D_hepatocellular_carcinoma_all,
                           D_discharge)]

## --- Charlson comorbidity index (Quan weights) — CORRECTED ------------------
# A comorbidity counts if its code occurs BEFORE the HCC date, OR if the
# patient never develops HCC (no-HCC clause was missing -> all zeros before).
bh <- function(dx, dh)
  as.integer(!is.na(dx) & (is.na(dh) | dx <= dh))
H <- t2d$D_hepatocellular_carcinoma_all
t2d[, `:=`(
  cci_mi      = bh(D_myocardial_infarction_all, H),
  cci_chf     = bh(D_congestive_heart_failure_all, H),
  cci_pvd     = bh(D_peripheral_vascular_disease_all, H),
  cci_cvd     = bh(D_cerebral_infarction_all, H),
  cci_dem     = bh(D_dementia_all, H),
  cci_copd    = bh(D_chronic_obstructive_pulmonary_disase_all, H),
  cci_ctd     = bh(D_connective_tissue_disorder_all, H),
  cci_pud     = bh(D_peptic_ulcer_disease_all, H),
  cci_hemi    = bh(D_paraplegia_hemiplegia_all, H),
  cci_renal   = bh(D_chronic_kidney_disease_all, H),
  cci_leuk    = bh(D_leukemia_all, H),
  cci_lymph   = bh(D_lymphoma_all, H),
  cci_aids    = bh(D_aids_all, H)
)]
# tiered weights
t2d[, cci_liver := fcase(
  bh(D_liver_disease_moderate_to_severe_all, H) == 1,
  3L,
  bh(D_liver_disease_mild_all, H) == 1,
  1L,
  default = 0L
)]
t2d[, cci_dm    := fcase(
  bh(D_diabetes_mellitus_complicated_all, H) == 1,
  2L,
  bh(D_diabetes_mellitus_uncomplicated_all, H) == 1,
  1L,
  default = 0L
)]
t2d[, cci_tumor := fcase(
  bh(D_solid_tumor_metastatic_all, H) == 1,
  6L,
  bh(D_solid_tumor_localised_without_liver_all, H) == 1,
  2L,
  default = 0L
)]
# Age component, on age at inception.
t2d[, age_cci := fcase(age.min < 50,
                       0L,
                       age.min < 60,
                       1L,
                       age.min < 70,
                       2L,
                       age.min < 80,
                       3L,
                       default = 4L)]
t2d[, wcci := cci_mi + cci_chf + cci_pvd + cci_cvd + cci_dem + cci_copd + cci_ctd +
      cci_pud + cci_hemi + 2L * cci_renal + cci_leuk * 2L + cci_lymph *
      2L + cci_aids * 6L +
      cci_liver + cci_dm + cci_tumor + age_cci]
t2d[is.na(wcci), wcci := 0L]
t2d[, cci_cat := cut(
  wcci,
  c(-Inf, 3, 5, Inf),
  labels = c("low", "intermediate", "high"),
  right = FALSE
)]

## --- Deprivation merge ------------------------------------------------------
fdep <- fread("Doc/code_geo17_FDEP15.csv")
t2d[, codeGeo := as.character(codeGeo)]
fdep[, code_geo17 := as.character(code_geo17)]

t2d <- merge.data.table(t2d,
                        fdep,
                        by.x = "codeGeo",
                        by.y = "code_geo17",
                        all.x = TRUE)
t2d[, fdep15_Q5_cat := fdep15_Q5 >= 4]

## --- Cohort restriction + 3-year washout ------------------------------------
## N tracked at each step for the STROBE flow diagram.
flow <- data.table(step = "Diabetes-code population (input file)", n = nrow(t2d))
t2d <- t2d[type_1_diabetes_mellitus == FALSE & other_diabetes_mellitus == FALSE]
flow <- rbind(flow, data.table(step = "T2D only (excl. type 1 / other diabetes)", n = nrow(t2d)))
t2d <- t2d[age.min >= 18]
flow <- rbind(flow, data.table(step = "Adults (age >= 18)", n = nrow(t2d)))
prog <- t2d[, pmin(
  ymd(D_hepatocellular_carcinoma),
  ymd(D_intrahepatic_bile_duct_carcinoma),
  ymd(D_decompensated_cirrhosis_any),
  ymd(D_liver_transplantation_all),
  na.rm = TRUE
)]
t2d <- t2d[is.na(prog) | year(prog) > 2013]
flow <- rbind(flow, data.table(step = "3-year washout (excl. progression <=2013)", n = nrow(t2d)))
flow[, n_hcc := NA_integer_]
flow[step == "3-year washout (excl. progression <=2013)", n_hcc := sum(t2d$hepatocellular_carcinoma)]
cat("\n--- Stage 0 cohort flow (source cohort for STROBE diagram) ---\n"); print(flow)
dir.create("Outputs", showWarnings = FALSE)
fwrite(flow, "Outputs/stage_0_flow.csv")

## --- Clean output select ----------------------------------------------------
keep <- c(
  "anonyme",
  "sexe",
  "age.min",
  "age.max",
  "age_outcome",
  "D_entry",
  "D_outcome",
  "D_discharge",
  "D_alcohol_use_disorders_all",
  "D_hepatocellular_carcinoma",
  "D_hepatocellular_carcinoma_all",
  "D_decompensated_cirrhosis",
  "D_decompensated_cirrhosis_any",
  "D_liver_transplantation_all",
  "age_hepatocellular_carcinoma",
  "age_decompensated_cirrhosis",
  "age_decompensated_cirrhosis_any",
  "alcohol_use_disorders",
  "alcoholic_liver_disease",
  "alcoholic_cirrhosis",
  "alcohol_rehabilitation",
  "smoking",
  "liver_related_risk_factors",
  "viral_hepatitis",
  "other_liver",
  "chronic_hepatitis_B",
  "chronic_hepatitis_C",
  "chronic_hepatitis_D",
  "other_cause_of_chronic_liver_disease",
  "cirrhosis",
  "cirrhosis_any",
  "compensated_cirrhosis",
  "decompensated_cirrhosis",
  "decompensated_cirrhosis_any",
  "obesity",
  "hyperlipemia",
  "hypertension",
  "metabolic_syndrome",
  "hepatocellular_carcinoma",
  "intrahepatic_bile_duct_carcinoma",
  "other_primary_liver_cancer",
  "liver_transplantation",
  "liver_disease_progression",
  "diabetes_mellitus_complicated",
#  "non_liver_related_risk_factors",
  "cancer",
  "myocardial_infarction",
  "chronic_kidney_disease_advanced",
  "aids",
  "connective_tissue_disorder",
  "transplant_recipient_without_liver",
  "wcci",
  "cci_cat",
  "fdep15_Q5",
  "fdep15_Q5_cat",
  "death"
)
keep <- c(intersect(keep, names(t2d)), aa_out)

fwrite(t2d[, ..keep], "Doc/t2d_regression.csv")

## --- Sanity checks ----------------------------------------------------------
cat(
  sprintf(
    "N = %s | HCC = %s (%.2f%%) | AUD = %.1f%% | metab(correct) = %.1f%% | median wcci = %g\n",
    format(nrow(t2d), big.mark = ","),
    format(sum(t2d$hepatocellular_carcinoma), big.mark = ","),
    100 * mean(t2d$hepatocellular_carcinoma),
    100 * mean(t2d$alcohol_use_disorders),
    100 * mean(t2d$metabolic_syndrome),
    median(t2d$wcci)
  )
)
cat(
  sprintf(
    "cirrhosis (alcohol-free, feature) = %.2f%% | cirrhosis_any (severity) = %.2f%% | gap (alcoholic) = %.2f%%\n",
    100 * mean(t2d$cirrhosis),
    100 * mean(t2d$cirrhosis_any),
    100 * mean(t2d$cirrhosis_any & !t2d$cirrhosis)
  )
)
# Guard: the canonical analysis cohort has ~14,591 incident HCC. If the HCC
# count drifts materially after the cirrhosis re-extraction, the HCC-confirmation
# clause above is the first place to check.
n_hcc <- sum(t2d$hepatocellular_carcinoma)
if (abs(n_hcc - 14591) > 500)
  warning(sprintf("HCC count = %s drifted from the canonical 14,591 -- inspect the HCC-by-cirrhosis confirmation clause.",
                  format(n_hcc, big.mark = ",")))
## --- Accumulate key results into the single pipeline JSON -------------------
source("R/results_json.R")
save_results("stage_0", list(
  flow              = jdt(flow),
  n_cohort          = nrow(t2d),
  n_hcc             = sum(t2d$hepatocellular_carcinoma),
  pct_hcc           = round(100 * mean(t2d$hepatocellular_carcinoma), 3),
  pct_aud           = round(100 * mean(t2d$alcohol_use_disorders), 2),
  pct_metab         = round(100 * mean(t2d$metabolic_syndrome), 2),
  pct_cirrhosis     = round(100 * mean(t2d$cirrhosis), 3),
  pct_cirrhosis_any = round(100 * mean(t2d$cirrhosis_any), 3),
  median_wcci       = as.numeric(median(t2d$wcci))
))
