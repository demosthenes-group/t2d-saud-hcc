# Extraction from the raw PMSI files. Tags each stay against the code
# dictionary below (ICD-10 diagnoses and CCAM procedures), aggregates to the
# patient level, and merges the death registry.
# In:  Sources/*.csv (RUM, DIAG, ACTE, DC)
# Out: Doc/t2d_ready_age_date_full.csv, consumed by Stage 0.
# Run from the project root; the .Rproj sets the working directory.

library(data.table)
library(stringi)

setDTthreads(0)
rm(list = ls())

## --- 1. Code dictionary and regex pre-compilation ---------------------------
liste_diag <- list(
  "aids" = c("B20", "B21", "B22", "B24"),
  "alcoholic_cirrhosis" = "K703",
  "alcoholic_liver_disease" = "K70",
  "alcohol_rehabilitation" = c("Z502","Z514"),
  "ascitis" = c("R18", "HPHB003", "HPJB001"),
  "alcohol_use_disorders" = c("E244", "E511", "F101", "F102", "F103", "F104", "F105", "F106", "F107", "F108", "F109", "F1020", "F1021", "F1022", "F1023", "G312", "G621", "G721", "I426", "K292", "K70", "K852", "K860", "O354", "Z502", "Z714", "Z721"),
  "alcohol_use_disorders_without_K70" = c("E244", "E511", "F101", "F102", "F103", "F104", "F105", "F106", "F107", "F108", "F109", "F1020", "F1021", "F1022", "F1023", "G312", "G621", "G721", "I426", "K292", "K852", "K860", "O354", "Z502", "Z714", "Z721"),
  "autoimmune_hepatitis" = "K754",
  "budd_chiari_syndrome" = "I820",
  "cerebral_infarction" = "I63",
  "cerebrovascular_disease" = c("G45", "G46", "H340", "I6"),
  "cholangitis" = c("K830", "K831", "K835", "K8705", "R17"),
  "chronic_kidney_disease_advanced" = c("I120", "I131", "N00", "N01", "N03", "N05", "N183","N184", "N185", "N19", "N250", "Z490", "Z491", "Z492", "Z940", "Z992", "HGPC005", "HPGA001", "HPJP001", "HPKA002", "HPKB001", "HPKC014", "HPLA005", "HPLB004", "HPLC035", "HPPA004", "HPPP002", "JVRP007", "JVRP008", "JAEA003", "JVJB001","JVRP004", "JVJF004", "JVJF008", "JVQF001", "JVQF007", "JVQP002", "JVQP009", "YYYY007"),
  "chronic_kidney_disease" = c("E102", "E112", "E122", "E132", "E142", "I151", "JAHB001", "JAHH002", "JAHC001", "JAHA001", "JAHJ006", "JAHJ007", "N02", "N04", "N06", "N07", "N08", "N181", "N182", "N19", "N25", "N083"), 
  "chronic_obstructive_pulmonary_disase" = c("I278", "I279", "J40", "J41", "J42", "J43", "J44",  "J45", "J46", "J47", "J60", "J61", "J62", "J63", "J64", "J65", "J66", "J67", "J684", "J701", "J703"),
  "cirrhosis" = c("I859", "I864", "I982", "I9829", "K717", "K743", "K744", "K745", "K746", "K766"),
  "congestive_heart_failure" = c("I099", "I110", "I130", "I132", "I255", "I420", "I425", "I426", "I427", "I428", "I429", "I43", "I50", "P290"),
  "connective_tissue_disorder" = c("M05", "M06", "M315", "M32", "M33", "M34", "M351", "M353", "M360"),
  "decompensated_cirrhosis" = c("R17", "K711", "K72", "K767", "I280", "I850", "I983", "I9820", "R18", "J948", "K65", "EHBD001", "EHNE002", "HESE001", "HESE002", "HPHB003", "HPJB001", "EHCA003", "EHCA006", "EHCA009", "EHCA007", "EHCA004", "EHCA002", "EHCA005", "EHCA010", "EHCA001", "HEPA005", "HEPA004", "HEPA007"),
  "dementia" = c("F00", "F01", "F02", "F03", "F051", "G30", "G311"),
  "diabetes_mellitus_complicated" = c("E102", "E112", "E122", "E132", "E142", "E103", "E104", "E105", "E107", "E113", "E114", "E115", "E117", "E123", "E124", "E125", "E127", "E133", "E134", "E135", "E137", "E143", "E144", "E145", "E147", "H360", "N083", "H280", "G632" ),
  "diabetes_mellitus_uncomplicated" = c("E100", "E101", "E106", "E108", "E109", "E110", "E111", "E116", "E118", "E119", "E120", "E121", "E126", "E128", "E129", "E130", "E131", "E136", "E138", "E139", "E140", "E141", "E146", "E148", "E149"),
  "diabetes_mellitus" = "E1",
  "gastro_esophageal_varices_bleeding" = c("I850", "I983", "I9820", "EHBD001", "EHNE002", "HESE001", "HESE002"),
  "gastro_esophageal_varices_not_bleeding" = c("I859", "I864", "I982", "I9829"),
  "hemiplegia" = c("G041", "G114", "G801", "G802", "G81", "G82", "G830", "G831", "G832", "G833", "G834", "G839"),
  "chronic_hepatitis_B" = c("B181", "B162", "B169"),
  "chronic_hepatitis_C" = "B182",
  "chronic_hepatitis_D" = c("B160", "B161", "B180", "B170"),
  "hepatic_encephalopathy" = c("K704", "K711", "K74"),
  "hepatocellular_carcinoma" = "C220",
  "hepatocellular_carcinoma_treatment" = c("YYYY170", "EDLF017", "EDLF016", "HLNM001", "EDQH006", "EDLF014", "YYYY210", "HLHJ005","EDQH007", "HLHJ006", "EDLF015", "EDQH008", "HLNK001", "EDSF006", "EDLL001", "ZZQA002", "EHSF001", "HLQX004", "EDLL002", "HLFA020"),
  "hepatopulmonary_syndrome" = "I280",
  "hepatorenal_syndrome" = "K767",
  "hydrothorax" = "J948",
  "hypercholesterolemia_pure" = "E870",
  "hyperlipemia_mixed" = "E782",
  "hyperlipemia" = c("E780", "E781", "E782", "E784", "E785"),
  "hypertension" = c("I10", "I11", "I12", "I13", "R030"),
  "hypertensive_heart_failure_with_or_without_renal_failure" = c("I10", "I130", "I132"),
  "hypertriglyceridemia" = "E871",
  "intrahepatic_bile_duct_carcinoma" = "C221",
  "jaundice" = "R17",
  "leukemia" = c("C91", "C92", "C93", "C94", "C95", "C96"),
  "liver_biopsy" = c("HLHB001", "HLHJ003", "HLHJ006", "HLHH006", "HLHJ005", "HLHH007", "HLHH001", "HLHH005"),
  "liver_disease_mild" = c("K713", "K714", "K715", "K73",  "K740", "K741", "K742", "K743", "K760", "K764", "K765"),
  "liver_disease_moderate_to_severe" = c("K703", "I850", "I859", "I864", "I982", "J948", "K703", "K704", "K711", "K717", "K721", "K729", "K744", "K745", "K746", "K65", "K66", "K767", "R17", "R18", "EHBD001", "EHNE002", "HESE001", "HESE002", "HPHB003", "HPJB001", "EHCA003", "EHCA006", "EHCA009", "EHCA007", "EHCA004", "EHCA002", "EHCA005", "EHCA010", "EHCA001", "HEPA005", "HEPA004", "HEPA007"),
  "liver_transplantation" = c("Z944", "HLEA001", "HGEA002", "HLEA002", "HGEA004"),
  "lymphoma" = c("C81", "C82", "C83", "C84", "C85", "C86", "C87", "C89", "C90"),
  "myocardial_infarction" = c("I21", "I22", "I252"), 
  "obesity" = "E66", 
  "other_cause_of_chronic_liver_disease" = c("E830", "E831", "FEJF003", "E848", "I820", "K830","K743", "K754", "Q442", "Q443", "Q446"),
  "other_diabetes_mellitus" = c("E12", "E13", "E14"),
  "other_primary_liver_cancer" = c("C222", "C223", "C224", "C227", "C229"),
  "palliative_care" = "Z515",
  "paraplegia_hemiplegia" = c("G041", "G114", "G801", "G802", "G81", "G82", "G830", "G831", "G832", "G833", "G834", "G839"),
  "peptic_ulcer_disease" = c("K25", "K26", "K27", "K28"),
  "peripheral_vascular_disease" = c("I70", "I71", "I731", "I738", "I739", "I771", "I790", "I792", "K551", "K558", "K559", "R02", "Z958", "Z959"),
  "phlebitis_and_thrombophlebitis" = "I80",
  "portal_hypertension" = "K766",
  "portal_vein_thrombosis" = "I81",
  "renal_transplantation" = c("T861", "Z940", "JAEA003"),
  "smoking" = c("F17", "Z716", "Z720", "T652"),
  "solid_tumor_localised" = c("C0", "C1", "C20", "C21", "C22", "C23", "C24", "C25", "C26", "C3", "C40", "C41", "C43", "C45", "C46", "C47", "C48", "C49", "C5", "C6", "C70", "C71", "C72", "C73", "C74", "C75", "C76"),
  "solid_tumor_localised_without_liver" = c("C0", "C1", "C20", "C21", "C23", "C25", "C26", "C3", "C40", "C41", "C43", "C45", "C46", "C47", "C48", "C49", "C5", "C6", "C70", "C71", "C72", "C73", "C74", "C75", "C76"),
  "solid_tumor_metastatic" = c("C77", "C78", "C79", "C80"),
  "splanchnic_thrombophlebitis" = c("I81", "I82"),
  "surgical_shunt" = c("EHCA003", "EHCA006", "EHCA009", "EHCA007", "EHCA004", "EHCA002", "EHCA005", "EHCA010", "EHCA001", "HEPA005", "HEPA004", "HEPA007"),
  "thrombophlebitis_migrans" = "I821",
  "transjugular_intrahepatic_posto_systemic_shunt" = c("EHCF002", "EHAF004", "EHPF001", "EHNF001"),
  "transplant_recipient_without_liver" = c("Z940", "Z941", "Z942", "Z943", "Z9481", "Z9482", "T861", "T862", "T863", "T8680", "T8681", "T8682", "Z94801", "Z94802", "Z94803", "Z94804", "Z94809", "T860", "JAEA003"),
  "type_1_diabetes_mellitus" = "E10", 
  "type_2_diabetes_mellitus" = "E11"
)

# Anchored on both ends: the code must match exactly, not as a prefix.
regex_patterns <- sapply(liste_diag, function(codes) {
  paste0("^(", paste0(codes, collapse = "|"), ")$")
})

file_names <- list.files("Sources/", pattern = "\\.csv$", full.names = TRUE)

## --- 2. Tagging -------------------------------------------------------------
message("RUM...")
rum_files <- file_names[grepl("RUM", file_names)]
rum <- rbindlist(lapply(rum_files, fread, select = c("anonyme", "ident", "annee", "mois", "duree", "age", "dp", "dr")))
rum[, key := paste(anonyme, ident)]
rum[, D_discharge := as.IDate(paste0(annee, "-", mois, "-15"))]
rum[, D_entry := D_discharge - duree]

# Run the regex on the unique code values only, then match with %chin%: the
# code vocabulary is small relative to the number of rows.
unique_rum <- as.character(unique(c(rum$dp, rum$dr)))
dict_rum <- setNames(lapply(regex_patterns, function(pat) {
  unique_rum[fcoalesce(stri_detect_regex(unique_rum, pat), FALSE)]
}), names(liste_diag))

for (p in names(liste_diag)) {
  match_codes <- dict_rum[[p]]
  rum[, paste0(p, "_dp_dr") := (dp %chin% match_codes) | (dr %chin% match_codes)]
}

diag_cols <- paste0(names(liste_diag), "_dp_dr")
rum_agg <- rum[, c(
  .(age = max(age, na.rm = TRUE), D_discharge = max(D_discharge, na.rm = TRUE)),
  lapply(.SD, any, na.rm = TRUE)
), by = .(anonyme, key), .SDcols = diag_cols]

rm(rum, unique_rum, dict_rum); gc()


message("DAS...")
das_files <- file_names[grepl("DIAG", file_names)]
das <- rbindlist(lapply(das_files, fread, select = c("anonyme", "ident", "diag")))
das[, key := paste(anonyme, ident)]

unique_das <- as.character(unique(das$diag))
dict_das <- setNames(lapply(regex_patterns, function(pat) {
  unique_das[fcoalesce(stri_detect_regex(unique_das, pat), FALSE)]
}), names(liste_diag))

for (p in names(liste_diag)) {
  das[, (p) := diag %chin% dict_das[[p]]]
}

das_agg <- das[, lapply(.SD, any, na.rm = TRUE), by = key, .SDcols = names(liste_diag)]
setnames(das_agg, names(liste_diag), paste0(names(liste_diag), "_das"))
rm(das, unique_das, dict_das); gc()


message("CCAM procedures...")
ccam_files <- file_names[grepl("ACTE", file_names)]
ccam <- rbindlist(lapply(ccam_files, fread, select = c("anonyme", "ident", "acte")))
ccam[, key := paste(anonyme, ident)]

unique_ccam <- as.character(unique(ccam$acte))
dict_ccam <- setNames(lapply(regex_patterns, function(pat) {
  unique_ccam[fcoalesce(stri_detect_regex(unique_ccam, pat), FALSE)]
}), names(liste_diag))

for (p in names(liste_diag)) {
  ccam[, (p) := acte %chin% dict_ccam[[p]]]
}

ccam_agg <- ccam[, lapply(.SD, any, na.rm = TRUE), by = key, .SDcols = names(liste_diag)]
setnames(ccam_agg, names(liste_diag), paste0(names(liste_diag), "_ccam"))
rm(ccam, unique_ccam, dict_ccam); gc()


## --- 3. Merge flags, derive ages and dates ---------------------------------
# `_all` = coded in any position (DP/DR, DAS or CCAM); `_dp_dr` = principal or
# related diagnosis only.
message("Merging...")
ws <- merge(rum_agg, das_agg, by = "key", all.x = TRUE)
ws <- merge(ws, ccam_agg, by = "key", all.x = TRUE)

for (p in names(liste_diag)) {
  col_das  <- paste0(p, "_das")
  col_ccam <- paste0(p, "_ccam")
  col_dpdr <- paste0(p, "_dp_dr")
  col_all  <- paste0(p, "_all")
  
  ws[, (col_das)  := fcoalesce(get(col_das), FALSE)]
  ws[, (col_ccam) := fcoalesce(get(col_ccam), FALSE)]
  ws[, (col_all)  := get(col_dpdr) | get(col_das) | get(col_ccam)]
  
  ws[, paste0("age_", p, "_dp_dr") := fifelse(get(col_dpdr), age, NA_real_)]
  ws[, paste0("age_", p, "_all")   := fifelse(get(col_all), age, NA_real_)]
  ws[, paste0("D_", p, "_dp_dr")   := fifelse(get(col_dpdr), D_discharge, as.IDate(NA))]
  ws[, paste0("D_", p, "_all")     := fifelse(get(col_all), D_discharge, as.IDate(NA))]
  
  ws[, c(col_das, col_ccam) := NULL]
}


## --- 4. Patient-level aggregation ------------------------------------------
# Earliest age/date per condition; latest age overall.
message("Aggregating to patient level...")
options(warn = -1)

target_cols <- grep("^(age_|D_)", names(ws), value = TRUE)
min_dt <- ws[, lapply(.SD, min, na.rm = TRUE), by = anonyme, .SDcols = target_cols]
max_dt <- ws[, .(age.max = max(age, na.rm = TRUE)), by = anonyme]

# min() over all-NA groups returns Inf; reset those to NA.
for (j in seq_along(min_dt)) {
  is_inf <- is.infinite(min_dt[[j]])
  if (any(is_inf)) set(min_dt, i = which(is_inf), j = j, value = NA)
}

ws_patient <- merge(min_dt, max_dt, by = "anonyme", all = TRUE)
options(warn = 0) 


## --- 5. Death registry ------------------------------------------------------
message("Death registry...")
dcd_files <- file_names[grepl("DC", file_names)]
dcd <- rbindlist(lapply(dcd_files, fread, select = c("anonyme", "annee", "mois", "_TEMA002", "_TEMA004")))

dcd[, year_clean  := pmax(annee, `_TEMA002`, na.rm = TRUE)]
dcd[, month_clean := pmax(mois,  `_TEMA004`, na.rm = TRUE)]
dcd_clean <- dcd[, .(D_death = max(as.IDate(paste0(year_clean, "-", month_clean, "-15")), na.rm = TRUE)), by = anonyme]
dcd_clean[, death := TRUE]

final_output <- merge(ws_patient, dcd_clean, by = "anonyme", all.x = TRUE)
final_output[is.na(death), death := FALSE] 

fwrite(final_output, "Doc/t2d_ready_age_date_full.csv")
message("Done.")