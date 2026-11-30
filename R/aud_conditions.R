# Small helper shared by Stage 0 / Stage D-sens / Stage E: which AUD-associated
# conditions exist in the locked dictionary, by role. Only needs data.table.
suppressPackageStartupMessages(library(data.table))
DICT_PATH <- "dictionary/icd10_ccam_code_dictionary.csv"
aa_conds <- function(which_role = "signature") {
  d <- fread(DICT_PATH)
  unique(d[d$role == which_role & grepl("^aa_", d$variable_key), variable_key])
}
