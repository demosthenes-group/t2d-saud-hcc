#!/usr/bin/env bash
# From the project root. 0) rebuild the extraction (once), then Stage 0.
#   Rscript R/file_preparation_duckdb.R && Rscript R/stage_0.R
# 1) detection-model variants (XGBoost) -> Outputs/stage_d_grp_<variant>.csv
Rscript R/stage_d_sens.R
# 2) attributable fractions + HR (Stage E) and time-to-AUD (Stage F) per variant
for V in V1_no_cirr V2_no_cirr_cci V3_no_liver V4_signature_base V5_signature_ever; do
  STAGE_VARIANT=$V Rscript R/stage_e.R
  STAGE_VARIANT=$V Rscript R/stage_f.R
done
# Baseline (V0) is the normal stage_e.R / stage_f.R run (original file names).
