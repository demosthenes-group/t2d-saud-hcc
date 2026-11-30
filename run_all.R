# =============================================================================
# run_all.R — Orchestrateur complet du pipeline T2D-AUD -> HCC (TRIPOD-AI)
# -----------------------------------------------------------------------------
# Usage en terminal :
#   Rscript run_all.R                  # Pipeline complet + sensibilités clés
#   Rscript run_all.R --skip-stage0    # Si Doc/t2d_regression.csv est déjà prêt
#   Rscript run_all.R --main-only      # Uniquement V4b_early_all (sans variantes E/F)
# =============================================================================

args        <- commandArgs(trailingOnly = TRUE)
SKIP_STAGE0 <- "--skip-stage0" %in% args
MAIN_ONLY   <- "--main-only"   %in% args

LOGDIR <- file.path("Outputs", "logs")
dir.create("Outputs", showWarnings = FALSE, recursive = TRUE)
dir.create("Figures", showWarnings = FALSE, recursive = TRUE)
dir.create(LOGDIR,    showWarnings = FALSE, recursive = TRUE)

# Détection automatique du nom exact des fichiers de stages
resolve_script <- function(candidates) {
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) {
    stop("Aucun fichier trouvé parmi : ", paste(candidates, collapse = ", "))
  }
  hit[1]
}

run_step <- function(label, script_candidates, env_vars = character(0), optional = FALSE) {
  script <- tryCatch(resolve_script(script_candidates), error = function(e) {
    if (optional) {
      message(sprintf("[SKIP] %s (fichier absent)", label))
      return(NULL)
    }
    stop(e)
  })
  if (is.null(script)) return(invisible(NULL))
  
  log_file <- file.path(LOGDIR, sprintf("%s.log", gsub("[^A-Za-z0-9_-]", "_", label)))
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("[%s] DÉMARRAGE : %s (%s)\n", format(Sys.time(), "%H:%M:%S"), label, script))
  if (length(env_vars) > 0) cat(sprintf("           ENV : %s\n", paste(env_vars, collapse = " ")))
  cat(sprintf("           LOG : %s\n", log_file))
  cat(sprintf("====================================================================\n"))
  
  t0 <- proc.time()
  status <- system2(
    command = "Rscript",
    args    = c("--vanilla", script),
    env     = env_vars,
    stdout  = log_file,
    stderr  = log_file
  )
  elapsed <- (proc.time() - t0)["elapsed"]
  
  if (status != 0) {
    cat(sprintf("[ERREUR] %s a échoué (code %d) après %.1f s. Dernières lignes du log :\n",
                label, status, elapsed))
    tail_lines <- tail(readLines(log_file, warn = FALSE), 25)
    cat(paste(tail_lines, collapse = "\n"), "\n")
    stop(sprintf("Arrêt du pipeline à l'étape : %s", label))
  }
  
  cat(sprintf("[OK] %s terminé en %.1f s (%.1f min)\n", label, elapsed, elapsed / 60))
  invisible(elapsed)
}

t_start_all <- proc.time()
cat("Démarrage du pipeline complet :", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")

## 1. Préparation de la cohorte (Stage 0)
if (!SKIP_STAGE0) {
  run_step("00_stage_0_prep", c("stage_0.R", "R/stage_0.R"))
} else {
  cat("\n[INFO] --skip-stage0 activé : utilisation de Doc/t2d_regression.csv existant.\n")
}

## 2. Descriptif, risques compétitifs & dérive / PU (Stages A, B, C)
run_step("01_stage_a_baseline", c("stage_a_3.R", "stage_a.R"))
run_step("02_stage_b_cif_viral", c("stage_b.R"))
run_step("03_stage_c_drift_pu",  c("stage_c.R"))

## 3. Modèle principal V4b_early_all + suite de sensibilité D-sens (Stage D)
run_step("04_stage_d_xgb_sens",  c("stage_d.R"))

## 4. Attribution (AF) & aHR poolés par Rubin (Stage E — principal)
run_step(
  "05_stage_e_primary_V4b",
  c("stage_e.R"),
  env_vars = c("STAGE_VARIANT=V4b_early_all")
)

## 5. Validation longitudinale & Cox dépendant du temps (Stage F — principal)
run_step(
  "06_stage_f_primary_V4b",
  c("stage_f_3.R", "stage_f.R"),
  env_vars = c("STAGE_VARIANT=V4b_early_all")
)

## 6. Deux trajectoires (CHC vs Décompensation) & Chevauchement (Stages G, H)
run_step("07_stage_g_trajectories", c("stage_g_3.R", "stage_g.R"))
run_step("08_stage_h_overlap",      c("stage_h_overlap_3.R", "stage_h_overlap.R"))

## 7. Variantes de sensibilité supplémentaires sur Stages E & F
if (!MAIN_ONLY) {
  sens_variants <- c("V4e_pure_aa_no_smk", "V3_no_liver", "V0_baseline")
  for (v in sens_variants) {
    run_step(
      sprintf("09_stage_e_sens_%s", v),
      c("stage_e.R"),
      env_vars = c(sprintf("STAGE_VARIANT=%s", v))
    )
    run_step(
      sprintf("10_stage_f_sens_%s", v),
      c("stage_f_3.R", "stage_f.R"),
      env_vars = c(sprintf("STAGE_VARIANT=%s", v))
    )
  }
}

total_min <- (proc.time() - t_start_all)["elapsed"] / 60
cat("\n====================================================================\n")
cat(sprintf("PIPELINE TERMINÉ AVEC SUCCÈS en %.1f minutes !\n", total_min))
cat("Résultats consolidés dans : Outputs/results.json\n")
cat("Figures générées dans     : Figures/\n")
cat("Logs détaillés dans       : Outputs/logs/\n")
cat("====================================================================\n")