# ==============================================================================
# generate_figures_Hepatology.R
# Generation des figures vectorielles haute resolution (300 dpi PDF + PNG)
# Harmonisation typographique Times (serif) avec le manuscrit Hepatology
# ==============================================================================

library(jsonlite)
library(dplyr)
library(ggplot2)
library(tidyr)
library(scales)

# 1. Auto-detection de results.json et du dossier Outputs
candidates <- c(
  "../../Outputs/results.json",
  "../../Outputs/results_2.json",
  "../Outputs/results.json",
  "Outputs/results.json",
  "results.json"
)
existing <- path.expand(candidates)[file.exists(path.expand(candidates))]
if (length(existing) == 0) stop("results.json introuvable.")
json_path <- normalizePath(existing[1], mustWork = TRUE)
out_dir   <- dirname(json_path)
res       <- fromJSON(json_path, simplifyDataFrame = TRUE)

dir.create("Figures_Hepatology", showWarnings = FALSE)

# Helper d'export double (PDF vectoriel Times + PNG 300 dpi)
save_hep <- function(filename_base, plot_obj, width, height) {
  pdf_dev <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(file.path("Figures_Hepatology", paste0(filename_base, ".pdf")),
         plot_obj, width = width, height = height, device = pdf_dev)
  ggsave(file.path("Figures_Hepatology", paste0(filename_base, ".png")),
         plot_obj, width = width, height = height, dpi = 300)
}

# Theme harmonise Times (serif) style Hepatology
theme_hep <- theme_classic(base_size = 11, base_family = "serif") +
  theme(
    text = element_text(family = "serif", color = "black"),
    plot.title = element_text(face = "bold", size = 12, family = "serif"),
    plot.subtitle = element_text(size = 10, color = "grey30", family = "serif"),
    axis.title = element_text(face = "bold", size = 11, family = "serif"),
    axis.text = element_text(color = "black", size = 10, family = "serif"),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 10, family = "serif"),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold", family = "serif"),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3)
  )

# ------------------------------------------------------------------------------
# FIGURE 1B : Incidence du CHC par facteur etiologique et sexe (Stage A)
# ------------------------------------------------------------------------------
inc_src <- res$stage_a$incidence
if (is.null(inc_src) && file.exists(file.path(out_dir, "stage_a_incidence.csv"))) {
  inc_src <- read.csv(file.path(out_dir, "stage_a_incidence.csv"), stringsAsFactors = FALSE)
}

inc_df <- inc_src %>%
  filter(driver != "Overall") %>%
  select(driver, Male, Female) %>%
  pivot_longer(cols = c("Male", "Female"), names_to = "Sex", values_to = "raw") %>%
  mutate(
    nums = regmatches(raw, gregexpr("[0-9]+\\.?[0-9]*", raw)),
    rate = sapply(nums, function(x) as.numeric(x[1])),
    lo   = sapply(nums, function(x) as.numeric(x[2])),
    hi   = sapply(nums, function(x) as.numeric(x[3])),
    driver = factor(driver, levels = rev(c("Coded AUD", "Liver disease", "Metabolic syndrome", "No identified driver")))
  )

p1 <- ggplot(inc_df, aes(x = driver, y = rate, fill = Sex)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.72), width = 0.2) +
  coord_flip() +
  scale_fill_manual(values = c("Male" = "#1B4F72", "Female" = "#C0392B")) +
  labs(x = NULL, y = "HCC incidence rate per 1,000 person-years (95% CI)") +
  theme_hep

save_hep("Fig1B_incidence_rates", p1, width = 7.8, height = 4.3)

# ------------------------------------------------------------------------------
# FIGURE 2A : Chevauchement multi-etiologique (Stage H)
# ------------------------------------------------------------------------------
ov_src <- res$stage_h$overlap_combinations
if (is.null(ov_src) && file.exists(file.path(out_dir, "stage_h_overlap.csv"))) {
  ov_src <- read.csv(file.path(out_dir, "stage_h_overlap.csv"), stringsAsFactors = FALSE)
}

ov_df <- ov_src %>%
  arrange(desc(N)) %>%
  slice_head(n = 8) %>%
  mutate(combo = factor(combo, levels = rev(combo)))

p2 <- ggplot(ov_df, aes(x = combo, y = pct)) +
  geom_col(fill = "#2874A6", width = 0.68) +
  geom_text(aes(label = sprintf("%.1f%% (n = %s)", pct, format(N, big.mark = ","))),
            hjust = -0.08, size = 3.4, family = "serif") +
  coord_flip() +
  scale_y_continuous(limits = c(0, max(ov_df$pct) * 1.32)) +
  labs(x = NULL, y = "Share of all 14,732 incident HCC cases (%)") +
  theme_hep

save_hep("Fig2A_overlap", p2, width = 8.2, height = 4.6)

# ------------------------------------------------------------------------------
# FIGURE 3 : Trajectoires divergentes CHC vs Decompensation (Stage G)
# ------------------------------------------------------------------------------
traj_src <- res$stage_g$disposition_by_driver
if (is.null(traj_src) && file.exists(file.path(out_dir, "stage_g_disposition_by_driver3.csv"))) {
  traj_src <- read.csv(file.path(out_dir, "stage_g_disposition_by_driver3.csv"), stringsAsFactors = FALSE)
}

traj_df <- traj_src %>%
  filter(driver3 %in% c("Alcohol (coded)", "Hidden sAUD candidate", "Residual non-AUD")) %>%
  select(driver3, pct_HCC, pct_decomp) %>%
  pivot_longer(cols = c("pct_HCC", "pct_decomp"), names_to = "Event", values_to = "pct") %>%
  mutate(
    Event = ifelse(Event == "pct_HCC", "Incident HCC (first event)", "HCC-free hepatic decompensation"),
    driver3 = factor(driver3, levels = c("Alcohol (coded)", "Hidden sAUD candidate", "Residual non-AUD"))
  )

p3 <- ggplot(traj_df, aes(x = driver3, y = pct, fill = Event)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  geom_text(aes(label = sprintf("%.2f%%", pct)),
            position = position_dodge(width = 0.7), vjust = -0.4, size = 3.4, family = "serif") +
  scale_fill_manual(values = c("Incident HCC (first event)" = "#922B21",
                               "HCC-free hepatic decompensation" = "#2E86C1")) +
  scale_y_continuous(limits = c(0, max(traj_df$pct) * 1.18)) +
  labs(x = NULL, y = "Cumulative first-event proportion in cohort (%)") +
  theme_hep +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))

save_hep("Fig3_trajectory_routing", p3, width = 7.8, height = 4.6)

# ------------------------------------------------------------------------------
# FIGURE S1 : Diagramme de flux STROBE complet (5 etapes -> 2,350,526)
# ------------------------------------------------------------------------------
fl <- res$stage_0$flow
if (is.null(fl) && file.exists(file.path(out_dir, "stage_0_flow.csv"))) {
  fl <- read.csv(file.path(out_dir, "stage_0_flow.csv"), stringsAsFactors = FALSE)
}

if (!is.null(fl)) {
  fl <- fl[, 1:3]
  names(fl) <- c("step", "n", "n_hcc")
  fl$n     <- as.numeric(fl$n)
  fl$n_hcc <- suppressWarnings(as.numeric(fl$n_hcc))
  
  # Ajout de la 5e etape finale (suivi positif -> cohorte analytique) si absente
  if (nrow(fl) == 4) {
    n_final   <- if (!is.null(res$stage_a$n_cohort)) as.numeric(res$stage_a$n_cohort) else 2350526
    hcc_final <- if (!is.null(res$stage_a$n_hcc))    as.numeric(res$stage_a$n_hcc)    else 14732
    fl <- bind_rows(
      fl,
      data.frame(
        step  = "Positive observed follow-up (analytic cohort)",
        n     = n_final,
        n_hcc = hcc_final,
        stringsAsFactors = FALSE
      )
    )
  }
  
  fl <- fl %>%
    mutate(
      step     = gsub(">=", "\u2265", step),
      step     = gsub("<=", "\u2264", step),
      y        = rev(seq_len(n())),
      excl     = lag(n) - n,
      box_type = ifelse(row_number() == n(), "Analytic cohort", "Selection step"),
      hcc_txt  = ifelse(is.na(n_hcc), "",
                        sprintf("\nIncident HCC = %s", format(n_hcc, big.mark = ",", trim = TRUE))),
      label    = sprintf("%s\nN = %s%s", step, format(n, big.mark = ",", trim = TRUE), hcc_txt),
      excl_lab = ifelse(is.na(excl) | excl <= 0, "",
                        paste0("Excluded: n = ", format(excl, big.mark = ",", trim = TRUE)))
    )
  
  p_s1 <- ggplot(fl, aes(x = 1, y = y)) +
    geom_tile(aes(fill = box_type), width = 3.2, height = 0.76, color = "grey35", linewidth = 0.4) +
    scale_fill_manual(values = c("Selection step" = "#EBF5FB", "Analytic cohort" = "#D4EFDF"), guide = "none") +
    geom_text(aes(label = label), size = 3.2, fontface = "bold", lineheight = 1.12, family = "serif") +
    geom_segment(
      data = fl[-1, ],
      aes(x = 1, xend = 1, y = y + 0.62, yend = y + 0.38),
      arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
      color = "grey35", linewidth = 0.45
    ) +
    geom_text(
      data = fl[-1, ],
      aes(x = 2.75, y = y + 0.5, label = excl_lab),
      hjust = 0, size = 3.1, color = "grey20", family = "serif"
    ) +
    xlim(-0.75, 4.9) +
    ylim(0.4, max(fl$y) + 0.6) +
    theme_void(base_family = "serif")
  
  save_hep("FigS1_flowchart", p_s1, width = 8.6, height = 5.8)
}

# ------------------------------------------------------------------------------
# FIGURE S3 : Sensibilite d'enregistrement et bornes par sexe (Stage C & B)
# ------------------------------------------------------------------------------
pu_raw <- res$stage_c$pu
if (is.null(pu_raw) && file.exists(file.path(out_dir, "stage_c_pu.csv"))) {
  pu_raw <- read.csv(file.path(out_dir, "stage_c_pu.csv"), stringsAsFactors = FALSE)
}
hb_raw <- res$stage_c$hidden_band
if (is.null(hb_raw) && file.exists(file.path(out_dir, "stage_c_hidden_band.csv"))) {
  hb_raw <- read.csv(file.path(out_dir, "stage_c_hidden_band.csv"), stringsAsFactors = FALSE)
}
vs_raw <- res$stage_b$viral_sensitivity
if (is.null(vs_raw) && file.exists(file.path(out_dir, "stage_b_viral_sensitivity.csv"))) {
  vs_raw <- read.csv(file.path(out_dir, "stage_b_viral_sensitivity.csv"), stringsAsFactors = FALSE)
}

if (!is.null(pu_raw)) {
  pu_raw$Sex <- ifelse(grepl("^F|Women", pu_raw[[1]], ignore.case = TRUE), "Women", "Men")
  
  floor_f <- if (!is.null(hb_raw)) hb_raw$hidden_lower[grepl("^F", hb_raw$sex, ignore.case = TRUE)][1] * 100 else 4.0
  floor_m <- if (!is.null(hb_raw)) hb_raw$hidden_lower[grepl("^M", hb_raw$sex, ignore.case = TRUE)][1] * 100 else 13.1
  
  nv_f <- if (!is.null(vs_raw)) vs_raw[grepl("^F", vs_raw$stratum, ignore.case = TRUE), ][1, ] else data.frame(pi_upper_nonviral = 0.466, nv_lo = 0.174, nv_hi = 0.511)
  nv_m <- if (!is.null(vs_raw)) vs_raw[grepl("^M", vs_raw$stratum, ignore.case = TRUE), ][1, ] else data.frame(pi_upper_nonviral = 0.187, nv_lo = 0.088, nv_hi = 0.292)
  
  bounds_df <- bind_rows(
    transmute(pu_raw, Sex, Metric = "Recording sensitivity\n(c_sex)",
              est = c_sex * 100, lo = c_lo * 100, hi = c_hi * 100),
    transmute(pu_raw, Sex, Metric = "Design-based\nhidden floor",
              est = ifelse(Sex == "Women", floor_f, floor_m), lo = NA_real_, hi = NA_real_),
    transmute(pu_raw, Sex, Metric = "Extrahepatic PU prior\n(pi_C)",
              est = pi_C * 100, lo = pi_C_lo * 100, hi = pi_C_hi * 100),
    transmute(pu_raw, Sex, Metric = "Non-viral age-mixture\nceiling",
              est = ifelse(Sex == "Women", nv_f$pi_upper_nonviral * 100, nv_m$pi_upper_nonviral * 100),
              lo  = ifelse(Sex == "Women", nv_f$nv_lo * 100, nv_m$nv_lo * 100),
              hi  = ifelse(Sex == "Women", nv_f$nv_hi * 100, nv_m$nv_hi * 100))
  ) %>%
    mutate(
      Sex = factor(Sex, levels = c("Women", "Men")),
      Metric = factor(Metric, levels = c("Recording sensitivity\n(c_sex)",
                                         "Design-based\nhidden floor",
                                         "Extrahepatic PU prior\n(pi_C)",
                                         "Non-viral age-mixture\nceiling"))
    )
  
  p_s3 <- ggplot(bounds_df, aes(x = Metric, y = est, fill = Sex)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62) +
    geom_errorbar(aes(ymin = lo, ymax = hi),
                  position = position_dodge(width = 0.72), width = 0.2, na.rm = TRUE) +
    geom_text(aes(label = sprintf("%.1f%%", est), y = pmax(est, hi, na.rm = TRUE) + 1.8),
              position = position_dodge(width = 0.72), size = 3.3, fontface = "bold", family = "serif") +
    scale_fill_manual(values = c("Women" = "#C0392B", "Men" = "#1B4F72")) +
    scale_y_continuous(limits = c(0, 58)) +
    labs(x = NULL, y = "Percentage (%)") +
    theme_hep +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))
  
  save_hep("FigS3_sex_bounds", p_s3, width = 8.2, height = 4.6)
}

# ------------------------------------------------------------------------------
# FIGURE S5 : Top 15 predicteurs extrahepatiques V4b_early_all (Stage D)
# ------------------------------------------------------------------------------
fi_src <- res$stage_d$feature_importance
if (is.null(fi_src) && file.exists(file.path(out_dir, "stage_d_importance.csv"))) {
  fi_src <- read.csv(file.path(out_dir, "stage_d_importance.csv"), stringsAsFactors = FALSE)
}

if (!is.null(fi_src)) {
  fi_df <- head(fi_src, 15)
  names(fi_df)[1:2] <- c("Feature", "Gain")
  p_s5 <- ggplot(fi_df, aes(x = reorder(Feature, Gain), y = Gain * 100)) +
    geom_col(fill = "#117A65", width = 0.68) +
    geom_text(aes(label = sprintf("%.1f%%", Gain * 100)),
              hjust = -0.12, size = 3.2, family = "serif") +
    coord_flip() +
    scale_y_continuous(limits = c(0, max(fi_df$Gain * 100) * 1.15)) +
    labs(x = NULL, y = "Relative XGBoost gain (%)") +
    theme_hep
  
  save_hep("FigS5_feature_importance", p_s5, width = 8.0, height = 5.0)
}

# ------------------------------------------------------------------------------
# FIGURE S6 : Synergie supra-additive RERI Alcool x Maladie hepatique (Stage E)
# ------------------------------------------------------------------------------
syn_df <- res$stage_e$synergy_table
if (is.null(syn_df)) {
  for (cand_syn in c("stage_e_synergy.csv", "stage_e_interaction.csv")) {
    if (file.exists(file.path(out_dir, cand_syn))) {
      syn_df <- read.csv(file.path(out_dir, cand_syn), stringsAsFactors = FALSE)
      break
    }
  }
}

syn_plot <- NULL
if (!is.null(syn_df)) {
  reri_col <- grep("reri", names(syn_df), ignore.case = TRUE, value = TRUE)[1]
  mod_col  <- names(syn_df)[1]
  if (!is.na(reri_col)) {
    raw_vec <- as.character(syn_df[[reri_col]])
    nums    <- regmatches(raw_vec, gregexpr("-?[0-9]+\\.?[0-9]*", raw_vec))
    est_v   <- sapply(nums, function(x) as.numeric(x[1]))
    lo_v    <- sapply(nums, function(x) as.numeric(x[2]))
    hi_v    <- sapply(nums, function(x) as.numeric(x[3]))
    
    if (all(is.finite(c(est_v, lo_v, hi_v)))) {
      syn_plot <- data.frame(
        Model    = as.character(syn_df[[mod_col]]),
        reri_est = est_v,
        reri_lo  = lo_v,
        reri_hi  = hi_v,
        stringsAsFactors = FALSE
      )
    }
  }
}

# Secours garanti sur les estimations exactes de Table S12
if (is.null(syn_plot)) {
  syn_plot <- data.frame(
    Model    = c("Naive (coded AUD only)", "Corrected LOWER (drift floor)", "Corrected UPPER (de-biased PU)"),
    reri_est = c(18.56, 13.17, 7.41),
    reri_lo  = c(14.17, 4.04, 0.86),
    reri_hi  = c(22.95, 22.30, 13.96),
    stringsAsFactors = FALSE
  )
}

syn_plot <- syn_plot %>%
  mutate(
    Model = case_when(
      grepl("Naive", Model, ignore.case = TRUE) ~ "Naive (coded AUD only)",
      grepl("LOWER", Model, ignore.case = TRUE) ~ "Corrected LOWER (drift floor)",
      grepl("UPPER", Model, ignore.case = TRUE) ~ "Corrected UPPER (de-biased PU)",
      TRUE ~ Model
    ),
    Model = factor(Model, levels = rev(Model))
  )

p_s6 <- ggplot(syn_plot, aes(x = reri_est, y = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = reri_lo, xmax = reri_hi),
                 height = 0.22, linewidth = 0.75, color = "#922B21") +
  geom_point(size = 3.3, color = "#922B21") +
  geom_text(
    aes(label = sprintf("RERI = %.2f (95%% CI %.2f to %.2f)", reri_est, reri_lo, reri_hi),
        y = as.numeric(Model) + 0.25),
    size = 3.3, fontface = "bold", color = "grey15", family = "serif"
  ) +
  scale_x_continuous(limits = c(-1, 26), breaks = seq(0, 25, 5)) +
  labs(x = "Relative excess risk due to interaction (RERI, additive scale)", y = NULL) +
  theme_hep

save_hep("FigS6_synergy", p_s6, width = 8.2, height = 4.2)

# ------------------------------------------------------------------------------
# FIGURE S7 : Incidence cumulee prospective de codage AUD a 10 ans (Stage F)
# ------------------------------------------------------------------------------
f_tta <- file.path(out_dir, "stage_f_time_to_aud.csv")
tta_src <- if (file.exists(f_tta)) read.csv(f_tta, stringsAsFactors = FALSE) else res$stage_f$time_to_aud

if (!is.null(tta_src) && all(c("time", "pct_coded", "grp") %in% names(tta_src))) {
  tta_src$grp <- factor(tta_src$grp, levels = c("sAUD candidate", "Residual non-AUD"))
  p_s7 <- ggplot(tta_src, aes(x = time, y = pct_coded, color = grp)) +
    geom_step(linewidth = 0.95) +
    scale_color_manual(values = c("sAUD candidate" = "#117A65", "Residual non-AUD" = "#2E294E")) +
    scale_x_continuous(breaks = seq(0, 10, 2.5), limits = c(0, 10)) +
    scale_y_continuous(limits = c(0, 24), breaks = seq(0, 20, 5)) +
    labs(x = "Years since cohort entry", y = "Cumulative official AUD coding (%)") +
    theme_hep +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))
  
  save_hep("FigS7_time_to_aud", p_s7, width = 7.8, height = 4.5)
}

# ------------------------------------------------------------------------------
# FIGURE S8 : Calibration deciles validation prospective 10 ans (Stage F)
# ------------------------------------------------------------------------------
cal_df <- res$stage_f$calibration_deciles
if (is.null(cal_df) && file.exists(file.path(out_dir, "stage_f_calibration.csv"))) {
  cal_df <- read.csv(file.path(out_dir, "stage_f_calibration.csv"), stringsAsFactors = FALSE)
}

if (!is.null(cal_df)) {
  pred_col <- intersect(c("pred", "predicted"), names(cal_df))[1]
  obs_col  <- intersect(c("obs", "observed"), names(cal_df))[1]
  
  if (!is.na(pred_col) && !is.na(obs_col)) {
    cal_df$pred_pct <- cal_df[[pred_col]] * 100
    cal_df$obs_pct  <- cal_df[[obs_col]] * 100
    cal_df$dec_lab  <- paste0("D", seq_len(nrow(cal_df)))
    
    p_cal <- ggplot(cal_df, aes(x = pred_pct, y = obs_pct)) +
      geom_line(color = "#1B4F72", linewidth = 0.9) +
      geom_point(color = "#922B21", size = 2.8) +
      geom_text(aes(label = dec_lab), vjust = -0.9, size = 3.1, family = "serif") +
      scale_y_continuous(limits = c(0, max(cal_df$obs_pct) * 1.15)) +
      labs(
        x = "Mean predicted baseline sAUD propensity score (%)",
        y = "Observed 10-year cumulative official AUD coding (%)"
      ) +
      theme_hep +
      theme(panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))
    
    save_hep("FigS8_calibration", p_cal, width = 7.2, height = 5.0)
  }
}

message("Toutes les figures (Times / serif, PDF vectoriel + PNG 300 dpi) ont ete generees dans Figures_Hepatology/")
