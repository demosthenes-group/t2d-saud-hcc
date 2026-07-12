## theme_lancet.R — publication-ready figure style for
## The Lancet Gastroenterology & Hepatology
##
## Usage in each stage script:
##   source("theme_lancet.R")
##   # build the plot WITHOUT ggtitle()/labs(title=, subtitle=)
##   # — titles and legends live in the manuscript caption, not in the artwork
##   save_fig(p, "Fig_A_burden_by_driver", width = 170, height = 120)
##
## Rationale (Lancet artwork guidelines):
##  - line art supplied as EDITABLE VECTOR (PDF/EPS/SVG), not lossy JPG
##  - raster, where unavoidable, >= 300 dpi at final print size
##  - column width ~80 mm; full width ~170 mm
##  - no baked-in title/subtitle; the in-house illustrators redraw to house style

suppressPackageStartupMessages(library(ggplot2))

## Colour-blind-safe palette (Okabe–Ito)
lancet_palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73",
                    "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

theme_lancet <- function(base_size = 8, base_family = "") {
  half <- base_size / 2
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title    = element_blank(),   # titles belong in the manuscript, not the figure
      plot.subtitle = element_blank(),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1, colour = "black"),
      axis.line     = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks    = element_line(linewidth = 0.3, colour = "black"),
      legend.title  = element_text(size = base_size),
      legend.text   = element_text(size = base_size - 1),
      legend.key.size = unit(0.8, "lines"),
      legend.position = "bottom",
      strip.background = element_blank(),
      strip.text    = element_text(size = base_size),
      panel.grid    = element_blank(),
      plot.margin   = margin(half, half, half, half)
    )
}

## Apply globally so every plot inherits the style
theme_set(theme_lancet())
options(ggplot2.discrete.colour = lancet_palette,
        ggplot2.discrete.fill   = lancet_palette)

## save_fig(): write an editable vector PDF + a 300-dpi PNG preview.
## width/height in MILLIMETRES.
save_fig <- function(plot, file, width = 170, height = 120, dir = "Figures") {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  stem <- file.path(dir, sub("\\.(jpe?g|png|pdf)$", "", file, ignore.case = TRUE))
  dev_pdf <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
  ggsave(paste0(stem, ".pdf"), plot, width = width, height = height,
         units = "mm", device = dev_pdf)          # editable vector — preferred for Lancet
  ggsave(paste0(stem, ".png"), plot, width = width, height = height,
         units = "mm", dpi = 300)                 # 300-dpi raster preview / fallback
  invisible(stem)
}

## For time-to-event panels (figures S2, S6), add a numbers-at-risk table.
## With survminer:  ggsurvplot(fit, risk.table = TRUE, risk.table.height = 0.25, ...)
## Lancet requires numbers at risk at each timepoint for Kaplan–Meier / CIF plots.
