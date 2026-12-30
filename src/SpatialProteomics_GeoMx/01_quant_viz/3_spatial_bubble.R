#!/usr/bin/env Rscript
# Spatial bubble plots: nine custom targets around each ROI, PanCK+ and PanCK- side by side.
#   colour       = protein
#   size         = expression (same values as the boxplots; one scale for all figures)
#   hollow point = signal at or below the AOI's IgG background
#
# Run from the repo root, after 1_prepare_expression.py and 3a_crop_tissue_images.py:
#   Rscript src/SpatialProteomics_GeoMx/01_quant_viz/3_spatial_bubble.R
# A case without a tissue crop is drawn with ROI positions only.
suppressPackageStartupMessages(library(ggplot2))

targets <- c("eNOS3", "LAMC2", "SATB2", "rhophilin", "PGDH",
             "EPCR/CD201", "Thioredoxin 1", "PYGL", "V-ATPase G2")
cases <- c("TP8244", "TP1267", "18-04802", "TP9400", "NonTCPS1-S23-20429")

in_dir <- "outputs/SpatialProteomics/01_quant_viz"
crop_dir <- file.path(in_dir, "tissue_crops")
out_dir <- file.path(in_dir, "spatial_bubble")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_tsv <- function(file, ...) read.delim(file.path(in_dir, file), check.names = FALSE, ...)
expr  <- as.matrix(read_tsv("expression_BG_batchadj.tsv", row.names = 1))[targets, ]
ratio <- as.matrix(read_tsv("signal_over_igg.tsv", row.names = 1))[targets, ]
meta  <- read_tsv("aoi_metadata.tsv")
crops <- if (file.exists(file.path(crop_dir, "crops.tsv"))) read_tsv("tissue_crops/crops.tsv")
size_limits <- range(expr)   # all AOIs, so sizes are comparable between figures

plot_case <- function(case) {
  aoi <- meta[meta$patient_id == case, ]
  if (nrow(aoi) == 0) stop("No AOIs for case ", case)

  # Frame: the tissue crop if there is one, otherwise a margin around the ROIs
  crop <- crops[crops$case == case, ]
  has_image <- !is.null(crop) && nrow(crop) == 1
  if (has_image) {
    x0 <- crop$x0; y0 <- crop$y0; w <- crop$width; h <- crop$height
  } else {
    x0 <- min(aoi$x) - 1500
    y0 <- min(aoi$y) - 1500
    w  <- diff(range(aoi$x)) + 3000
    h  <- diff(range(aoi$y)) + 3000
    message("No tissue image for ", case, ", plotting ROI positions only")
  }

  d <- merge(expand.grid(AOI_label = aoi$AOI_label, protein = targets,
                         stringsAsFactors = FALSE), aoi)
  key <- cbind(d$protein, d$AOI_label)
  d$protein <- factor(d$protein, levels = targets)
  d$value  <- expr[key]
  d$signal <- ifelse(ratio[key] > 1, "above IgG", "at or below IgG")
  d$panel  <- factor(d$compartment, levels = c("Tumor", "Stroma"),
                     labels = c("PanCK+ (tumor)", "PanCK- (stroma)"))
  d$roi    <- as.integer(sapply(strsplit(d$AOI_label, "|", fixed = TRUE), `[`, 2))

  # ROI centre (image y runs downward), then one position per protein on a ring.
  # The ring is small enough that neighbouring ROIs' rings do not overlap.
  d$cx <- d$x - x0
  d$cy <- h - (d$y - y0)
  # the gap at 12 o'clock leaves room for the ROI number printed above each ROI
  angle <- 2 * pi / 3 + (as.integer(d$protein) - 1) * (5 * pi / 3) / (length(targets) - 1)
  ring <- min(1000, 0.43 * min(dist(unique(d[c("x", "y")]))))
  d$px <- d$cx + ring * cos(angle)
  d$py <- d$cy + ring * sin(angle)

  p <- ggplot(d, aes(px, py))
  if (has_image) {
    img <- png::readPNG(file.path(crop_dir, crop$image))
    p <- p + annotation_raster(img, 0, w, 0, h, interpolate = TRUE)
  }

  p <- p +
    # white backing keeps points readable on the tissue
    geom_point(aes(size = value), shape = 21, fill = "white", colour = "white", stroke = 1.8) +
    geom_point(aes(colour = protein, size = value, shape = signal), stroke = 1.3) +
    geom_text(aes(cx, cy, label = roi), data = unique(d[c("panel", "cx", "cy", "roi")]),
              colour = if (has_image) "white" else "black", size = 4.5, fontface = "bold") +
    facet_wrap(~panel) +
    coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE) +
    scale_size(range = c(1.5, 6), limits = size_limits) +
    scale_shape_manual(values = c("above IgG" = 16, "at or below IgG" = 1),
                       limits = c("above IgG", "at or below IgG")) +
    guides(colour = guide_legend(override.aes = list(size = 4))) +
    labs(title = paste0(case, " (", aoi$stage[1], ")"),
         colour = NULL, size = "log2 (adj)", shape = NULL) +
    theme_void(base_size = 13) +
    theme(panel.border = element_rect(fill = NA, colour = "grey60"),
          plot.margin = margin(8, 8, 8, 8), strip.text = element_text(margin = margin(b = 4)))

  file <- file.path(out_dir, paste0("bubble_", case, ".png"))
  ggsave(file, p, width = 13, height = max(6, min(10, 5.3 * h / w + 1)), dpi = 300, bg = "white")
  message("Saved ", file)
}

for (case in cases) plot_case(case)
