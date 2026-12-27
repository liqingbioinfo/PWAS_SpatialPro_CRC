library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(readxl)

inputfilename="F:/Dropbox/GuoLab/COREAD_ToDrGuo/CRC_protein_2025/Manuscript_figures_tables/CRC_protein_supplementary_tables.xlsx"

# lead novel variants
gwas.ss<- read_excel(
  inputfilename,
  sheet = "EUR180K.predictable",
  skip = 1
)
# drop gene which start, end is NA, make geneBP column as (start+end)/2
gwas.ss<- gwas.ss[!is.na(gwas.ss$start) & !is.na(gwas.ss$end), ]
gwas.ss$geneBP <- (gwas.ss$start + gwas.ss$end) / 2
gwas.ss <- gwas.ss %>%
  mutate(
    BP  = as.numeric(geneBP),
    P   = as.numeric(pvalue),
    CHR = as.numeric(gsub("^chr", "", chr)),
    is_highlight = ifelse(BF < 0.05, "yes", "no")
  ) %>%
  filter(!is.na(BP), !is.na(P), !is.na(CHR))

#Portein need add labels
genes <- c("PTGER4", "TXN", "ALDH2")
label_pos <- gwas.ss %>%
  filter(gene %in% genes) %>%
  group_by(gene) %>%
  slice_min(order_by = P, n = 1, with_ties = FALSE) %>%   # pick the most significant row per gene
  ungroup() %>%
  transmute(
    CHR   = CHR,
    BP    = geneBP,   # or BP (they’re the same after your mutate)
    label = gene
  )


mk.mhtplt <- function(trait, gwas.ss, label_pos = NULL) {
  
  chrom_colors <- c("#16423C", "#6A9C89")
  outfilename <- paste0(trait, "_TWAS_Manhattan.tiff")
  
  don <- gwas.ss %>%
    group_by(CHR) %>%
    summarise(chr_len = max(BP, na.rm = TRUE), .groups = "drop") %>%
    mutate(tot = cumsum(chr_len) - chr_len) %>%
    left_join(gwas.ss, by = "CHR") %>%
    arrange(CHR, BP) %>%
    mutate(BPcum = BP + tot)
  
  axisdf <- don %>%
    group_by(CHR) %>%
    summarise(center = mean(range(BPcum)), .groups = "drop")
  
  twas_thresh <- -log10(0.05 / 3800)
  ymax <- max(-log10(don$P), na.rm = TRUE)
  
  # ---- build label_df from chr+pos (closest match within each chr) ----
  label_df <- NULL
  if (!is.null(label_pos)) {
    label_df <- bind_rows(lapply(seq_len(nrow(label_pos)), function(i) {
      chr_i <- label_pos$CHR[i]
      bp_i  <- label_pos$BP[i]
      lab_i <- label_pos$label[i]
      
      don %>%
        filter(CHR == chr_i) %>%
        slice_min(order_by = abs(BP - bp_i), n = 1, with_ties = FALSE) %>%
        mutate(label = lab_i)
    }))
  }
  
  p <- ggplot(don, aes(BPcum, -log10(P))) +
    geom_point(aes(color = factor(CHR)), size = 1.5, alpha = 0.8) +
    geom_point(data = subset(don, is_highlight == "yes"), color = "orange", size = 2.5) +
    scale_color_manual(values = rep(chrom_colors, length.out = length(unique(don$CHR)))) +
    scale_x_continuous(breaks = axisdf$center, labels = axisdf$CHR) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, ymax * 1.05)) +
    geom_hline(yintercept = twas_thresh, linetype = "dashed", color = "red") +
    theme_bw() +
    theme(
      legend.position = "none",
      panel.border = element_blank(),
      panel.grid = element_blank(),
      text = element_text(family = "Arial")
    ) +
    labs(x = "Chromosome", y = expression(-log[10](P)))
  
  # add labels
  if (!is.null(label_df) && nrow(label_df) > 0) {
    p <- p + geom_text_repel(
      data = label_df,
      aes(BPcum, -log10(P), label = label),
      inherit.aes = FALSE,
      size = 4.5,
      box.padding = 0.4,
      point.padding = 0.2,
      min.segment.length = 0,
      max.overlaps = Inf
    )
  }
  
  ggsave(
    outfilename,
    plot = p,
    width = 12,
    height = 8,
    units = "in",
    dpi = 500,
    device = "tiff"
  )
}

mk.mhtplt("CRC_Protein_EUR180K", gwas.ss, label_pos = label_pos)