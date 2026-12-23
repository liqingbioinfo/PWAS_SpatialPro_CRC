library(data.table)
library("readxl")
library(openxlsx)

library("enrichR")
listEnrichrSites()
setEnrichrSite("Enrichr")

#library("remotes")
#install.packages("openxlsx")
#remotes::install_github("wjawaid/enrichR")
#library(enrichR)
#listEnrichrSites()
#setEnrichrSite("Enrichr")
#head(dbs)


dbs <- listEnrichrDbs()

#374 genes
df <- read_excel("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/ms_tables_figures/CRC_protein_supplementary_tables.xlsx", sheet = "HighConfi_sTF_lmres", skip = 1)
df_nona = df[!is.na(df$Gene), ]
input <- unique(df_nona$Gene)
print(length(input))
enriched <- enrichr(input, dbs$libraryName)

header=c("Term", "Overlap", "P.value", "Adjusted.P.value", "Old.P.value", "Old.Adjusted.P.value", "Odds.Ratio", "Combined.Score", "Genes")
# Initialize empty list to collect filtered data frames
filtered_list <- list()
# Loop through each enrichment result
for (sheet_name in names(enriched)) {
  df <- enriched[[sheet_name]]
  
  # Check if required column exists
  if ("Adjusted.P.value" %in% colnames(df)) {
    df_sig <- df[df$Adjusted.P.value < 0.05, ]
    
    # Proceed only if non-empty
    if (nrow(df_sig) > 0) {
      df_sig$Source <- sheet_name
      filtered_list[[sheet_name]] <- df_sig
    }
  }
}

# Combine all filtered data frames into one
if (length(filtered_list) > 0) {
  combined_df <- do.call(rbind, filtered_list)
  # Reorder columns if needed
  combined_df <- combined_df[, c(header, "Source")]
  # Save to Excel
  write.xlsx(combined_df, 
             file = "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/ms_tables_figures/enriched_genes.xlsx", 
             rowNames = FALSE)
} else {
  message("No significant results (Adjusted.P.value < 0.05) found in any enrichment set.")
}



# # Load libraries
# library(ggplot2)
# library(dplyr)

# # Example: Combine enriched list (filtered for significance)
# enriched_combined <- do.call(rbind, lapply(names(enriched), function(name) {
  # df <- enriched[[name]]
  # df <- df[df$Adjusted.P.value < 0.05, ]
  # if (nrow(df) > 0) {
    # df$Source <- name
    # return(df)
  # }
  # return(NULL)
# }))

# # Optional: transform p-value and calculate gene count
# enriched_combined <- enriched_combined %>%
  # mutate(log10FDR = -log10(Adjusted.P.value),
         # GeneCount = as.numeric(gsub("/.*", "", Overlap)))  # extract numerator from Overlap like "6/120"
# # Keep top terms
# top_terms <- enriched_combined %>%
  # group_by(Source) %>%
  # top_n(10, wt = log10FDR) %>%
  # ungroup()

# # Plot
# p <- ggplot(top_terms, aes(x = Source, y = Term)) +
  # geom_point(aes(size = GeneCount, color = log10FDR)) +
  # scale_color_gradient(low = "blue", high = "red") +
  # scale_size(range = c(2, 8)) +
  # theme_bw(base_size = 12) +
  # theme(axis.text.y = element_text(size = 10),
        # axis.text.x = element_text(angle = 45, hjust = 1)) +
  # labs(title = "Enrichment Bubble Plot",
       # x = "Database",
       # y = "Enriched Term",
       # size = "Gene Count",
       # color = "-log10(FDR)")
	   
# ggsave("/data/sbcs/GuoLab/backup/liq17/MethExp/Manuscript_Tables_Figures/EnrichR/enriched_genes.pdf", p)