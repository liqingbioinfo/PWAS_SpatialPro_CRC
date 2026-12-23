# conda activate tftwas_coloc
library("methods")
library("glmnet")
library("stringr")
library("data.table")
library("dplyr")
library("readxl")
library("renv")
renv::restore()
source("/data/sbcs/GuoLab/backup/liq17/GenoPhenoBasic.R")

setwd("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/pqtl_coloc/")
###### I. paramter ###### 
args <- commandArgs(trailingOnly=T)
chrom <- as.numeric(args[1])
prefix <- "CRC_323_proteins"

###### II. set function  ######
get_gene_annotation_perchr <- function(gene_annot_file, chrom, bp, flank){
    gene_df <- read.table(gene_annot_file,header=F,stringsAsFactors =F,sep="\t",fill=T)
    gene_df1 <- filter(gene_df,V3 %in% "gene")
    geneid <- str_extract(gene_df1[,9], "ENSG\\d+.\\d+")
    genename <- gsub("gene_name (\\S+);","\\1",str_extract(gene_df1[,9], "gene_name (\\S+);"), perl=T)
    gene_used <- as.data.frame(cbind(geneid,genename,gene_df1[,c(1,4,5,3)]))
    colnames(gene_used) <- c("geneid","genename","chr","start","end","anno")
    gtf_used <- filter(gene_used, gene_used[,3] %in% (paste0('chr', chrom)))
	variant_flank_start=max(as.numeric(bp)-flank, 0 )
	variant_flank_end=as.numeric(bp)+flank
	gtf_used2 <- filter(gtf_used, 
					   ((gtf_used[,4] > variant_flank_start) & (gtf_used[,4] < variant_flank_end)) | 
					   ((gtf_used[,5] > variant_flank_start) & (gtf_used[,5] < variant_flank_end)))
    gtf_used2
}

get_gene_expression <- function(profile_filename, one_chrom_gene_annot) {
  # ---- 1. Read and transpose expression matrix ----
  expr_df <- as.data.frame(t(fread(profile_filename, stringsAsFactors = FALSE)))
  colnames(expr_df) <- as.character(unlist(expr_df[1,]))  # first row as gene IDs
  expr_df <- expr_df[-1, , drop = FALSE]                  # remove first row safely
  # ---- 2. Map protein names to Ensembl gene IDs ----
  proteinNames_Ensembl_map <- fread("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/ProteinName_MapToEnsembl_20250122.tsv")
  proteinNames_Ensembl_map$From <- gsub("_HUMAN", "", proteinNames_Ensembl_map$From)
  proteinNames_Ensembl_map$To   <- gsub("(ENSG[0-9]+)\\.\\d+", "\\1", proteinNames_Ensembl_map$To)
  message("Unique number of protein names in mapping: ", length(unique(proteinNames_Ensembl_map$From)))
  # ---- 3. Filter gene annotation to matching Ensembl IDs ----
  one_chrom_gene_annot$geneid <- gsub("(ENSG[0-9]+)\\.\\d+", "\\1", one_chrom_gene_annot$geneid)
  proteinNames_Ensembl_map_v26 <- proteinNames_Ensembl_map[proteinNames_Ensembl_map$To %in% one_chrom_gene_annot$geneid,]
  proteinNames_GeneSymbol_map_v26 <- merge(
    proteinNames_Ensembl_map_v26,
    one_chrom_gene_annot,
    by.x = "To", by.y = "geneid"
  )
  # ---- 4. Create mapping dictionary and relabel columns ----
  gene_id_dict <- setNames(proteinNames_GeneSymbol_map_v26$geneid, proteinNames_GeneSymbol_map_v26$From)
  newcolnames_expr_df <- gene_id_dict[colnames(expr_df)]
  matched_genes <- newcolnames_expr_df[!is.na(newcolnames_expr_df)]
  message("Matched genes found: ", length(matched_genes))
  colnames(expr_df) <- newcolnames_expr_df
  # ---- 5. Subset to valid columns (drop = FALSE to prevent vector simplification) ----
  expr_df_genes_from_gene_annot <- expr_df[, !is.na(colnames(expr_df)), drop = FALSE]
  # ---- 6. Ensure numeric conversion ----
  expr_df_genes_from_gene_annot[] <- lapply(expr_df_genes_from_gene_annot, function(x) as.numeric(as.character(x)))
  # ---- 7. Add sample names as rownames if available ----
  if (!is.null(rownames(expr_df))) {
    rownames(expr_df_genes_from_gene_annot) <- rownames(expr_df)
  } else {
    rownames(expr_df_genes_from_gene_annot) <- paste0("Sample_", seq_len(nrow(expr_df_genes_from_gene_annot)))
  }
  # ---- 8. Force return as data.frame even for one gene ----
  expr_df_genes_from_gene_annot <- as.data.frame(expr_df_genes_from_gene_annot)
  return(expr_df_genes_from_gene_annot)
}
get_maf_filtered_genotype <- function(genotype_df, geno_pheno_match_df, maf, exp_samples) {
  tmp_colnames = sub("^0_", "", colnames(genotype_df)) ##remove the 0_ in front of IDs
  named_list <- setNames(geno_pheno_match_df$ProteinSampleIDs, geno_pheno_match_df$GenotypeIDInVCF) 
  ##replace the genotype header by expression header
  new_sample_names<-named_list[tmp_colnames[7:length(tmp_colnames)]]
  new_colnames <- c(tmp_colnames[1:6], new_sample_names)
  colnames(genotype_df) = new_colnames
  ##Use the chr_bp_ref_alt to represent SNPs
  chr_bp_ref_alt=paste(genotype_df$CHR, genotype_df$POS, genotype_df$ALT, genotype_df$COUNTED, sep=":") # ALT in traw is the non-effect (reference allele); COUNTED is effect (alternaive allele)
  rownames(genotype_df) <- chr_bp_ref_alt
  ##Remove first 6 columns
  genotype_df <- genotype_df[,-c(1:6)]
  gt_df1 <- as.data.frame(t(genotype_df))  # convert M X N to N X M
  gt_df1 <- gt_df1[row.names(gt_df1) %in% exp_samples,] 
  effect_allele_freqs <- colMeans(gt_df1) / 2
  gt_df1 <- gt_df1[,which((effect_allele_freqs >= maf) & (effect_allele_freqs <= 1-maf))]
  gt_df1
}

format_output <- function(model_coefficients){
	# Extracting values for the Intercept
	int_beta <- model_coefficients["(Intercept)", "Estimate"]
	int_se <- model_coefficients["(Intercept)", "Std. Error"]
	int_t <- model_coefficients["(Intercept)", "t value"]
	int_p <- model_coefficients["(Intercept)", "Pr(>|t|)"]
	# Extracting values for the slope (x)
	slope_beta <- model_coefficients["geno_df$geno", "Estimate"]
	slope_se <- model_coefficients["geno_df$geno", "Std. Error"]
	slope_t <- model_coefficients["geno_df$geno", "t value"]
	slope_p <- model_coefficients["geno_df$geno", "Pr(>|t|)"]
	#return res
	return(c(slope_beta, slope_se, slope_t, slope_p, int_beta, int_se, int_t, int_p))
}

###### III. input files ######
# parameter for analysis 
maf=0.01
flank=1000000

#Lead variants
leadV_df <- as.data.frame(fread("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/pqtl_coloc/LeadVariants_710.csv"))
leadV_df <- leadV_df[leadV_df$Cancer=="Colorectal",]

# genotype file
genotype_df <- as.data.frame(fread(paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/CRC_Pro_v2_E323.chr",chrom,".GT.traw")))
geno_pheno_match_df <- as.data.frame(fread("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/ProIDs_MapTo_GenoIDs.csv"))

# expression
profile_filename <- paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_Log2_323.csv")

# gene annotation
gene_annot_file<-"/data/sbcs/GuoLab/backup/liq17/ref/gencode/gencode.v26.annotation.gtf"
gene_annot <- get_gene_annotation(gene_annot_file, chrom)

# covariate and peer
covariates_file <- "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/covariates323.csv"
peer_file <- "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_Log2_323.PEERFactors.csv"

###### IV. run analysis ######
##Read in for exp_samples
expr_df <-  as.data.frame(t(fread(profile_filename, stringsAsFactors = FALSE)))
colnames(expr_df) <- as.character(unlist(expr_df[1,])) #ENSG
expr_df <- expr_df[-1,] #remove first row
exp_samples <- as.character(unlist(rownames(expr_df))) #sampleID 

##Read in genotype for overlapped samples
one_chrom_gt_df <- get_maf_filtered_genotype(genotype_df, geno_pheno_match_df, maf, exp_samples) #necessary as the genoID matched to expression
gt_exp_samples <- intersect(exp_samples,row.names(one_chrom_gt_df))

covariates_df <- as.data.frame(read.csv(covariates_file, header=T,row.names=1)) #Samples as rows
peer_df <- as.data.frame(read.csv(peer_file, header=T,row.names=1)) #Samples as rows
indices2 <- match(row.names(one_chrom_gt_df), rownames(covariates_df))
covariates_df_match_gt <- covariates_df[indices2, ,drop = FALSE]
indices3 <- match(row.names(one_chrom_gt_df), rownames(peer_df))
peer_df_match_gt <- peer_df[indices3, ,drop = FALSE]

# output file
model_summary_file <- paste0('./lmres_res/', prefix, '_chr', chrom, '_model_summaries.txt')
model_summary_cols <- c('Trait', 'chr_bp_ref_alt(geno X)', 'rs', 'gene_id', 'gene_name', 'slope_beta', 'slope_se', 'slope_t', 'slope_p', 'int_beta', 'int_se', 'int_t', 'int_p')
write(model_summary_cols, file = model_summary_file, ncol = 13, sep = '\t')

# inite analysis
one_chrom_leadV_df=filter(leadV_df, leadV_df[,"CHR"]==chrom)
for(row_index in 1:nrow(one_chrom_leadV_df)){
	if(dim(one_chrom_leadV_df)[1]>0){
		bp=one_chrom_leadV_df[row_index, "BP_HG38"]
		alt=one_chrom_leadV_df[row_index, "A1"]
		ref=one_chrom_leadV_df[row_index, "A2"]
		SNP=one_chrom_leadV_df[row_index, "Lead variant"]
		Trait=one_chrom_leadV_df[row_index, "Cancer"]
		cat(chrom, " ", bp, " ", SNP)
		# Load annot file, chr, pos, ENGX, gene_name
		one_chrom_gene_annot <- get_gene_annotation_perchr(gene_annot_file, chrom, bp, flank) ## all possible genes in flank regions for the lead variants
		# Load profile values
		one_chrom_profile_df <- get_gene_expression(profile_filename, one_chrom_gene_annot) #gene expression order by sample names
		# Count n_tests as 
		tests <- colnames(one_chrom_profile_df)
		n_tests <- length(one_chrom_profile_df)
		cat("\nNumber of test is", n_tests,"\n")
		if(!is.null(one_chrom_profile_df)){
			if(dim(one_chrom_profile_df)[2]==1){
				one_chrom_profile_df <- one_chrom_profile_df[row.names(one_chrom_profile_df) %in% gt_exp_samples,colnames(one_chrom_profile_df), drop = FALSE]
				one_chrom_profile_df <- one_chrom_profile_df[match(gt_exp_samples, row.names(one_chrom_profile_df)), colnames(one_chrom_profile_df), drop = FALSE]
			}else{
				one_chrom_profile_df <- one_chrom_profile_df[row.names(one_chrom_profile_df) %in% gt_exp_samples,] #cause pb when only 1 col present
				one_chrom_profile_df <- one_chrom_profile_df[match(gt_exp_samples, row.names(one_chrom_profile_df)), ]
			}
		}
		# Find the index of the lead variant (either format is ok)
		variants_list=colnames(one_chrom_gt_df)
		index1 <- which(grepl(paste0(chrom,":",bp,":",ref,":",alt), variants_list))
		index2 <- which(grepl(paste0(chrom,":",bp,":",alt,":",ref), variants_list))
		if(length(index1)==1){
			index=index1
		}else if(length(index2)==1){
			index=index2
		}else{
			index=0
		}
		variant_from_geno <- variants_list[index]
		if(length(variant_from_geno)!=0){ #lead variants exists in gt
			for (gene_index in seq_along(tests)) {
			  cat(gene_index, "/", n_tests, "\n")
			  testID <- tests[gene_index]
			  # Extract Ensembl ID (ENSGxxxx.x) and gene name
			  ENSX <- gsub("(ENSG[0-9]+)\\.\\d+", "\\1", testID)
			  one_chrom_gene_annot$geneid <- gsub("(ENSG[0-9]+)\\.\\d+", "\\1", one_chrom_gene_annot$geneid)
			  gene_name <- as.character(one_chrom_gene_annot$genename[one_chrom_gene_annot$geneid == ENSX])
			  # Default summary in case model fails
			  model_summary <- c(Trait, variant_from_geno, SNP, testID, gene_name, rep(0, 8))
			  # --------------------------
			  # Extract gene expression
			  # --------------------------
			  expr_vec <- one_chrom_profile_df[, testID, drop = FALSE]
			  # Samples with non-missing expression
			  non_missing_idx <- which(!is.na(expr_vec))
			  # Subset all relevant matrices to non-missing samples
			  adj_expression_clean <- expr_vec[non_missing_idx, , drop = FALSE]
			  cis_gt_tmp <- one_chrom_gt_df[, variant_from_geno, drop = FALSE][non_missing_idx, , drop = FALSE]
			  cov_clean <- covariates_df_match_gt[non_missing_idx, , drop = FALSE]
			  peers_clean <- peer_df_match_gt[non_missing_idx, , drop = FALSE]
			  # --------------------------
			  # Clean genotype (remove variant columns with NA)
			  # --------------------------
			  cis_gt_clean <- cis_gt_tmp[, colSums(is.na(cis_gt_tmp)) == 0, drop = FALSE]
			  # --------------------------
			  # Ensure all sample dimensions align
			  # --------------------------
			  stopifnot(
				nrow(adj_expression_clean) == nrow(cis_gt_clean),
				nrow(cov_clean) == nrow(peers_clean),
				nrow(adj_expression_clean) == nrow(cov_clean)
			  )
			  # --------------------------
			  # Build regression input
			  # --------------------------
			  colnames(adj_expression_clean) <- "expr"
			  lm_df <- data.frame(expr = adj_expression_clean$expr, cov_clean, peers_clean)
			  # --------------------------
			  # Fit model
			  # --------------------------
			  if (nrow(lm_df) > 2 && ncol(cis_gt_clean) > 0) {
  				# Step 1: Adjust expression for covariates + PEER
  				model_adj <- lm(expr ~ ., data = lm_df)
  				residuals_clean <- residuals(model_adj)
  				# Step 2: Test residuals vs genotype (single variant)
  				geno_df <- data.frame(geno = cis_gt_clean[, 1])
  				model <- lm(residuals_clean ~ geno_df$geno, na.action = na.omit)
  				# --------------------------
  				# Extract model results
  				# --------------------------
  				coef_info <- summary(model)$coefficients
  				formatted <- format_output(coef_info)  # custom user-defined function
  				model_summary <- c(Trait, variant_from_geno, SNP, testID, gene_name, formatted)
  				write(model_summary, file = model_summary_file, append = TRUE, ncol = 13, sep = "\t")
			  }
			}
		}else{
			cat("\nNo variants from gt match chr",chrom,":",bp,":",ref,":",alt)
		}
	}else{
		cat("\nNo lead variants from ", chrom)
	}
}

# 1. Keep overlapped samples in genotype
# 2. Select genes in flank regions for lead variants
# 3. If more than 2 genes for analyses, keep samples overlapped between genotype and expression
# 4. run lm
