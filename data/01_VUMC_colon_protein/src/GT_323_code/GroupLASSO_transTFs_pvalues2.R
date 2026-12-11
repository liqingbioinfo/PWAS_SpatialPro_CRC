# Author: Qing Li 
# Edit time: 
# 2026-02-03
# 2026-02-09
# Abstract: Add function for selecting TFs using group lasso
# conda activate tftwas_coloc
# RAM >= 40G
library("methods")
library("glmnet")
library("stringr")
library("data.table")
library("dplyr")
library("grpreg")
args <- commandArgs(trailingOnly=TRUE)

###### I. paramter ###### 
chrom <- as.character(args[1])
print(chrom)
module="EUREAS250K" #"EUR180K", "EUREAS250K",
test_tag="addCovPEER1_noinv" #addCovPEER1_noinv, addCovProPCs_noinv

###### I. Set function  ######
source("/data/sbcs/GuoLab/backup/liq17/GenoPhenoBasic.R")

do_elastic_net <- function(cis_gt, expr_adj, n_folds, cv_fold_ids, n_times, alpha) {
    cis_gt <- as.matrix(cis_gt)
    fit <- cv.glmnet(cis_gt, expr_adj, nfolds = n_folds, alpha = alpha, keep = TRUE, type.measure='mse', foldid = cv_fold_ids[,1], parallel = FALSE)
    lambda_seq <- fit$lambda
    cvms <- matrix(nrow=length(lambda_seq), ncol=n_times)
    fits <- list()
    fits[[1]] <- fit
    cvms <- matrix(nrow = 100, ncol = n_times)
    cvms[1:length(fit$cvm),1] <- fit$cvm
    for (i in 2:(n_times)) {
      fit <- cv.glmnet(cis_gt, expr_adj, lambda = lambda_seq, nfolds = n_folds, alpha = alpha, keep = FALSE, foldid = cv_fold_ids[,i], parallel = FALSE)
      fits[[i]] <- fit
      cvms[1:length(fit$cvm),i] <- fit$cvm
    }
    avg_cvm <- rowMeans(cvms)
    best_lam_ind <- which.min(avg_cvm)
    best_lambda <- lambda_seq[best_lam_ind]
    out <- list(cv_fit = fits[[1]], min_avg_cvm = min(avg_cvm, na.rm = T), best_lam_ind = best_lam_ind, best_lambda = best_lambda)
    out
}

evaluate_performance <- function(cis_gt, expr_adj, fit, best_lam_ind, best_lambda, cv_fold_ids, n_folds) {
  n_nonzero <- fit$nzero[best_lam_ind]
  if (n_nonzero > 0) {
    R2 <- rep(0, n_folds)
    for (j in (1:n_folds)) {
      fold_idxs <- which(cv_fold_ids[,1] == j)
      tss <- sum(expr_adj[fold_idxs]**2)
      rss <- sum((expr_adj[fold_idxs] - fit$fit.preval[fold_idxs, best_lam_ind])**2)
      R2[j] <- 1 - (rss/tss)
    }
    best_fit <- fit$glmnet.fit
    expr_adj_pred <- predict(best_fit, as.matrix(cis_gt), s = best_lambda)
    tss <- sum(expr_adj**2)
    rss <- sum((expr_adj - expr_adj_pred)**2)
    
    n_samp <- length(expr_adj)
    weights <- best_fit$beta[which(best_fit$beta[,best_lam_ind] != 0), best_lam_ind]
    weighted_snps <- names(best_fit$beta[,best_lam_ind])[which(best_fit$beta[,best_lam_ind] != 0)]
    R2_mean <- mean(R2)
    R2_sd <- sd(R2)
    inR2 <- 1 - (rss/tss)
    # Old way
    pred_perf <- summary(lm(expr_adj ~ fit$fit.preval[,best_lam_ind]))
    pred_perf_rsq <- pred_perf$r.squared
    
    pred_perf_pval <- pred_perf$coef[2,4]
    out <- list(weights = weights, n_weights = n_nonzero, weighted_snps = weighted_snps, R2_mean = R2_mean, R2_sd = R2_sd,
                inR2 = inR2, pred_perf_rsq = pred_perf_rsq, pred_perf_pval = pred_perf_pval)
  } else {
    out <- list(weights = NA, n_weights = n_nonzero, weighted_snps = NA, R2_mean = NA, R2_sd = NA,
                inR2 = NA, pred_perf_rsq = NA, pred_perf_pval = NA)
  }
  out
}

### Generate protein name mapping dict
build_protein_to_gene_mapping <- function(gene_annot_file,chrom,protein_ensembl_map_file) {
  # Get gene annotation (user-defined function)
  gene_annot <- get_gene_annotation(gene_annot_file, chrom)
  # Read protein → Ensembl mapping
  proteinNames_Ensembl_map <- data.table::fread(protein_ensembl_map_file)
  # Clean protein and Ensembl IDs
  proteinNames_Ensembl_map$From <- gsub("_HUMAN", "", proteinNames_Ensembl_map$From)
  proteinNames_Ensembl_map$To <- gsub("(ENSG[0-9]+)\\.\\d+", "\\1", proteinNames_Ensembl_map$To)
  message(
    "Unique number of protein names mapped to Ensembl: ",
    length(unique(proteinNames_Ensembl_map$From))
  )
  # Keep only Ensembl IDs present in gene annotation (e.g. GENCODE v26)
  proteinNames_Ensembl_map_v26 <- proteinNames_Ensembl_map[proteinNames_Ensembl_map$To %in% gene_annot$geneid,]
  # Merge with gene annotation to get gene symbols
  proteinNames_GeneSymbol_map_v26 <- merge(
    proteinNames_Ensembl_map_v26,
    gene_annot,
    by.x = "To",
    by.y = "geneid"
  )
  # Create mapping: ProteinName -> GeneSymbol
  mapping <- setNames(proteinNames_GeneSymbol_map_v26$gene_name,proteinNames_GeneSymbol_map_v26$From)
  return(list(mapping = mapping,gene_annot = gene_annot))
}

### Genotype processing function
process_genotype_chr <- function(genotype_file,expr_df,maf,ProIDs_GenoIDs_mapping_file) {
  gt_df_0 <- as.data.frame(fread(genotype_file, sep = "\t", header = TRUE))
  ## sample name mapping
  gt_df_samples <- colnames(gt_df_0)
  gt_df_samples_new <- gsub("^0_", "", gt_df_samples)
  ProIDs_GenoIDs_map <- fread(ProIDs_GenoIDs_mapping_file)
  mapping2 <- setNames(
    ProIDs_GenoIDs_map$ProteinSampleIDs,
    ProIDs_GenoIDs_map$GenotypeIDInVCF
  )
  new_colnames <- ifelse(
    gt_df_samples_new %in% names(mapping2),
    mapping2[gt_df_samples_new],
    gt_df_samples_new
  )
  colnames(gt_df_0) <- new_colnames
  ## clean SNP IDs
  gt_df_0$SNP <- gsub("(rs[0-9]+).*", "\\1", gt_df_0$SNP)
  gt_df_1 <- gt_df_0[!duplicated(gt_df_0$SNP), ]
  ## MAF filter + sample intersect
  gt_df <- as.matrix(get_maf_filtered_genotype_withhead(gt_df_1,maf,rownames(expr_df)))
  return(gt_df)
}

### Expression processing function
process_expression_file <- function(expression_file, mapping) {
  # Read and transpose expression matrix
  expr_df_1 <- t(as.data.frame(read.csv(expression_file, header = TRUE, row.names = 1)))
  # Update column names using mapping
  new_colnames <- ifelse(colnames(expr_df_1) %in% names(mapping),mapping[colnames(expr_df_1)],
  paste0(colnames(expr_df_1), "_NoSymbolNotChrom"))
  colnames(expr_df_1) <- new_colnames
  # Remove unmapped genes
  expr_df <- as.data.frame(expr_df_1[, !grepl("_NoSymbolNotChrom", colnames(expr_df_1)), drop = FALSE])
  # Check remaining genes
  if (!is.null(expr_df) && ncol(expr_df) != 0) {message("Number of genes to be analyzed: ", ncol(expr_df))
  } else {stop("No genes remain after filtering.")}
  # Output
  genes <- colnames(expr_df)
  n_genes <- ncol(expr_df)
  return(list(
	expr_df = expr_df,
    genes = genes,
    n_genes = n_genes
  ))
}

## TF_variants functions
# Input: gene_expression, genotype, gene_TFs_matrix, TF_variants
# Output: TF variants for the candidate gene
transTF_vars_gt <- function(gene_name, gt_list, gene_TFs_matrix, TF_variants_matrix) {
	# Find TFs in the proxy of gene
	genename=gene_name # colnames should not be the same as the input variant name
	gene_proxy_TFs_row <- gene_TFs_matrix[gene_TFs_matrix$gene_name == genename, ]
	if (nrow(gene_proxy_TFs_row) == 0) {	warning(paste("No TF proxy row found for gene:", gene_name))
    return(NULL)}
	# Remove _start/_end to get TF names
	proxy_mask <- gene_proxy_TFs_row[, 4:ncol(gene_proxy_TFs_row)] != 0
	gene_proxy_TFs <- unique(sub("_f_end|_n_start", "", names(gene_proxy_TFs_row)[proxy_mask][-c(1:3)]))
	gene_proxy_TFs <- gene_proxy_TFs[!is.na(gene_proxy_TFs)]
	if (length(gene_proxy_TFs) == 0) {warning(paste("No proxy TFs found for gene:", gene_name, "\n"))
    return(NULL)}
	# Select Variantes for gene proxy TFs
	gene_proxy_TFs_variants_df <- TF_variants_matrix[TF_variants_matrix$Protein %in% gene_proxy_TFs, ,drop = FALSE]
	gene_proxy_TFs_variants_df <- gene_proxy_TFs_variants_df[order(gene_proxy_TFs_variants_df$Protein), ]
	# For each TF, find its chrom and variants, overlap inhouse genotype with TF variants. 
	# Store overlapped genotype into TF_var_gt_list; Store the variants, TF, chr into TF_var_keep_list list
	TF_var_gt_list <- list()
	variant_map <- NULL
	cat(paste(gene_name,"|", length(gene_proxy_TFs),"|", paste(gene_proxy_TFs, collapse = ", ")),"\n")
	for (TF in gene_proxy_TFs) {
	  ## 1.TF chrom
	  TF_chr <- unique(gene_proxy_TFs_variants_df[gene_proxy_TFs_variants_df$Protein == TF]$chr)
	  if (length(TF_chr) != 1) {stop(paste("TF", TF, "maps to multiple chromosomes:", paste(TF_chr, collapse = ",")))}
	  if (!TF_chr %in% names(gt_list)){next} #If TF gene chrom variants are not in inhouse genotype file
	  gt_chr <- gt_list[[TF_chr]]
	  ## 2.Select TF variants
	  TF_snps <- gene_proxy_TFs_variants_df$SNP[gene_proxy_TFs_variants_df$Protein == TF]
	  ## Overlap inhouse genotype with select TF variants
	  snps_keep <- intersect(colnames(gt_chr), TF_snps)
	  if (length(snps_keep) == 0){next} #next TF
	  ## 3️.genotype block
	  X_TF <- gt_chr[, snps_keep, drop = FALSE]
	  TF_var_gt_list[[TF]] <- X_TF
	  ## 4️.variant annotation（same order as snps_keep）
	  var_map_TF <- gene_proxy_TFs_variants_df[match(snps_keep, gene_proxy_TFs_variants_df$SNP), ,drop = FALSE]
	  variant_map <- rbind(variant_map, var_map_TF)
	}
	if (length(TF_var_gt_list) == 0) return(NULL)
	## final genotype matrix
	X <- do.call(cbind, TF_var_gt_list)
	## group labels: variant → TF (strictly aligned with X)
	TF_levels <- unique(variant_map$Protein)
	protein_factor <- factor(variant_map$Protein, levels = TF_levels)
	groups <- as.integer(protein_factor)
	## sanity check (CRITICAL)
	stopifnot(ncol(X) == length(groups))
	return(list(
	  X = X,
	  groups = groups,
	  TFs = TF_levels,
	  variant_map = variant_map
	))
}

GroupLASSO_to_select_TFs <- function(X, y, groups, group_names, nfolds = 10) {
  # ---------- 1. Run group LASSO ----------
  cvfit <- tryCatch(
    cv.grpreg(as.matrix(X), y, group = groups, nfolds = nfolds),
    error = function(e) {
      message("Group LASSO failed: ", e$message)
      return(NULL)
    }
  )
  if (is.null(cvfit)) return(NULL)
  # ---------- 2. Identify selected groups ----------
  selected_groups <- predict(cvfit, type = "groups", lambda = cvfit$lambda.min)
  selected_groups <- as.numeric(selected_groups)
  selected_group_ids <- which(selected_groups != 0)
  if (length(selected_group_ids) == 0) {
    message("No groups selected.")
    return(NULL)
  }
  # ---------- 3. Prepare selected variables ----------
  selected_vars <- which(groups %in% selected_group_ids)
  if (length(selected_vars) == 0) {
    message("No variables found for selected groups.\n")
    return(NULL)
  }
  X_selected <- as.matrix(X[, selected_vars, drop = FALSE])
  df_full <- data.frame(y = y, X_selected)
  fit_full <- lm(y ~ ., data = df_full)
  results_list <- list()
  # ---------- 4. Joint ANOVA test per group ----------
  for (g in selected_group_ids) {
    vars_g <- which(groups == g)
    vars_g_selected <- intersect(vars_g, selected_vars)
    if (length(vars_g_selected) == 0) next
    vars_minus_g <- setdiff(selected_vars, vars_g_selected)
    if (length(vars_minus_g) == 0) {
      fit_reduced <- lm(y ~ 1, data = df_full)
    } else {
      X_reduced <- as.matrix(X[, vars_minus_g, drop = FALSE])
      df_reduced <- data.frame(y = y, X_reduced)
      fit_reduced <- lm(y ~ ., data = df_reduced)
    }
    anova_res <- anova(fit_reduced, fit_full)
    p_value <- anova_res$`Pr(>F)`[2]
    results_list[[as.character(g)]] <- data.frame(
      group_id = g,
      TF_name = group_names[g],   
      p_value = p_value,
      snp = paste(colnames(X)[vars_g_selected], collapse = ", "),
      stringsAsFactors = FALSE
    )
  }
  output_df <- do.call(rbind, results_list)
  # ---------- 5. Multiple testing correction ----------
  output_df$FDR <- p.adjust(output_df$p_value, method = "BH")
  message(paste(length(selected_group_ids), "selected groups.\n"))
  return(list(
    cvfit = cvfit,
    selected_groups = selected_group_ids,
    selectTFs_vardf = output_df
  ))
}

###### III. input files ######
if(test_tag=="addCovPEER1_noinv"){
	peer_file = "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_Log2_323.PEERFactors.csv"
}

prefix <- paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/GT_323_res/TFTWAS_",module,"/",test_tag,"/transTF_PWAS/CRC_MedianNorm_323_transTF_",module)

snp_annot_file <- paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/snps_in_gwas_ss/",module,"_CRC_Pro_v2_E323.chr",chrom,".annot.tsv")

genotype_file <- paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/CRC_Pro_v2_E323.chr",chrom,".GT.traw")

gene_annot_file  <- "/data/sbcs/GuoLab/backup/liq17/ref/gencode/gencode.v26.annotation.gtf"

expression_file <-  "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_Log2_323.csv" # MedianNorm -> Log2

covariates_file <- "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/covariates323.csv"

ProIDs_GenoIDs_mapping_file<-"/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/ProIDs_MapTo_GenoIDs.csv"

chr_files <- paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/CRC_Pro_v2_E323.chr", 1:22, ".GT.traw")

TFs_chroms<-c(1,2,3,5,6,7,8,10,12,13,14,15,17,19,20,21,22)

proteinNames_Ensembl_map_file="/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/ProteinName_MapToEnsembl_20250122.tsv"

gene_TFs_matrix<-fread("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/gene_20kb_TFs.csv")
TF_variants_matrix<-fread("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/TFs_cis1M_pQTLs.csv")

###### IV. Main analysis ######
# parameter for analysis 
maf=0.05
n_times=3
n_k_folds=10
cis_window=1000000
alpha=0.5

# 1. Inite analysis
map_res = build_protein_to_gene_mapping(gene_annot_file, chrom, proteinNames_Ensembl_map_file) 
mapping = map_res$mapping
gene_annot = map_res$gene_annot

# 2. Covariance
covariates_df <- as.data.frame(read.csv(covariates_file, header=T,row.names=1)) #Samples as rows
peer_df <- as.data.frame(read.csv(peer_file, header=T,row.names=1)) #Samples as rows

# 3. Expr
expr_res = process_expression_file(expression_file, mapping)
expr_df = expr_res$expr_df
genes = expr_res$genes
n_genes = expr_res$n_genes

# 4. Organize gentoyep and expression to contain only common subjects
snp_annot_raw <- as.data.frame(fread(snp_annot_file))
snp_annot <- snp_annot_raw %>% filter(as.character(chr) == as.character(chrom)) 
#SNP     varID   chr     pos     ref     effect
#Load genotype for candidate chrom
gt_df<- process_genotype_chr(genotype_file, expr_df ,maf,ProIDs_GenoIDs_mapping_file)

#Order gene expression rows by gt sampels
indices <- match(row.names(gt_df), rownames(expr_df))
expr_df_match_gt <- expr_df[indices, ,drop = FALSE]
indices2 <- match(row.names(gt_df), rownames(covariates_df))
covariates_df_match_gt <- covariates_df[indices2, ,drop = FALSE]
indices3 <- match(row.names(gt_df), rownames(peer_df))
peer_df_match_gt <- peer_df[indices3, ,drop = FALSE]

if(dim(gt_df)[1] != dim(expr_df_match_gt)[1]){
  print("Selected genotype and expression do not have the same number of samples! Exit")
  q()}
print(paste0("Variantes in genotype after MAF ", as.character(dim(gt_df)[2])))

#Load genotype for TF chroms to be used in transTF
library(future.apply)
TF_chr_files=paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/CRC_Pro_v2_E323.chr",TFs_chroms,".GT.traw")
nworkers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 1))
plan(multisession, workers = nworkers)
gt_list <- future_lapply(
  TF_chr_files,
  process_genotype_chr,
  expr_df = expr_df,
  maf = maf,
  ProIDs_GenoIDs_mapping_file = ProIDs_GenoIDs_mapping_file
)
names(gt_list) <- paste0("chr", TFs_chroms)


seed <- 20260211
set.seed(seed)
gene_selectedTFs_vars <- list()

# output files
model_summary_file <- paste0(prefix,'_chr',chrom,'_model_summaries.txt')
model_summary_cols <- c('gene_id', 'gene_name', 'alpha', 'cv_mse', 'lambda_iteration', 'lambda_min', 'n_snps_in_model',
					  'cv_R2_avg', 'cv_R2_sd', 'in_sample_R2', 'pred_perf_R2', 'pred_perf_pval')
write(model_summary_cols, file = model_summary_file, ncol = 12, sep = '\t')

weights_file <- paste0(prefix,'_chr',chrom,'_weights.txt')
weights_col <- c('gene_id', 'rsid', 'varID', 'ref', 'alt', 'beta')
write(weights_col, file = weights_file, ncol = 6, sep = '\t')

covariance_file <- paste0(prefix,'_chr',chrom,'_covariances.txt')
covariance_col <- c('gene_id', 'rsid1', 'rsid2', 'corvarianceValues')
write(covariance_col, file = covariance_file, ncol = 4, sep = '\t')

for (i in 1:n_genes) {
	cat(i, "/", n_genes, "\n")
	gene <- genes[i]
	gene_name <- as.character(gene)
	coords <- get_gene_coords(gene_annot, gene)
	if (length(coords) == 2) {
		cis_gt_raw <- get_cis_genotype(gt_df, snp_annot, "pos", coords, cis_window)
		transTF_res <- transTF_vars_gt(gene_name, gt_list, gene_TFs_matrix, TF_variants_matrix)
		transTF_gt_raw <- transTF_res$X
		if (is.null(transTF_gt_raw)) next
		tryCatch({
			if (ncol(cis_gt_raw) >= 2) {
				adj_expression <- expr_df_match_gt[, i, drop = FALSE]
				missing_idx <- which(is.na(adj_expression[, 1]))
				if (length(missing_idx) > 0) {
				adj_expression_clean <- adj_expression[-missing_idx, , drop = FALSE]
				cis_gt_tmp <- cis_gt_raw[-missing_idx, ]
				transTF_gt_tmp <- transTF_gt_raw[-missing_idx, ]
				cov_clean <- covariates_df_match_gt[-missing_idx, ]
				peers_clean <- peer_df_match_gt[-missing_idx, ]
				} else {
				adj_expression_clean <- adj_expression
				cis_gt_tmp <- cis_gt_raw
				transTF_gt_tmp <- transTF_gt_raw
				cov_clean <- covariates_df_match_gt
				peers_clean <- peer_df_match_gt
				}
				cis_gt_clean <- cis_gt_tmp[, colSums(is.na(cis_gt_tmp)) == 0, drop = FALSE]
				transTF_gt_clean <- transTF_gt_tmp[, colSums(is.na(transTF_gt_tmp)) == 0, drop = FALSE]
				colnames(adj_expression_clean) <- "expr"
				lm_df <- data.frame(expr = adj_expression_clean[,1], cov_clean, peers_clean)
				model <- lm(expr ~ ., data = lm_df)
				residuals_clean <- resid(model)
				selectedTFs <- GroupLASSO_to_select_TFs(
				X = transTF_gt_clean,
				y = residuals_clean,
				groups = transTF_res$groups, 
				group_names=transTF_res$TFs
				)
				if (is.null(selectedTFs)) next
				gene_selectedTFs_vars[[gene_name]] <- selectedTFs$selectTFs_vardf
				
				# selected TFs with p value less than 0.05
				sig_df <- selectedTFs$selectTFs_vardf[
				is.finite(selectedTFs$selectTFs_vardf$p_value) & 
				selectedTFs$selectTFs_vardf$p_value <= 0.05,]
				if (is.null(sig_df) || nrow(sig_df) == 0) next
				message(paste(paste(sig_df$TF_name, collapse = ", "),"selected groups with p < 0.05.\n"))
				# sig_df <- subset(selectedTFs$selectTFs_vardf, FDR < 0.05)
				# Extract SNP strings
				snp_strings <- sig_df$snp
				# Split comma-separated SNPs into vector
				selectedTFs_p005_snps <- unique(unlist(strsplit(snp_strings, ",\\s*")))
				
				cis_tranTFs_gt_clean=cbind(cis_gt_clean,transTF_gt_clean[,selectedTFs_p005_snps])
				message(paste(
				"cis variants", dim(cis_gt_clean)[2],
				"transTF variants", dim(transTF_gt_clean[, selectedTFs_p005_snps, drop = FALSE])[2],
				"make up to total", dim(cis_tranTFs_gt_clean)[2], ".\n"))
				#Create cross validation folders based on remaining samples
				n_samples_clean = length(residuals_clean)
				print(paste0("Samples for ",gene," is ",as.character(n_samples_clean)))
				cv_fold_ids <- matrix(nrow = n_samples_clean, ncol = n_times)
				for (j in 1:n_times){cv_fold_ids[,j] <- sample(1:n_k_folds, n_samples_clean, replace = TRUE)}

				#Run elastic net models
				elnet_out <- do_elastic_net(cis_tranTFs_gt_clean, residuals_clean, n_k_folds, cv_fold_ids, n_times, alpha)
				if (length(elnet_out) > 0) {
					eval <- evaluate_performance(cis_tranTFs_gt_clean, residuals_clean, elnet_out$cv_fit, elnet_out$best_lam_ind, elnet_out$best_lambda, cv_fold_ids, n_k_folds)
					model_summary <- c(gene, as.character(gene_name), alpha, elnet_out$min_avg_cvm, elnet_out$best_lam_ind,
									   elnet_out$best_lambda, eval$n_weights, eval$R2_mean, eval$R2_sd, eval$inR2,
									   eval$pred_perf_rsq, eval$pred_perf_pval)
					if (eval$n_weights > 0) {
					  weighted_snps_info <- snp_annot %>% dplyr::filter(SNP %in% eval$weighted_snps) %>% dplyr::select(SNP, ref, effect)
					  weighted_snps_info$varID <- weighted_snps_info$SNP
					  weighted_snps_info$gene <- gene
					  weighted_snps_info <- weighted_snps_info %>% merge(data.frame(weights = eval$weights, SNP=eval$weighted_snps), by = 'SNP') %>% dplyr::select(gene, SNP, varID, ref, effect, weights)
					  write.table(weighted_snps_info, file = weights_file, append = TRUE, quote = FALSE, col.names = FALSE, row.names = FALSE, sep = '\t')
					  do_covariance(gene, cis_tranTFs_gt_clean, weighted_snps_info$SNP, weighted_snps_info$SNP, covariance_file)
					}
				}
			}
			print(model_summary)
			write(model_summary, file = model_summary_file, append = TRUE, ncol = 12, sep = '\t')
		},error=function(e){message("Error in processing gene ", gene, ": ", e$message)})
	}
}

gene_selectedTFs_vars_flat <- lapply(gene_selectedTFs_vars,function(x) unlist(x))
write.table(
  stack(gene_selectedTFs_vars_flat),
  file = paste0("chr", chrom, "_gene_selectedTFs_vars.txt"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE
)