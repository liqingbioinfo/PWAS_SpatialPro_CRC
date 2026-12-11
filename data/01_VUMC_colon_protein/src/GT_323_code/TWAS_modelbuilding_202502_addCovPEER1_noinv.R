source("/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/src/GT_323_code/renv/activate.R")

library("methods")
library("glmnet")
library("stringr")
library("data.table")
library("dplyr")
args <- commandArgs(trailingOnly=TRUE)

###### I. paramter ###### 
chrom <- as.character(args[1])
print(chrom)

module="EUR180K" #"EUR180K", "EUREAS250K",
test_tag="addCovPEER1_noinv" #addCovPEER1_noinv, addCovProPCs_noinv

###### II. input files ######
if(test_tag=="addCovPEER1_noinv"){
	peer_file = "/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/processed/protein/annot_file_MedianNorm_Log2_323.PEERFactors.csv"
}

prefix <- paste0("/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/PWAS_202611/TFTWAS_",module,"/",test_tag,"/CRC_MedianNorm_323_",module)

snp_annot_file <- paste0("/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/processed/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/snps_in_gwas_ss/",module,"_CRC_Pro_v2_E323.chr",chrom,".annot.tsv")

genotype_file <- paste0("/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/processed/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/CRC_Pro_v2_E323.chr",chrom,".GT.traw")

gene_annot_file  <- "/data/l2_bioinfo1/liq17/LQ_references/gencode/gencode.v26.annotation.gtf"

expression_file <-  "/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/processed/protein/annot_file_MedianNorm_Log2_323.csv" # MedianNorm -> Log2

covariates_file <- "/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/raw_data_MetaInfo/covariates323.csv"

###### III. Set function  ######
source("/data/l2_bioinfo1/liq17/LQ_frameworks/Archive/GenoPhenoBasic.R")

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
    tss_best_fit <- sum(expr_adj**2)
    rss_best_fit <- sum((expr_adj - expr_adj_pred)**2)
	R2_mean <- mean(R2)
    R2_sd <- sd(R2)
    inR2 <- 1 - (rss_best_fit/tss_best_fit) # All sample, in sample R2
    
    n_samp <- length(expr_adj)
    weights <- best_fit$beta[which(best_fit$beta[,best_lam_ind] != 0), best_lam_ind]
    weighted_snps <- names(best_fit$beta[,best_lam_ind])[which(best_fit$beta[,best_lam_ind] != 0)]

    # old way (keep to trace errors)
    pred_perf <- summary(lm(expr_adj ~ fit$fit.preval[,best_lam_ind]))
    pred_perf_rsq <- pred_perf$r.squared
    pred_perf_pval <- pred_perf$coef[2,4]
	
	# up to date way to calcuate coefficient of determination
	y    <- expr_adj
	yhat <- fit$fit.preval[, best_lam_ind]
	tss_global <- sum((y - mean(y))^2)
	rss_global <- sum((y - yhat)^2)
	R2_global  <- 1 - rss_global/tss_global
	
	r_global <- cor(y, yhat)
	
    out <- list(weights = weights, n_weights = n_nonzero, weighted_snps = weighted_snps, R2_mean = R2_mean, R2_sd = R2_sd,
                inR2 = inR2, pred_perf_rsq = pred_perf_rsq, pred_perf_pval = pred_perf_pval, R2_global=R2_global, r_global=r_global)
  } else {
    out <- list(weights = NA, n_weights = n_nonzero, weighted_snps = NA, R2_mean = NA, R2_sd = NA,
                inR2 = NA, pred_perf_rsq = NA, pred_perf_pval = NA, R2_global=NA, r_global=NA)
  }
  out
}

###### IV. run analysis ######
# parameter for analysis 
maf=0.05
n_times=3
n_k_folds=10
cis_window=1000000
alpha=0.5

# 1. Inite analysis
gene_annot <- get_gene_annotation(gene_annot_file, chrom)
proteinNames_Ensembl_map=fread("/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/raw_data_MetaInfo/ProteinName_MapToEnsembl_20250122.tsv")
proteinNames_Ensembl_map$From <- gsub("_HUMAN", "", proteinNames_Ensembl_map$From)
proteinNames_Ensembl_map$To <- gsub("(ENSG[0-9]+)\\.\\d+", "\\1", proteinNames_Ensembl_map$To)
print(paste0("Unique number of proteins Name for Ensemble is ", length(unique(proteinNames_Ensembl_map$From))))

#proteinNames_Ensembl_map contains one gene symbol mapped to multiple ENSG number from diff genecode
proteinNames_Ensembl_map_v26 = proteinNames_Ensembl_map[proteinNames_Ensembl_map$To %in% gene_annot$geneid, ]
proteinNames_GeneSymbol_map_v26 <- merge(
  proteinNames_Ensembl_map_v26, 
  gene_annot, 
  by.x = "To",   # Column in proteinNames_Ensembl_map
  by.y = "geneid"  # Column in gene_annot
)

# Create a mapping vector
mapping <- setNames(proteinNames_GeneSymbol_map_v26$gene_name, proteinNames_GeneSymbol_map_v26$From)
#proteinNames_Ensembl_map=proteinNames_Ensembl_map[proteinNames_Ensembl_map$To!="NotInUniport"]

# 2. Expression genes check
expr_df_1 <- t(as.data.frame(read.csv(expression_file, header=T,row.names=1)))#ProteinName as columns, #SampleIDs as rows
covariates_df <- as.data.frame(read.csv(covariates_file, header=T,row.names=1)) #Samples as rows
peer_df <- as.data.frame(read.csv(peer_file, header=T,row.names=1)) #Samples as rows

# Replace column names using mapping
new_colnames <- ifelse(colnames(expr_df_1) %in% names(mapping), mapping[colnames(expr_df_1)], paste0(colnames(expr_df_1), "_NoSymbolNotChrom"))
# Update column names in expr_df
colnames(expr_df_1) <- new_colnames

expr_df = as.data.frame(expr_df_1[, !grepl("_NoSymbolNotChrom", colnames(expr_df_1))])
if(!is.null(expr_df) & (dim(expr_df)[2]!=0)){
  print(paste0("Number of genes to be analyzed ", as.character(dim(expr_df)[2])))
}else{
  print("No genes remain, exit")
  q()
}
genes <- colnames(expr_df)
n_genes <- length(expr_df)

# 3. Organize gentoyep and expression to contain only common subjects
snp_annot_raw <- as.data.frame(fread(snp_annot_file))
snp_annot <- snp_annot_raw %>% filter(as.character(chr) == as.character(chrom)) #SNP     varID   chr     pos     ref     effect
#Load genotype
gt_df_0<- as.data.frame(fread(genotype_file,sep="\t",header=T))
# Modification of sampels names, mapped GenoIDs to ProteinIDs
gt_df_samples = colnames(gt_df_0)
gt_df_samples_new = gsub("^0_", "", gt_df_samples)
ProIDs_GenoIDs_map=fread("/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/raw_data_MetaInfo/ProIDs_MapTo_GenoIDs.csv") #ProteinSampleIDs,GenotypeIDInVCF
mapping2=setNames(ProIDs_GenoIDs_map$ProteinSampleIDs, ProIDs_GenoIDs_map$GenotypeIDInVCF)
new_colnames <- ifelse(gt_df_samples_new %in% names(mapping2), mapping2[gt_df_samples_new], gt_df_samples_new)
colnames(gt_df_0)=new_colnames
# Modification of SNP IDs
gt_df_0$SNP = gsub("(rs[0-9]+).*", "\\1", gt_df_0$SNP)
gt_df_1 <- gt_df_0[!duplicated(gt_df_0$SNP), ]
# Extract samples mapping expr and MAF
gt_df <- get_maf_filtered_genotype_withhead(gt_df_1, maf, rownames(expr_df))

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

# 4. Output model res
seed <- 20250209
set.seed(seed)

# output file
model_summary_file <- paste0(prefix,'_chr',chrom,'_model_summaries.txt')
model_summary_cols <- c('gene_id', 'gene_name', 'alpha', 'cv_mse', 'lambda_iteration', 'lambda_min', 'n_snps_in_model',
					  'cv_R2_avg', 'cv_R2_sd', 'in_sample_R2', 'pred_perf_R2', 'pred_perf_pval', 'R2_global', 'r_global')
write(model_summary_cols, file = model_summary_file, ncol = 14, sep = '\t')

weights_file <- paste0(prefix,'_chr',chrom,'_weights.txt')
weights_col <- c('gene_id', 'rsid', 'varID', 'ref', 'alt', 'beta')
write(weights_col, file = weights_file, ncol = 6, sep = '\t')

covariance_file <- paste0(prefix,'_chr',chrom,'_covariances.txt')
covariance_col <- c('gene_id', 'rsid1', 'rsid2', 'corvarianceValues')
write(covariance_col, file = covariance_file, ncol = 4, sep = ' ')

for (i in 1:n_genes) {
	cat(i, "/", n_genes, "\n")
	gene <- genes[i]
	gene_name <- as.character(gene_annot$genename[gene_annot$genename == gene])
	model_summary <- c(gene, gene_name, alpha, NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA)
	coords <- get_gene_coords(gene_annot, gene)
	if(length(coords)==2){
		cis_gt_raw <- get_cis_genotype(gt_df, snp_annot, "pos", coords, cis_window) #coords from hg38, snp_annot also need hg38
		tryCatch({    
			if (ncol(cis_gt_raw) >= 2) {
				adj_expression <- expr_df_match_gt[, i, drop = FALSE]
				#Remove samples with missing data from protein file, genotype file and covariate file
				missing_idx <- which(is.na(adj_expression[, 1]))
				if(length(missing_idx)>0){
					adj_expression_clean <- adj_expression[-missing_idx, , drop = FALSE]
					cis_gt_tmp <- cis_gt_raw[-missing_idx, ]
					cov_clean <- covariates_df_match_gt[-missing_idx, ]
					peers_clean <- peer_df_match_gt[-missing_idx, ]
				}else{
					adj_expression_clean <- adj_expression
					cis_gt_tmp <- cis_gt_raw
					cov_clean <- covariates_df_match_gt
					peers_clean <- peer_df_match_gt
				}
				cis_gt_clean = cis_gt_tmp[,colSums(is.na(cis_gt_tmp)) == 0]
				
				#Get residule from adjusted expression
				colnames(adj_expression_clean) <- c("expr")
				lm_df <- data.frame(expr = adj_expression_clean, cov_clean, peers_clean)
				model <- lm(expr ~ ., data = lm_df)
				residuals_clean <- data.frame(resid(model))
				colnames(residuals_clean) <- c("expr_residual")
				
				#Create cross validation folders based on remaining samples
				n_samples_clean = length(residuals_clean[, 1])
				print(paste0("Samples for ",gene," is ",as.character(n_samples_clean)))
				cv_fold_ids <- matrix(nrow = n_samples_clean, ncol = n_times)
				for (j in 1:n_times){cv_fold_ids[,j] <- sample(1:n_k_folds, n_samples_clean, replace = TRUE)}
				
				#Run elastic net models
				elnet_out <- do_elastic_net(cis_gt_clean, residuals_clean[, 1], n_k_folds, cv_fold_ids, n_times, alpha)
				if (length(elnet_out) > 0) {
					eval <- evaluate_performance(cis_gt_clean, residuals_clean[, 1], elnet_out$cv_fit, elnet_out$best_lam_ind, elnet_out$best_lambda, cv_fold_ids, n_k_folds)
					model_summary <- c(gene, as.character(gene_name), alpha, elnet_out$min_avg_cvm, elnet_out$best_lam_ind,
								   elnet_out$best_lambda, eval$n_weights, eval$R2_mean, eval$R2_sd, eval$inR2,
								   eval$pred_perf_rsq, eval$pred_perf_pval, eval$R2_global, eval$r_global)
					if (eval$n_weights > 0) {
					  weighted_snps_info <- snp_annot %>% dplyr::filter(SNP %in% eval$weighted_snps) %>% dplyr::select(SNP, ref, effect)
					  weighted_snps_info$varID <- weighted_snps_info$SNP
					  weighted_snps_info$gene <- gene
					  weighted_snps_info <- weighted_snps_info %>% merge(data.frame(weights = eval$weights, SNP=eval$weighted_snps), by = 'SNP') %>% dplyr::select(gene, SNP, varID, ref, effect, weights)
					  write.table(weighted_snps_info, file = weights_file, append = TRUE, quote = FALSE, col.names = FALSE, row.names = FALSE, sep = '\t')
					  do_covariance(gene, cis_gt_clean, weighted_snps_info$SNP, weighted_snps_info$SNP, covariance_file)
					}
				}
			}
			print(model_summary)
			write(model_summary, file = model_summary_file, append = TRUE, ncol = 14, sep = '\t')
		},error=function(e){message("Error in processing gene ", gene, ": ", e$message)})
	}
}
