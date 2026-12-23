suppressMessages(library(dplyr))
suppressMessages(library(data.table))
suppressMessages(library(tidyr))
suppressMessages(library("coloc"))
suppressMessages(library(purrr))
suppressMessages(library(readxl))
suppressMessages(library(arrow))
library(renv)
renv::restore()
args <- commandArgs(trailingOnly = TRUE)

################################
####Step 1: Define variables####
################################
flank_length <- 1000000
xqtl_prefix <- "Protein_S323"
GWAS_ss_root="/data/sbcs/GuoLab/backup/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/MetaXcan-EUR-EAS-250K/"
gwas_ss_tag="EUREAS250K"
xqtls_root=paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/tensorqtls/")
out_root=paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/pqtl_coloc/colocalization/",gwas_ss_tag)
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

################################
####Step 2: Load functions####
################################
source("./coloc_gwas_xqtl_support.R")

################################
####Step 3: coloc ##############
################################
leadv_lmres_df<- data.frame(fread(paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/pqtl_coloc/lmres_res/res.csv")))

#Select rows with P sig
leadv_lmres_df_sig <- leadv_lmres_df[!is.na(leadv_lmres_df$slope_p) & (leadv_lmres_df$slope_p<0.05), ]
if(dim(leadv_lmres_df_sig)[1]==0){
cat("No sig ",xqtl_prefix," are found")
q()}

#Define a list to store resutls
stash <- matrix(integer(0), nrow = 0, ncol = 13) %>% as.data.frame()
names(stash) <- c(
   "disease", "lead_variant", "rs", "CHR","POS", "gene_id", "gene_name","nsnps",
   "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf") 

#
for (row_index in 1:dim(leadv_lmres_df_sig)[1]) {
    cat(row_index,"/",dim(leadv_lmres_df_sig)[1])
	##Load GWAS lead variants and the flank gwas variants 
	lead_variant = leadv_lmres_df_sig[row_index,"chr_bp_ref_alt.geno.X."]
	rs=leadv_lmres_df_sig[row_index,"rs"]
	disease = leadv_lmres_df_sig[row_index,"Trait"]
	gene_id = leadv_lmres_df_sig[row_index,"gene_id"]
	gene_name = leadv_lmres_df_sig[row_index,"gene_name"]
	chr = strsplit(lead_variant, ":")[[1]][1]
	pos = strsplit(lead_variant,":")[[1]][2]
	
	##Load GWAS ss, SNP(rs) as rownames
	gwas_variants_flank_leadvariant = get_gwas_variants_for_leadvariant2(GWAS_ss_root, chr, pos, flank_length)
	
	##Load xqtls
	xqtls=as.data.frame(read_parquet(paste0(xqtls_root, xqtl_prefix, ".cis_qtl_pairs.chr", chr,".parquet")))
	##Find xqtls overlapped with gwas variants, SNP(rs) as rownames
	#phenotype_id   variant_id  start_distance        af  ma_samples  ma_count  pval_nominal    slope  slope_se
	# select qtls only for the target gene
	qtls.ss.geneid.raw <- filter(xqtls, str_detect(phenotype_id, gene_id)) 
    #Split variant_id into information
	qtls.ss.geneid.raw <- qtls.ss.geneid.raw %>%
	  separate(variant_id, into = c("SNP", "info"), sep = ";", remove = FALSE) %>%
	  separate(info, into = c("CHR", "BP", "A2", "A1"), sep = ":", remove = TRUE) %>%
	  mutate(
		CHR = str_remove(CHR, "^chr"),    # remove 'chr' prefix
		BP = suppressWarnings(as.numeric(BP))
	  )
	#rename some columns
	qtls.ss.geneid.raw <- qtls.ss.geneid.raw %>% rename(P = pval_nominal, BETA=slope, SE=slope_se)
	#remove duplicated and NA SNP. 
	qtls.ss.geneid <- qtls.ss.geneid.raw[!duplicated(qtls.ss.geneid.raw$SNP) & !is.na(qtls.ss.geneid.raw$SNP), ]
	#select complete cases
	qtls.ss.geneid_comp <- qtls.ss.geneid[complete.cases(qtls.ss.geneid), ]
	qtls.ss.geneid <- filter(qtls.ss.geneid, P>0 & P<1)
	rownames(qtls.ss.geneid) <- qtls.ss.geneid$SNP

	###Match xqtls and GWAS betas
	match_xqtl_gwas = matching_xqtls_and_gwas(gwas_variants_flank_leadvariant, qtls.ss.geneid)
		
	###Conduct coloc when over 50? variants overlapped between GWAS and pQTLs
	coloc_res=c("NA","NA","NA","NA","NA","NA")
	if(nrow(match_xqtl_gwas)>=50){
			ds1 = list(beta=match_xqtl_gwas$BETA_g, varbeta=(match_xqtl_gwas$SE_g)^2, 
					   pvalues=match_xqtl_gwas$P_g, snp=match_xqtl_gwas$SNP, 
					   type = "cc", N = as.numeric(sample_size_dict[[paste0(disease,"_ss")]]))
			ds2 = list(beta=match_xqtl_gwas$BETA_x, varbeta=(match_xqtl_gwas$SE_x)^2, 
					   pvalues=match_xqtl_gwas$P_x, snp=match_xqtl_gwas$SNP,
					   type = "quant", N = as.numeric(sample_size_dict[xqtl_prefix]))
			result <- coloc.abf(ds1, ds2, MAF=match_xqtl_gwas$maf)
			##Store coloc results if exits
			coloc_res=unlist(result$summary)
			if(coloc_res[6]>=0.5){fwrite(result$result, paste0(out_root,"/",xqtl_prefix,"_",disease,"_",lead_variant,"_",gene_id,".coloc.csv"))}
	}else{
		cat("Skipping ",gene_id,", less than 50 overlap btw gwas region and xqtl.\n")
	}
	stash[nrow(stash) + 1, ] <- c(disease, lead_variant, rs, chr, pos, gene_id, gene_name, coloc_res)
	cat("Total rows processed:", nrow(stash), "\n")
}
fwrite(stash, paste0(out_root,"/", xqtl_prefix,"_",as.character(flank_length/1000),"K.csv"))
