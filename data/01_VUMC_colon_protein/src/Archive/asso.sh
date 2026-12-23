#!/bin/bash
#SBATCH --job-name=asso_UVA
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=40G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0

/nobackup/sbcs/liq17/biosoft/MetaXcan/software/SPrediXcan.py --model_db_path Meth_UVA.db --covariance Meth_UVA_cov.txt.gz --gwas_folder /nobackup/sbcs/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/MetaXcan-UK-US/ --gwas_file_pattern ".*gz" --snp_column SNP --effect_allele_column A1 --non_effect_allele_column A2 --beta_column BETA  --pvalue_column P --output_file  Meth_UVA.TWAS --verbosity 1

