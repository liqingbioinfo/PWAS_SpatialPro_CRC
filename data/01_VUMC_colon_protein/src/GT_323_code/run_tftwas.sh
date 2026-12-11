#!/bin/bash
#SBATCH --job-name=PWAS
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0
#SBATCH --account=l2_bioinfo1

#Rscript GroupLASSO_transTFs_pvalues2.R $1
Rscript TWAS_modelbuilding_202502_addCovPEER1_noinv.R $1
