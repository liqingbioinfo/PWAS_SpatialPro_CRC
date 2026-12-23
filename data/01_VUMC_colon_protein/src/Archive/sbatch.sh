#!/bin/bash
#SBATCH --job-name=peer_vumc
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=60G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0
#SBATCH	--account=l2_bioinfo1

#module load StdEnv/2023
#module load r/4.5.0

#################
#### R scripts#####
#################
#Get peer factors
#Rscript get_peerfactor_vumc.R

#Rscript LeadVariants_Profile_lm2.R $1
#Rscript coloc_gwas_pQTL.R



#################
#### Python scripts#####
#################
#python Mapping_proteins_nearby_TFs.py
#python process_peer_gtex.py
python process_peer_vumc.py
