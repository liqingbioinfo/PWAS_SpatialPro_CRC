#!/bin/bash
#SBATCH --job-name=hidden_factors
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0
#SBATCH --account=l2_bioinfo1

# Stage 2 (PEER) for the VUMC protein QTL run. Submit from this folder:
#   sbatch 2_hidden_factors.sh
set -euo pipefail

module load python/3.12.4 arrow
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src/M2_BulkTranscriptomics/02_quantitative_trait_loci
CFG=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src/config/qtl_vumc_protein.yaml

.venv/bin/python 2_hidden_factors.py --config "$CFG"
