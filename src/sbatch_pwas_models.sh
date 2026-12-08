#!/bin/bash
#SBATCH --job-name=pwas_models
#SBATCH --error=%x-%A_%a.error
#SBATCH --out=%x-%A_%a.out
#SBATCH --mem=24G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=3-00:00:00
#SBATCH --array=1-22
#SBATCH --account=l2_bioinfo1

set -euo pipefail

# ==============================================================================
# SLURM array wrapper for stage 4: one chromosome per task.
#
#   sbatch sbatch_pwas_models.sh ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml
#   sbatch sbatch_pwas_models.sh ../02_GTEx_colon_protein/config/config_crc_protein_gtex.yaml
#   sbatch --array=1-5 sbatch_pwas_models.sh $CFG      # subset of chromosomes
#
# conda activate the environment that carries R with glmnet, data.table, dplyr,
# yaml, DBI and RSQLite before submitting (the same one the TWAS models used).
# ==============================================================================

SCRIPT_DIR="/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src"
CONFIG_FILE="${1:?usage: sbatch sbatch_pwas_models.sh <config_crc_protein_*.yaml>}"
CHROM="${SLURM_ARRAY_TASK_ID:-${2:?pass a chromosome when running outside a job array}}"

Rscript "${SCRIPT_DIR}/4_pwas_models.R" --config "${CONFIG_FILE}" --chrom "${CHROM}"
