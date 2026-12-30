#!/usr/bin/env bash
#SBATCH --account=l2_bioinfo1
#SBATCH --job-name=crc_acat
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
# Submit from PWAS_SpatialPro_CRC/src.
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from src}"
module load python/3.12.4 arrow/25.0.0 r/4.5.0
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
export PYTHONNOUSERSITE=1
export TENSORQTL_PYTHON="${TENSORQTL_PYTHON:-$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export R_DATATABLE_NUM_THREADS="$OMP_NUM_THREADS"
if [[ -d "$PWD/.acat-library" ]]; then
    export R_LIBS="$PWD/.acat-library${R_LIBS:+:$R_LIBS}"
fi
exec bash GWAS_leadvar_coloc_SMR/run_leadvar_acat.sh "$@"
