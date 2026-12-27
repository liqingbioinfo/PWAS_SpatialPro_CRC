#!/bin/bash
#SBATCH --job-name=eqtl_pqtl
#SBATCH --account=l2_bioinfo1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
D="$PWD/PWAS_LeadVarpQTLs_proteins_pqtls_eqtls_coloc_smr"
mode=${1:-plan}
case "$mode" in targets|plan|run) ;; *) echo 'Use targets, plan or run'; exit 2 ;; esac
test -f "$D/analysis.R" || { echo 'Submit from src'; exit 2; }
src=$PWD
module load python/3.12.4 arrow/25.0.0 r/4.5.0
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
cd "$src"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
out="$src/../data/eqtl_pqtl_followup/${mode}_${SLURM_JOB_ID:-$(date +%Y%m%dT%H%M%S)}"
mkdir -p "$(dirname "$out")"
mkdir "$out"
echo "$out"
module list > "$out/modules.txt" 2>&1
cp config/config_crc_protein_{gtex,vumc}.yaml "$D/analysis.R" "$out/"
if [[ $mode == run ]]; then
    "$PLINK2_BIN" --version
    command -v "$SMR_BIN" >/dev/null
    if [[ -z ${EQTL_BED:-} && -z ${EQTL_N:-} ]]; then
        echo "Set EQTL_BED or verified EQTL_N before submitting" >&2
        exit 2
    fi
    for name in EQTL_BED EQTL_N EQTL_PATH VUMC_BED GTEX_BED LD_PREFIX; do
        echo "$name=${!name-}"
    done > "$out/inputs.txt"
fi
Rscript "$D/analysis.R" "$mode" "$out"
if [[ $mode == run ]]; then
    bash Omics_coloc_SMR/smr_heidi_run.sh --manifest "$out/manifest.tsv" \
        --smr_bin "$SMR_BIN" --thread_num 2 --peqtl_smr 5e-8
    Rscript "$D/analysis.R" summary "$out"
fi
