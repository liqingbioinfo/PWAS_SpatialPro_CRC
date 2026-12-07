#!/bin/bash
#SBATCH --job-name=pwas_asso_meta
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=1-00:00:00
#SBATCH --account=l2_bioinfo1

set -euo pipefail

# ==============================================================================
# sbatch_pwas_asso_meta.sh -- run stage 6 (SPrediXcan association) for every
# cohort, then stage 7 (Cauchy cross-cohort meta) over all of them.
#
# The two stages need DIFFERENT conda environments -- stage 6 runs MetaXcan
# under python, stage 7 runs R -- so this wrapper activates each in turn rather
# than assuming one env serves both.
#
# Usage
#   sbatch sbatch_pwas_asso_meta.sh \
#       ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml \
#       ../02_GTEx_colon_protein/config/config_crc_protein_gtex.yaml
#
#   # pick the meta output directory (default below)
#   sbatch sbatch_pwas_asso_meta.sh CFG1 CFG2 --output-dir /path/to/meta
#
#   # stage 6 already done for every cohort -> only the meta
#   sbatch sbatch_pwas_asso_meta.sh CFG1 CFG2 --only-meta
#
#   # association only, no meta (e.g. while one cohort is still missing)
#   sbatch sbatch_pwas_asso_meta.sh CFG1 CFG2 --skip-meta
#
# Environments (override by exporting before submitting):
#   PWAS_ASSO_ENV=spredixcan    conda env carrying MetaXcan/SPrediXcan.py
#   PWAS_R_ENV=twasguo          conda env carrying R with data.table/dplyr/yaml
#                               (and ideally the ACAT package)
#
# Stage 6 honours association.skip_existing, so a cohort whose .PWAS.csv is
# already written is skipped rather than recomputed -- re-submitting after a
# partial failure is safe.
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PWAS_ASSO_ENV="${PWAS_ASSO_ENV:-spredixcan}"
PWAS_R_ENV="${PWAS_R_ENV:-twasguo}"
META_OUT_DEFAULT="/data/l2_bioinfo1/liq17/CRC_proteins_2026/pwas_cross_cohort_meta"

CONFIGS=()
META_OUT=""
ONLY_META="false"
SKIP_META="false"
GWAS_COHORT=""

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --output-dir)  META_OUT="$2";    shift 2 ;;
        --gwas-cohort) GWAS_COHORT="$2"; shift 2 ;;
        --only-meta)   ONLY_META="true"; shift ;;
        --skip-meta)   SKIP_META="true"; shift ;;
        -h|--help)     sed -n '16,40p' "${BASH_SOURCE[0]}"; exit 0 ;;
        -*)            echo "ERROR: unknown option: $1" >&2; exit 1 ;;
        *)             CONFIGS+=("$1"); shift ;;
    esac
done

if [[ "${#CONFIGS[@]}" -lt 1 ]]; then
    echo "ERROR: pass at least one cohort config (two for the meta)." >&2
    echo "       sbatch $(basename "${BASH_SOURCE[0]}") CFG_VUMC CFG_GTEX" >&2
    exit 1
fi

for cfg in "${CONFIGS[@]}"; do
    if [[ ! -f "${cfg}" ]]; then
        echo "ERROR: config not found: ${cfg}" >&2
        exit 1
    fi
done

META_OUT="${META_OUT:-${META_OUT_DEFAULT}}"

# ------------------------------------------------------------------------------
# conda activation. `conda activate` is a shell function, so the hook has to be
# sourced first in a non-interactive job.
# ------------------------------------------------------------------------------
activate_env() {
    local env_name="$1"
    if ! command -v conda >/dev/null 2>&1; then
        echo "ERROR: conda is not on PATH; load the module or export PATH first." >&2
        exit 1
    fi
    # conda's activation scripts reference unset variables (PS1 and friends),
    # which `set -u` turns into a fatal error in a batch job -- relax it for the
    # activation only.
    set +u
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "${env_name}"
    set -u
    echo "conda env     : ${CONDA_DEFAULT_ENV:-${env_name}}"
}

echo "=============================================================================="
echo "PWAS association + cross-cohort meta"
echo "=============================================================================="
echo "Configs       : ${CONFIGS[*]}"
echo "Meta output   : ${META_OUT}"
echo "Association env: ${PWAS_ASSO_ENV}"
echo "R env         : ${PWAS_R_ENV}"
echo "Only meta     : ${ONLY_META}"
echo "Skip meta     : ${SKIP_META}"
echo "Started       : $(date)"
echo "=============================================================================="

# ------------------------------------------------------------------------------
# Stage 6 -- one SPrediXcan run per cohort, over every GWAS cohort in its config
# ------------------------------------------------------------------------------
if [[ "${ONLY_META}" != "true" ]]; then
    activate_env "${PWAS_ASSO_ENV}"
    python -c "import pandas, sys; print('pandas        :', pandas.__version__)"
    # MetaXcan calls pandas.to_numeric(errors='ignore'), which pandas 3.0 removed.
    # Fail early with a clear message instead of "Unexpected error" 20 minutes in.
    python - <<'PY'
import sys
import pandas
major = int(pandas.__version__.split(".")[0])
if major >= 3:
    sys.exit(
        f"ERROR: pandas {pandas.__version__} is too new for this MetaXcan checkout "
        "(errors='ignore' was removed from pandas.to_numeric in 3.0, which makes "
        "SPrediXcan die with 'Unexpected error: invalid error value specified').\n"
        "Fix: conda install -n $CONDA_DEFAULT_ENV 'pandas<3'  -- or update MetaXcan."
    )
PY

    for cfg in "${CONFIGS[@]}"; do
        echo
        echo "---- stage 6: $(basename "${cfg}") ----"
        asso_args=(--config "${cfg}")
        if [[ -n "${GWAS_COHORT}" ]]; then
            asso_args+=(--cohort "${GWAS_COHORT}")
        fi
        bash "${SCRIPT_DIR}/6_spredixcan_pwas.sh" "${asso_args[@]}"
    done
    conda deactivate || true
fi

# ------------------------------------------------------------------------------
# Stage 7 -- Cauchy meta across cohorts, one GWAS ancestry at a time
# ------------------------------------------------------------------------------
if [[ "${SKIP_META}" == "true" ]]; then
    echo
    echo "--skip-meta: stopping after the association step."
    echo "Finished      : $(date)"
    exit 0
fi

if [[ "${#CONFIGS[@]}" -lt 2 ]]; then
    echo
    echo "Only one config given, so there is nothing to meta-analyse; stopping after stage 6." >&2
    echo "Finished      : $(date)"
    exit 0
fi

echo
echo "---- stage 7: cross-cohort Cauchy meta ----"
activate_env "${PWAS_R_ENV}"
Rscript -e 'cat("ACAT package  :", if (requireNamespace("ACAT", quietly = TRUE)) "installed" else "NOT installed (internal fallback will be used)", "\n")'

meta_args=()
for cfg in "${CONFIGS[@]}"; do
    meta_args+=(--config "${cfg}")
done
meta_args+=(--output-dir "${META_OUT}")
if [[ -n "${GWAS_COHORT}" ]]; then
    meta_args+=(--gwas-cohort "${GWAS_COHORT}")
fi

Rscript "${SCRIPT_DIR}/7_pwas_cross_cohort_meta.R" "${meta_args[@]}"

echo
echo "=============================================================================="
echo "Done. Meta output in ${META_OUT}"
echo "Finished      : $(date)"
echo "=============================================================================="
