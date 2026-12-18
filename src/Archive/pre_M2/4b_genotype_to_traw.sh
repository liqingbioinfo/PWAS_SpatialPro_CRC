#!/bin/bash
#SBATCH --job-name=pwas_traw
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=16G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=1-00:00:00
#SBATCH --account=l2_bioinfo1

set -euo pipefail

# ==============================================================================
# 4b_genotype_to_traw.sh -- child module of stage 4: export per-chromosome
# PLINK .traw dosage matrices for 4_pwas_models.R.
#
# GENOTYPE.plink_prefix in the cohort YAML points at a pgen/bed set (GTEx) or at
# .traw files that already exist (VUMC). This script fills the gap: for each
# chromosome it writes PWAS.genotype.traw_template, skipping any that is already
# present. Nothing is recomputed and no filtering is applied here -- MAF and
# missingness are handled in stage 4 so the thresholds live in one place.
#
# Usage
#   bash   4b_genotype_to_traw.sh --config config/config_crc_protein_gtex.yaml
#   sbatch 4b_genotype_to_traw.sh --config $CFG --chrom 7
#   bash   4b_genotype_to_traw.sh --config $CFG --force
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE=""
ONE_CHROM=""
FORCE="false"
PYTHON_BIN="${PYTHON_BIN:-python}"
PLINK2="${PLINK2:-plink2}"

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --config) CONFIG_FILE="$2"; shift 2 ;;
        --chrom)  ONE_CHROM="$2";   shift 2 ;;
        --force)  FORCE="true";     shift ;;
        -h|--help) sed -n '14,30p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "unknown argument: $1" >&2; exit 1 ;;
    esac
done

if [[ -z "${CONFIG_FILE}" ]]; then
    mapfile -t hits < <(ls "${SCRIPT_DIR}"/../*/config/config_crc_protein_*.yaml 2>/dev/null || true)
    if [[ "${#hits[@]}" -ne 1 ]]; then
        echo "ERROR: pass the cohort config with --config PATH" >&2
        exit 1
    fi
    CONFIG_FILE="${hits[0]}"
fi
[[ -f "${CONFIG_FILE}" ]] || { echo "ERROR: config not found: ${CONFIG_FILE}" >&2; exit 1; }

CFG_SH="$("${PYTHON_BIN}" - "${CONFIG_FILE}" <<'PY'
import os
import shlex
import sys

import yaml

cfg = yaml.safe_load(open(sys.argv[1]))
P = cfg.get("LEGACY_PWAS_TF51", cfg).get("PWAS") or sys.exit("ERROR: the cohort config has no PWAS block")
G = P.get("genotype") or {}
remap = cfg.get("PATH_REMAP") or {}


def rp(path):
    if not path or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


traw = G.get("traw_template") or sys.exit("ERROR: PWAS.genotype.traw_template is required")
src = G.get("plink_prefix") or (cfg.get("GENOTYPE") or {}).get("plink_prefix")
if not src:
    sys.exit("ERROR: PWAS.genotype.plink_prefix / GENOTYPE.plink_prefix is required")

chroms = P.get("chromosomes") or cfg.get("CHROMS") or list(range(1, 23))

print("TRAW_TEMPLATE={}".format(shlex.quote(rp(traw))))
print("PLINK_PREFIX_TEMPLATE={}".format(shlex.quote(rp(src))))
print("CHROMS=({})".format(" ".join(str(c) for c in chroms)))
PY
)"
eval "${CFG_SH}"

if [[ -n "${ONE_CHROM}" ]]; then
    CHROMS=("${ONE_CHROM}")
fi

echo "=============================================================================="
echo "PLINK -> .traw export (stage 4b)"
echo "=============================================================================="
echo "Config        : ${CONFIG_FILE}"
echo "Source prefix : ${PLINK_PREFIX_TEMPLATE}"
echo "Target .traw  : ${TRAW_TEMPLATE}"
echo "Chromosomes   : ${CHROMS[*]}"
echo "plink2        : $(command -v "${PLINK2}" || echo 'NOT FOUND')"
echo "=============================================================================="

command -v "${PLINK2}" >/dev/null || {
    echo "ERROR: plink2 not on PATH; set PLINK2=/path/to/plink2" >&2
    exit 1
}

n_done=0; n_skip=0

for chrom in "${CHROMS[@]}"; do
    src_prefix="${PLINK_PREFIX_TEMPLATE//\{chrom\}/${chrom}}"
    out_traw="${TRAW_TEMPLATE//\{chrom\}/${chrom}}"

    if [[ -s "${out_traw}" && "${FORCE}" != "true" ]]; then
        echo "chr${chrom}: .traw present, skipping -> ${out_traw}"
        n_skip=$((n_skip + 1)); continue
    fi

    # The source prefix may already BE the .traw (VUMC) or carry one.
    if [[ "${src_prefix}" == *.traw && -s "${src_prefix}" ]]; then
        echo "chr${chrom}: source is already .traw -> ${src_prefix}"
        n_skip=$((n_skip + 1)); continue
    fi

    if [[ -s "${src_prefix}.pgen" ]]; then
        input_flag=(--pfile "${src_prefix}")
    elif [[ -s "${src_prefix}.bed" ]]; then
        input_flag=(--bfile "${src_prefix}")
    else
        echo "ERROR: chr${chrom}: no .pgen or .bed found at ${src_prefix}" >&2
        exit 1
    fi

    mkdir -p "$(dirname "${out_traw}")"
    out_base="${out_traw%.traw}"

    echo "chr${chrom}: exporting ${input_flag[1]} -> ${out_traw}"
    "${PLINK2}" "${input_flag[@]}" \
        --export A-transpose \
        --out "${out_base}"

    [[ -s "${out_traw}" ]] || { echo "ERROR: chr${chrom}: export produced no ${out_traw}" >&2; exit 1; }
    n_done=$((n_done + 1))
done

echo
echo "exported : ${n_done}"
echo "skipped  : ${n_skip}"
