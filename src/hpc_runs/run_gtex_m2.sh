#!/usr/bin/env bash
# Run on an allocated compute node with M2 dependencies activated.
set -euo pipefail
src="$(cd "$(dirname "$0")/.." && pwd)"
cd "$src/M2_BulkTranscriptomics/02_quantitative_trait_loci"
py="${PYTHON_BIN:-python}"
cfg="$src/config/config_crc_protein_gtex.yaml"
stage() { "$py" "$1.py" --config "$cfg" "${@:2}"; }
prepare() {
    stage 1_prepare_phenotype --section "$1"
    stage 2_hidden_factors --section "$1"
}
case "${1:-}" in
    check)
        shift
        exec "$py" "$src/diag/check_m2.py" --cohort gtex --config "$cfg" "$@" ;;
    pqtl-prep)
        prepare PQTL
        stage 3_residualize --section PQTL
        stage 4_filter_impute
        stage 5_phenotype_bed ;;
    pqtl)
        "$py" 6_qtl_map.py --config "$cfg" --mode "${2:-cis}" ;;
    pwas-prep) prepare PWAS_PREP ;;
    pwas)
        cfg="${GTEX_PWAS_CONFIG:-$cfg}"
        shift
        bash "$src/M2_BulkTranscriptomics/03_molecular_association_studies/run_pwas.sh" "$cfg" --from 2 "$@" ;;
    *) echo "Usage: bash hpc_runs/run_gtex_m2.sh check [pwas|pqtl|all] | pqtl-prep | pqtl [cis|trans|all] | pwas-prep | pwas [--chrom 22 --to 2]" >&2; exit 2 ;;
esac
