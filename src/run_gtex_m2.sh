#!/usr/bin/env bash
# Run on an allocated compute node with M2 dependencies activated.
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
cd "$src/M2_BulkTranscriptomics/02_quantitative_trait_loci"
py="${PYTHON_BIN:-python}"
q="$src/config/qtl_gtex_protein.yaml"
p="$src/config/pwas_prep_gtex.yaml"
model="$src/config/pwas_gtex_protein.yaml"
stage() { "$py" "$1.py" --config "$2"; }
prepare() {
    stage 1_prepare_phenotype "$1"
    stage 2_hidden_factors "$1"
    stage 3_residualize "$1"
}
case "${1:-}" in
    pqtl-prep)
        prepare "$q"
        stage 4_filter_impute "$q"
        stage 5_phenotype_bed "$q" ;;
    pqtl)
        "$py" 6_qtl_map.py --config "$q" --mode "${2:-cis}" ;;
    pwas-prep) prepare "$p" ;;
    pwas)
        shift
        bash "$src/M2_BulkTranscriptomics/03_molecular_association_studies/run_pwas.sh" "$model" --from 2 "$@" ;;
    *) echo "Usage: bash run_gtex_m2.sh pqtl-prep | pqtl [cis|trans|all] | pwas-prep | pwas [--chrom 22 --to 2]" >&2; exit 2 ;;
esac
