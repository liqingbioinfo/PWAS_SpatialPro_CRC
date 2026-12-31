#!/usr/bin/env bash
# From src/ in an activated environment. Run once for each molecular analysis.
set -eo pipefail
D=GWAS_leadvar_coloc_SMR
analysis=Protein
discovery=meta
start=prepare
config="$D/acat.yaml"
while (( $# )); do
    case "$1" in
        --config) config=${2:?Missing configuration} ;;
        --analysis) analysis=${2:?Missing analysis} ;;
        --discovery) discovery=${2:?Missing mode} ;;
        --start) start=${2:?Missing stage} ;;
        *) echo "Unexpected option $1" >&2; exit 2 ;;
    esac
    shift 2
done
case "$start" in check|lm|prepare|reuse|tensorqtl|coloc|smr|collect|merge|validate) ;; *) exit 2 ;; esac
case "$discovery" in cohort|meta) ;; *) exit 2 ;; esac
# Do not inherit stage-specific paths from old interactive sessions.
unset LEADVAR_OUT_DIR BF_RES_DIR BF_OUT_DIR CS_OUT_DIR CS_SMR_RES CS_LM_CIS CS_LM_TRANS
unset CS_COLOC_CIS CS_COLOC_TRANS CS_PP4_MIN CS_HEIDI_MIN CS_SMR_ALPHA SMR_MANIFEST_PATH_FILE
job=(Rscript "$D/02_leadvar_acat.R" --config "$config" --analysis "$analysis" --discovery "$discovery")
if [[ "$start" == check || "$start" == validate ]]; then
    exec "${job[@]}" --step "$start"
fi
plan=$(mktemp)
trap 'rm -f "$plan"' EXIT
export ACAT_PLAN_FILE="$plan"
case "$start" in
    lm|prepare|reuse) "${job[@]}" --step "$start" ;;
    *) "${job[@]}" --step resume ;;
esac
while IFS= read -r cfg <&3; do
    echo "Discovery=$discovery analysis=$analysis config=$cfg"
    opts=(--config "$cfg" --analysis "$analysis")
    case "$start" in
        lm|prepare|reuse|tensorqtl) bash "$D/run_bf_qtls.sh" "${opts[@]}" ;;
    esac
    case "$start" in
        lm|prepare|reuse|tensorqtl|coloc) Rscript "$D/coloc.R" "${opts[@]}" ;;
    esac
    case "$start" in
        collect) bash "$D/GWAS_leadvar_run_SMR_HEIDI.sh" --collect-only \
              "$(dirname "$cfg")/SMR_HEIDI/SMR_HEIDI.$analysis.cis_and_trans.manifest.tsv" ;;
        merge) ;;
        *) bash "$D/GWAS_leadvar_run_SMR_HEIDI.sh" "${opts[@]}" ;;
    esac
    if [[ "$discovery" == cohort ]]; then
        Rscript "$D/01d_LeadVariants_BF_significant_coloc_smrheidi.R" "${opts[@]}"
    fi
done 3< "$plan"
if [[ "$discovery" == meta ]]; then
    "${job[@]}" --step merge
    if [[ "$start" == reuse ]]; then
        "${job[@]}" --step validate
    fi
fi
