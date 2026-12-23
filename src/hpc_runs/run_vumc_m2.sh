#!/usr/bin/env bash
# Run on an allocated ACCRE node. See hpc_runs/2026-12-10_vumc_protein.md.
set -euo pipefail
src="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
q="$src/M2_BulkTranscriptomics/02_quantitative_trait_loci"
p="$src/M2_BulkTranscriptomics/03_molecular_association_studies"
cfg="$src/config/config_crc_protein_vumc.yaml"
py="${PYTHON_BIN:-python}"
if [[ -z "${PYTHON_BIN:-}" && -x "$q/.venv/bin/python" ]]; then py="$q/.venv/bin/python"; fi
export PYTHON_BIN="$py"

usage() {
    cat <<'EOF'
bash hpc_runs/run_vumc_m2.sh check [pwas|pqtl|all]             # read-only cohort checks
bash hpc_runs/run_vumc_m2.sh pqtl-prep [--dry-run]             # stages 1-5, dry run checks stage 1
bash hpc_runs/run_vumc_m2.sh pqtl [cis|cis_nominal|cis_permutation|cis_fdr|trans|all] [--chrom N] [--dry-run]
bash hpc_runs/run_vumc_m2.sh pwas-prep [--chrom N]             # check trainer inputs only
bash hpc_runs/run_vumc_m2.sh pwas [--chrom N] [--from 2|3|4] [--to 2|3|4] [--dry-run]
PWAS defaults to models and database (2-3). --chrom limits training to stage 2.
Activate MetaXcan before stage 4. Run cis_fdr once after chromosome-wise cis jobs.
EOF
}
fail() { echo "ERROR: $*" >&2; exit 2; }
cmd="${1:-help}"
if (($#)); then shift; fi
case "$cmd" in
    -h|--help|help) usage; exit 0 ;;
    check) exec "$py" "$src/diag/check_m2.py" --cohort vumc --config "$cfg" "$@" ;;
    pqtl-prep)
        cd "$q"
        if [[ $# == 1 && $1 == --dry-run ]]; then
            exec "$py" 1_prepare_phenotype.py --config "$cfg" --dry-run
        fi
        (($# == 0)) || fail "pqtl-prep accepts only --dry-run"
        for s in 1_prepare_phenotype 2_hidden_factors 3_residualize 4_filter_impute 5_phenotype_bed; do
            "$py" "$s.py" --config "$cfg"
        done
        exit 0 ;;
    pqtl)
        cd "$q"
        mode=cis
        if (($#)) && [[ $1 != -* ]]; then mode=$1; shift; fi
        args=()
        while (($#)); do
            case "$1" in
                --chrom) args+=(--chrom "${2:?missing chromosome}"); shift 2 ;;
                --dry-run)
                    [[ $mode != cis_fdr ]] || fail "cis_fdr writes combined results and has no dry run"
                    args+=(--dry-run); shift ;;
                *) fail "Unknown pqtl argument: $1" ;;
            esac
        done
        exec "$py" 6_qtl_map.py --config "$cfg" --mode "$mode" "${args[@]}" ;;
    pwas-prep)
        # VUMC uses supplied factors. Check inputs without estimating them again.
        if (($#)) && [[ ! ($# == 2 && $1 == --chrom) ]]; then fail "Use pwas-prep [--chrom N]"; fi
        exec bash "$p/run_pwas.sh" "$cfg" --from 2 --to 2 --dry-run "$@" ;;
    pwas)
        cfg="${VUMC_PWAS_CONFIG:-$cfg}"
        exec bash "$p/run_pwas.sh" "$cfg" --from 2 "$@" ;;
    *) usage >&2; exit 2 ;;
esac
