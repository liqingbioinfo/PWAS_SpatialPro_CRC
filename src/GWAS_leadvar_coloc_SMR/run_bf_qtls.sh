#!/usr/bin/env bash
# From src/, after 01b:
# bash GWAS_leadvar_coloc_SMR/run_bf_qtls.sh --config config/config_crc_protein_vumc.yaml --analysis Protein
set -euo pipefail
dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
rscript=${RSCRIPT_BIN:-Rscript}
"$rscript" "$dir/01c_LeadVariants_BF_significant_tensorqtls.R" "$@"
exec "$rscript" "$dir/run_tensorqtl.R" "$@"
