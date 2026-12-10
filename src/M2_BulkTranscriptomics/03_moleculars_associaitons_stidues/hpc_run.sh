#!/usr/bin/env bash
# One-step PWAS run on an HPC login node, on the outputs of ../02_quantitative_trait_loci.
#   bash hpc_run.sh                       # config/pwas.yaml, stages 1-3 (genotype export, models, model DB)
#   bash hpc_run.sh --from 4              # S-PrediXcan, once the GWAS and MetaXcan are set in the config
#   bash hpc_run.sh --dry-run             # check inputs only
#   CONFIG=config/other.yaml bash hpc_run.sh
# First run: creates the R environment (renv) and, if config/pwas.yaml is missing, copies the template and stops
# so you can set gene_annot_file (and, for stage 4, spredixcan + gwas). plink2 must be on PATH.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
CFG="${CONFIG:-config/pwas.yaml}"

# renv libraries are per R version: use the R that made renv.lock (4.5.0), not the cluster's default `r` module
R_MODULE="${R_MODULE:-r/4.5.0}"
if command -v module >/dev/null 2>&1; then module load "$R_MODULE" 2>/dev/null || echo "NOTE: 'module load $R_MODULE' failed; using the R on PATH"; fi
command -v Rscript >/dev/null || { echo "Rscript not found (module load r)"; exit 1; }
echo "R         : $(Rscript --version 2>&1)"
command -v plink2  >/dev/null || { echo "plink2 not on PATH"; exit 1; }

if [[ ! -f "$CFG" ]]; then
  cp config/pwas.example.yaml "$CFG"
  echo "Created $CFG from the template. Set gene_annot_file in it (stage 4 also: association.spredixcan, gwas), then rerun."
  exit 0
fi
[[ -f renv/activate.R ]] || Rscript setup_renv.R      # one-time: installs packages, writes renv.lock

# default: build the model DB; any option you pass replaces this default
ARGS=("$@"); [[ $# -eq 0 ]] && ARGS=(--to 3)
bash run_pwas.sh "$CFG" "${ARGS[@]}"
