#!/usr/bin/env bash
# Run the QTL tutorial on an HPC login or compute node (Compute Canada-style stack; plink2 on PATH).
#   bash hpc_run.sh toy                      # synthetic end-to-end test, ends with PASS
#   bash hpc_run.sh example [--dry-run]     # QTLs on examples/Example_protein_N107*.csv (config/example_protein.yaml;
#                                            # set its gtf first; genotypes: examples/Example.chr22.*)
#   bash hpc_run.sh run config/my_cohort.yaml [--dry-run]
#                                            # stages 1-5, then cis mapping per chromosome + cis_fdr, on your own data
# "run" needs: genotypes as PLINK 2 files per chromosome, a phenotype matrix, covariates and a GTF or
# positions file, all named in the config (copy config/qtl.example.yaml). Keep real data and results
# outside the repository or in git-ignored folders.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
MODE="${1:-toy}"

if command -v module >/dev/null 2>&1; then
  module load python/3.12.4 arrow       # arrow provides pyarrow; adjust module names for your cluster
fi
[ -d .venv ] || bash setup_env.sh       # builds .venv once
command -v plink2 >/dev/null || { echo "plink2 not on PATH"; exit 1; }
PY="$PWD/.venv/bin/python"

if [ "$MODE" = example ]; then            # same as: run config/example_protein.yaml
  CFG=config/example_protein.yaml
  if grep -Eq '^\s*gtf:\s*/path/to' "$CFG"; then
    echo "Edit $CFG first: set FEATURE_POSITIONS.gtf (hg38 GENCODE GTF)."; exit 1
  fi
  set -- run "$CFG" "${2:-}"; MODE=run
fi

case "$MODE" in
  toy)
    bash tests/run_test.sh "$PWD/work" ;;                       # should end with PASS
  run)
    CFG="${2:?usage: bash hpc_run.sh run config/my_cohort.yaml [--dry-run]}"
    DRY="${3:-}"
    for s in 1_prepare_phenotype 2_hidden_factors 3_residualize 4_filter_impute 5_phenotype_bed; do
      "$PY" "$s.py" --config "$CFG" $DRY
    done
    [ -n "$DRY" ] && { echo "dry run finished; check the sample counts above, then rerun without --dry-run"; exit 0; }
    # cis mapping per chromosome (on a busy cluster, submit these as a SLURM array instead), then one FDR
    for C in $("$PY" -c "import sys,yaml;print(*yaml.safe_load(open(sys.argv[1]))['CHROMS'])" "$CFG"); do
      "$PY" 6_qtl_map.py --config "$CFG" --mode cis --chrom "$C"     # nominal + permutation
    done
    "$PY" 6_qtl_map.py --config "$CFG" --mode cis_fdr ;;
  *) echo "usage: bash hpc_run.sh toy | example [--dry-run] | run CONFIG [--dry-run]"; exit 1 ;;
esac


### Run 2026/12/10, Interactive
# module load python/3.12.4 arrow
# cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src/M2_BulkTranscriptomics/02_quantitative_trait_loci
# rm -rf .venv
# bash setup_env.sh
# .venv/bin/python -c "import pyarrow, tensorqtl; print('ok')"

# CFG=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src/config/qtl_vumc_protein.yaml
# PY=.venv/bin/python
# GT=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/processed/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile

# # stages 1
# .venv/bin/python 1_prepare_phenotype.py --config $CFG

# # stages 2-5
# sbatch 2_hidden_factors.sh
# squeue -u $USER

# for s in 3_residualize 4_filter_impute 5_phenotype_bed; do
  # $PY $s.py --config $CFG || exit 1
# done

# # stage 6: cis per chromosome, then FDR
# for C in $(seq 1 22); do
  # $PY 6_qtl_map.py --config $CFG --mode cis --chrom $C || exit 1
# done
# $PY 6_qtl_map.py --config $CFG --mode cis_fdr


