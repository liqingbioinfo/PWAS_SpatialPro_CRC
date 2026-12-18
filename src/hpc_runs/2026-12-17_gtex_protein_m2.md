# GTEx colon protein analysis on ACCRE with M2

Suggested commands for N107, 2026-12-17. This is a run guide. No cluster jobs were submitted during preparation.

Run the blocks in Bash from the same login session. First sync the current `src/` to ACCRE, including `run_gtex_m2.sh`, the three GTEx M2 YAMLs, and the renamed `03_molecular_association_studies` directory. The two preparation jobs are independent.

| Branch | YAML under `src/config/` | PEER input | Analysis |
| --- | --- | --- | --- |
| pQTL | `qtl_gtex_protein.yaml` | Donor KNN, k=10, before PEER | TensorQTL with imputed abundance and joint covariate adjustment |
| PWAS | `pwas_prep_gtex.yaml` then `pwas_gtex_protein.yaml` | Complete proteins only | Observed residuals, Elastic Net, database, S-PrediXcan |

Both branches retain proteins observed in at least 50% of donors. Each fits 15 PEER factors for 1,000 iterations with age, sex and PC1–PC5. There is no explicit batch column. PWAS has `min_common_samples: 0`. Residual degrees of freedom, variant and cross-validation checks still apply.

## 1. Set paths and check the environment

```bash
ROOT=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC
SRC="$ROOT/src"
Q="$SRC/M2_BulkTranscriptomics/02_quantitative_trait_loci"
P="$SRC/M2_BulkTranscriptomics/03_molecular_association_studies"
DATA="$ROOT/data/02_GTEx_colon_protein/processed"
OUT="$DATA/M2_GTEx"
LOG="$OUT/logs/$(date +%Y%m%d_%H%M%S)"
mkdir -p "$LOG"
cd "$SRC" || exit 1
module load python/3.12.4 arrow
PY="$Q/.venv/bin/python"
if [[ ! -x "$PY" ]]; then
    (cd "$Q" && PYTHON_BIN=python3 bash setup_env.sh)
fi
"$PY" -c 'import yaml, pandas, sklearn, torch, pyarrow, tensorqtl, pgenlib'
(cd "$P" && module load r/4.5.0 && {
    if [[ ! -f renv/activate.R ]]; then Rscript setup_renv.R; fi
    Rscript -e 'library(glmnet); library(data.table); library(dplyr); library(yaml); library(DBI); library(RSQLite)'
})
```

Use the Python and R modules that match your installed environments. The module names and account here follow the repository examples. Adjust memory and wall time to the partition. Stop if a check fails.

The existing N107 CSV and covariates are normally sufficient. Only if the N107 input needs rebuilding, run `"$PY" "$SRC/1b_prepare_gtex.py" --config "$SRC/config/config_crc_protein_gtex.yaml"` on a compute node. That command can rewrite the original GTEx preparation files. Check the source TSV and cohort files first.

```bash
"$PY" - <<'PY'
from pathlib import Path
import os, yaml
def load(name):
    return yaml.safe_load(Path("config", name + ".yaml").read_text())
q, p, m = map(load, ["qtl_gtex_protein", "pwas_prep_gtex", "pwas_gtex_protein"])
w = m["PWAS"]
assert q["PHENOTYPE"]["pre_peer_imputation"] == "knn"
assert p["PHENOTYPE"]["pre_peer_imputation"] == "none"
assert w["model"]["min_common_samples"] == 0
assert Path(w["residuals_file"]) == Path(p["OUTPUT"]["dir"], "3_residuals", p["COHORT"]+".residuals.csv")
files = [q["FEATURE_POSITIONS"]["positions_file"], m["gene_annot_file"],
         w["snp_filter_rsid_file"], w["sample_map"]["file"], w["association"]["spredixcan"]]
for cfg in (q, p):
    files.extend([cfg["PHENOTYPE"]["input_file"], cfg["COVARIATES"]["file"]])
    assert os.access(cfg["HIDDEN_FACTORS"]["peertool"], os.X_OK), "Check peertool"
for c in range(1, 23):
    prefix = q["QTL"]["genotype_perchr"].format(chrom=c)
    files.extend(prefix + ext for ext in (".pgen", ".pvar", ".psam"))
    files.append(w["genotype"]["traw_template"].format(chrom=c))
missing = [x for x in files if not Path(x).is_file() or not Path(x).stat().st_size]
if missing:
    raise SystemExit("Missing or empty files\n" + "\n".join(missing))
print("GTEx inputs present")
PY
```

The SNP allowlist is read from the VUMC genotype directory. No VUMC outputs are written. The GTEx launcher reuses existing ALT `.traw` files. Check existing `$OUT` subdirectories before submitting. Repeated runs reuse output names, and S-PrediXcan skips existing results. Use a fresh set of consistent YAML output and input paths for a separate analysis.

## 2. Define the Slurm job helper

This block writes one job script into the timestamped log folder. Run it once per submission session. Each task receives one CPU. The array limit of four concurrent tasks is adjustable.

```bash
cat > "$LOG/gtex.sbatch" <<'JOB'
#!/bin/bash -l
set -eo pipefail
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src
Q="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci"
P="$PWD/M2_BulkTranscriptomics/03_molecular_association_studies"
CFG="$PWD/config/qtl_gtex_protein.yaml"
MODEL="$PWD/config/pwas_gtex_protein.yaml"
module load python/3.12.4 arrow
export PYTHON_BIN="$Q/.venv/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
case "$1" in
  pqtl-prep|pwas-prep) bash run_gtex_m2.sh "$1" ;;
  cis|trans)
    "$PYTHON_BIN" "$Q/6_qtl_map.py" --config "$CFG" --mode "$1" --chrom "${SLURM_ARRAY_TASK_ID:?}" ;;
  fdr) "$PYTHON_BIN" "$Q/6_qtl_map.py" --config "$CFG" --mode cis_fdr ;;
  pilot|models|db)
    module load r/4.5.0
    if [[ "$1" == db ]]; then
        bash "$P/run_pwas.sh" "$MODEL" --from 3 --to 3
    else
        c=22
        if [[ "$1" == models ]]; then c="${SLURM_ARRAY_TASK_ID:?}"; fi
        bash run_gtex_m2.sh pwas --chrom "$c" --to 2
    fi ;;
  *) exit 2 ;;
esac
JOB

submit_gtex() {
    local task="$1" id
    shift
    id=$(sbatch --parsable --chdir="$SRC" --account=l2_bioinfo1 --job-name="gt_$task" \
        --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=40G --time=3-00:00:00 \
        --output="$LOG/%x-%A_%a.log" "$@" "$LOG/gtex.sbatch" "$task") || return 1
    printf '%s\n' "${id%%;*}"
}
```

## 3. Prepare both branches

```bash
QPRE=$(submit_gtex pqtl-prep)
PPRE=$(submit_gtex pwas-prep)
echo "pQTL prep $QPRE   PWAS prep $PPRE   logs $LOG"
squeue -u "$USER"
```

Check `sacct -j "$QPRE,$PPRE" --format=JobID,State,ExitCode,Elapsed,MaxRSS` and the two logs before continuing. Expect 107 donors and 6,505 retained proteins. The local N107 matrix had 44,707 missing cells after filtering. KNN fills these for pQTL only. Expect 6,505 pQTL PEER input rows, 6,296 autosomal BED rows and 4,129 PWAS PEER input rows. The PWAS residual file can contain gaps. Confirm the PEER logs report 15 factors in each branch.

## 4. Map pQTLs

```bash
CIS=$(submit_gtex cis --array=1-22%4 --dependency="afterok:$QPRE") &&
FDR=$(submit_gtex fdr --dependency="afterok:$CIS") &&
echo "cis array $CIS   combined FDR $FDR"
```

Each task computes nominal pairs and 10,000 cis permutations within 1 Mb. Combine all chromosomes once for FDR. Check `$OUT/pqtl_knn10/6_qtl/GTEx_N107_knn10.cis_qtl.txt.gz` for `qval` or the fallback `pval_beta_bh` and record which was used. For optional trans mapping run `TRANS=$(submit_gtex trans --array=1-22%4 --dependency="afterok:$QPRE")`.

## 5. Train PWAS models and build the database

```bash
PILOT=$(submit_gtex pilot --dependency="afterok:$PPRE")
echo "Chromosome 22 pilot $PILOT"
```

Inspect the pilot log and `$OUT/pwas_models/GTEx_N107_observed_CRC180K_chr22_model_summaries.txt`. Compare the matched donors, SNP alleles, weights and prediction metrics with the previous run for shared proteins. If the pilot is usable, retain its chromosome 22 files and run chromosomes 1–21 with the same settings.

```bash
MODELS=$(submit_gtex models --array=1-21%4 --dependency="afterok:$PILOT")
echo "Model array $MODELS"
```

After every array task completes successfully, check all chromosome files before aggregation. The database builder can skip missing files. Investigate header-only files before proceeding.

```bash
PREFIX="$OUT/pwas_models/GTEx_N107_observed_CRC180K"
check_gtex_models() {
    local c part f
    for c in {1..22}; do
        for part in model_summaries weights covariances; do
            f="${PREFIX}_chr${c}_${part}.txt"
            [[ -s "$f" ]] || { echo "Missing or empty $f" >&2; return 1; }
            if [[ $(head -n 2 "$f" | wc -l) -lt 2 ]]; then
                echo "Check header-only file $f" >&2
                return 1
            fi
        done
    done
}
check_gtex_models && DB=$(submit_gtex db --dependency="afterok:$MODELS") && echo "Database $DB"
```

## 6. Run S-PrediXcan

After the database job succeeds, use an allocated compute shell with the MetaXcan Python environment activated. The YAML selects `python` for S-PrediXcan. `PYTHON_BIN` below reads YAML using the M2 environment. Recreate the path variables from section 1 if you changed shells.

```bash
cd "$SRC" || exit 1
export PYTHON_BIN="$Q/.venv/bin/python"
PREFIX="$OUT/pwas_models/GTEx_N107_observed_CRC180K"
test -s "$PREFIX.db" &&
gzip -t "${PREFIX}_cov.txt.gz" &&
python /data/l2_bioinfo1/liq17/biosoft/MetaXcan/software/SPrediXcan.py --help >/dev/null &&
bash "$P/run_pwas.sh" "$SRC/config/pwas_gtex_protein.yaml" --from 4 --to 4
```

Check both `EUR` and `Multi` CSVs in `$OUT/pwas_models/SPrediXcan_PWAS_association/`. Record job IDs and software versions alongside the logs. For a retry, rerun only the failed stage or chromosome and resubmit any dependent jobs that Slurm cancelled or left pending. Dependencies refer to current job IDs. Slurm can forget completed jobs before you submit a later step. Once you have verified successful completion and outputs, omit any expired dependency.
