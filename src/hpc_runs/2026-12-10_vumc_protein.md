# VUMC colon proteins on ACCRE · M2

From `src`, use `bash hpc_runs/run_m2.sh vumc <action>` on a compute node.
For a new model build, use `sbatch hpc_runs/sbatch_m2.sh vumc rebuild`.
The cohort argument replaces the former cohort-specific filenames.
See the [script guide](PWAS_final.md#hpc-scripts) for the full command list.

## Final PWAS results · Slurm 15496202

**Use these two files for downstream work.** The association step is complete.
For the 47 PWAS proteins, start at **C1**. Submit the array once for both cohorts. For the
cross-cohort analysis, see [final inputs and file retention](PWAS_final.md).
Sections B1–B4 document how to reproduce the models. Skip them for routine follow-up.

| Release | Final S-PrediXcan CSV | Proteins |
| --- | --- | ---: |
| EUR | [VUMC_N323_EUR180K_addCovPEER1_noinv.EUR.PWAS.csv](../../data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_15496202/pwas_models_covar/SPrediXcan_PWAS_association/VUMC_N323_EUR180K_addCovPEER1_noinv.EUR.PWAS.csv) | 2,021 |
| Multi | [VUMC_N323_EUR180K_addCovPEER1_noinv.Multi.PWAS.csv](../../data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_15496202/pwas_models_covar/SPrediXcan_PWAS_association/VUMC_N323_EUR180K_addCovPEER1_noinv.Multi.PWAS.csv) | 2,021 |

The [cohort YAML](../config/config_crc_protein_vumc.yaml) selects these files through
`PWAS.association.result_files`. The model directory on ACCRE is

```text
/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_15496202/pwas_models_covar
```

| Training setting | VUMC |
| --- | --- |
| Input | Observed protein values, 323 donors. Retained models used 163–323 donors per protein |
| Adjustment | All numeric columns from the supplied covariate and PEER files, matched by donor ID. Fit OLS on observed donors without inverse normalization |
| Trainer | `2_xwas_models_covar.R`, autosomes 1–22, hg38 |
| SNPs | EUR180K rsID filter, ±1 Mb around TSS, MAF ≥0.05, at least 2 usable cis SNPs |
| Elastic Net | α = 0.5, 10-fold cross-validation repeated 3 times, seed 202612 |
| Eligibility | No extra donor cutoff. Residual degrees of freedom > 0 |
| Retention | Finite correlation and `R2_global > 0.01` |
| Association | CRC EUR and Multi separately. Match RSID, effect A1, other A2, BETA and P |
| Verification | 35 EUR and 38 Multi hits at P < 0.05 / 2021 per release. This is a check, not a filter on the CSV |

Use the [shared runner](./run_m2.sh) from `src` with the
[cohort YAML](../config/config_crc_protein_vumc.yaml). Choose either branch.
For a new model fit with the supplied PEER file, go from the environment checks to B1.

| Decision | pQTL mapping | PWAS model building |
| --- | --- | --- |
| Starting matrix | Imputed protein BED with genotype IDs | Observed median-normalized log2 CSV with protein sample IDs |
| Missing proteins | Complete adjusted values required for the BED | Each protein uses its own observed donors |
| Covariates | SexEncoded, AgeImputedMedian, PC1–PC5 | Numeric columns of the supplied covariate and PEER files |
| PEER | Estimate on complete features in M2/02 | Read existing factors from `PWAS.peer_file` |
| Adjustment | Regress, inverse-normalize residuals, then map | Regress once in `2_xwas_models_covar.R`, with no INT |
| Genotype | Per-chromosome PLINK 2 files | Existing per-chromosome `.GT.traw` exports |
| Main output | `processed/protein/qtl_02` | Final run `M2_VUMC/run_records/slurm_15496202/pwas_models_covar` |

**December 10 record.** The stage-2 dry run reported 8,766 complete features,
323 samples and seven covariates. The earlier notes listed 60 PEER factors and
mentioned an older 30-factor run. With `PQTL.HIDDEN_FACTORS.n_factors: null`,
the current [PEER code](../M2_BulkTranscriptomics/02_quantitative_trait_loci/peer_func.py)
selects **45** for 323 samples. Check the actual run log for historical comparisons.
The archived note did not confirm the final number of cis hits or tested proteins.
Trans mapping was not run. The PWAS factor count comes from its own input file.

## Step 1. Load modules and record the run

Use an allocated ACCRE compute shell. Run this block from a fresh Bash session. Stop on any failed check. Use the same modules for a repeat run, including the exact Arrow version.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
module load python/3.12.4 arrow/25.0.0
export PYTHONNOUSERSITE=1
Q="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci"
P="$PWD/M2_BulkTranscriptomics/03_molecular_association_studies"
export PYTHON_BIN="$Q/.venv/bin/python"
OUT="$PWD/../data/01_VUMC_colon_protein/M2_VUMC"
RUN="$OUT/run_records/$(date -u +%Y%m%dT%H%M%SZ)_${SLURM_JOB_ID:-shell}"
ROOT="$PWD/../data/01_VUMC_colon_protein"
CFG="$PWD/config/config_crc_protein_vumc.yaml"
QT="$ROOT/processed/protein/qtl_02"
ID=annot_file_imputation_result_MedianNorm_Log2_323
MODELS="$RUN/pwas_models_covar"
PREFIX=VUMC_N323_EUR180K_addCovPEER1_noinv
mkdir -p "$RUN"
echo "$RUN"
module list > "$RUN/modules-m2.txt" 2>&1
cat "$RUN/modules-m2.txt"
cp "$Q/requirements.cluster.lock" "$RUN/"
cp config/config_crc_protein_vumc.yaml "$RUN/"
tar -czf "$RUN/code.tar.gz" hpc_runs/run_m2.sh hpc_runs/sbatch_m2.sh hpc_runs/rebuild_config.py diag/check_m2.py config/config_crc_protein_vumc.yaml \
    M2_BulkTranscriptomics/02_*/*.py M2_BulkTranscriptomics/03_*/{*.R,*.sh}
```

## Step 2. Verify the M2 environment

The [cluster package list](../M2_BulkTranscriptomics/02_quantitative_trait_loci/requirements.cluster.lock) gives the following **reference versions**. Several builds carry a `+computecanada` suffix. Use the files in `$RUN` to identify the actual versions.

| Component | Cluster reference |
| --- | --- |
| Python and Arrow modules | Python 3.12.4, Arrow 25.0.0 |
| Protein processing and KNN | NumPy 2.5.3, pandas 2.3.3, SciPy 1.18.1, scikit-learn 1.8.0, PyYAML 6.0.3 |
| QTL mapping | tensorQTL 1.0.10, PyTorch 2.14.1, pgenlib 0.95.2, pandas-plink-ng 2.3.3, statsmodels 0.14.6 |
| PWAS | R 4.5.0, renv 1.2.3. See B2 for package versions. |

<details>
<summary>First setup only, if the M2 virtual environment is missing</summary>

The cluster lock points to a temporary PyArrow build path. Load Arrow by module and install the other recorded builds from the cluster wheelhouse. If the module or a pinned wheel is unavailable, check `module spider arrow` and the cluster wheelhouse before changing versions. The generic flex installer can select newer versions and rewrite the cluster lock.

```bash
if [[ ! -x "$PYTHON_BIN" ]]; then
    python3 -m venv "$Q/.venv" &&
    grep -vi '^pyarrow ' "$Q/requirements.cluster.lock" > "$RUN/cluster-pins.txt" &&
    "$PYTHON_BIN" -m pip install -r "$RUN/cluster-pins.txt"
fi
```

</details>

```bash
set -eo pipefail
"$PYTHON_BIN" - <<'PY' | tee "$RUN/python-m2.txt"
import sys, pandas, torch, pyarrow, sklearn, tensorqtl, pgenlib, yaml
print(sys.executable, sys.version)
print("pandas", pandas.__version__, pandas.__file__)
print("Arrow", pyarrow.__version__, "CUDA available", torch.cuda.is_available())
assert sys.version_info[:3] == (3, 12, 4), "Check the M2 venv and module"
PY
"$PYTHON_BIN" -m pip check
"$PYTHON_BIN" -m pip freeze --all > "$RUN/python-m2.freeze"
sha256sum /data/l2_bioinfo1/liq17/biosoft/bin/peertool > "$RUN/peertool.sha256"
```

Keep the same shell and working directory. Record input releases or checksums with
the logs. Archive previous files before rerunning a stage. The run directory stores
provenance only. It does not isolate analytical outputs. The pQTL BED is also
written to the fixed `PQTL.OUTPUT.bed_file` path. PWAS can run with Python and
PyYAML plus the R environment if you skip the pQTL-specific dependencies and
peertool checks. Set `PYTHON_BIN` to the absolute Python executable in either case.

## Verify prepared data without rerunning the analysis

From `src` use `bash hpc_runs/run_m2.sh vumc check pwas` to inspect the archive inputs
and `bash hpc_runs/run_m2.sh vumc check pqtl` after mapping to check the design, BED,
and combined cis results. Run either branch independently. The [checker](../diag/check_m2.py)
only reads files. Use `pwas-prep` below for the chromosome-specific input checks.

The local observed CSV has 9,123 proteins, 5,335 complete, and 158,288 missing
measurements across 323 donors. All 323 donor columns matched the local ID map.
These are counts before gene mapping and model filters. The complete subset is
a reference for PEER preparation. Train on the observed CSV with gaps intact.
The local imputed BED has 8,766 complete autosomal features and 323 donors.
The two BEDs have matching coordinates. For each donor, the imputed BED shifts the observed values by a constant (offsets range from -0.1584 to +0.2620). Use the original observed CSV for PWAS.

## A. pQTL mapping

### Step A1. Check samples, estimate factors and build the BED

```bash
bash hpc_runs/run_m2.sh vumc pqtl-prep --dry-run
bash hpc_runs/run_m2.sh vumc pqtl-prep 2>&1 | tee "$RUN/pqtl-prep.log"
```

The dry run checks the stage-1 inputs only. The full command runs M2/02 stages 1–5.

1. Read `annot_file_imputation_result_MedianNorm_Log2_323.csv.bed.gz` and
   `src/metadata/covariates323_genoIDs.csv`. Match on `GenotypeIDInVCF` and
   confirm all 323 donors overlap the genotype samples. Investigate any missing
   `.psam` warning. No additional normalization is applied at input.
2. Fit PEER with up to 1,000 iterations. Check the number of complete proteins,
   known covariates and factors. Record convergence and the actual factor count.
3. Adjust the full matrix. Require more than 30 residual degrees of freedom and
   inverse-normalize the residuals.
4. Keep proteins with no remaining gaps. Although the method is set to median,
   `max_missing: 0` excludes incomplete proteins before filling.
5. Use the input BED coordinates. Inspect feature placement and the final BED.
   TensorQTL receives adjusted residuals without a second covariate adjustment.

```bash
head -n 3 "$QT/4_filter_impute/$ID.missingness_report.tsv"
head -n 3 "$QT/5_bed/$ID.feature_positions.tsv"
gzip -cd "$QT/5_bed/$ID.phenotype.bed.gz" | awk -F '\t' 'NR==1 {print NF-4, "donors"} END {print NR-1, "proteins"}'
```

### Step A2. Map cis-pQTLs and control FDR

The expected PLINK prefix ends in `dosage_pfile/CRC_Pro_v2_E323.chr{chrom}`.
The December record found these files already split. Keep the configured paths.
For a complete analysis in one job, run the first two commands below.

```bash
bash hpc_runs/run_m2.sh vumc pqtl cis --dry-run
bash hpc_runs/run_m2.sh vumc pqtl cis 2>&1 | tee "$RUN/pqtl-cis.log"
```

Alternatively, use the following chromosome-wise route to reproduce the original
file layout. PWAS coloc and SMR use the nominal cis pairs in per-chromosome
Parquet files configured under PWAS.mol_coloc_smr.mol_cis_qtls. The gzipped
permutation summaries are for FDR. Do not combine partial runs.

```bash
for c in $(seq 1 22); do
    bash hpc_runs/run_m2.sh vumc pqtl cis --chrom "$c" 2>&1 | tee "$RUN/cis-chr$c.log" || exit 1
done
bash hpc_runs/run_m2.sh vumc pqtl cis_fdr 2>&1 | tee "$RUN/cis-fdr.log"
```

Both routes use a 1 Mb window, MAF ≥ 0.01, 10,000 permutations and seed
20250209. Assess FDR across all chromosomes at 0.05. Record whether the run
used R qvalue via rpy2 or Benjamini–Hochberg on beta-adjusted p-values.

```bash
"$PYTHON_BIN" - "$QT/6_qtl/$ID.cis_qtl.txt.gz" <<'PY' | tee "$RUN/cis-counts.txt"
import sys, pandas as pd
t = pd.read_csv(sys.argv[1], sep="\t")
key = "qval" if "qval" in t else "pval_beta_bh"
print(len(t), "rows,", t[key].notna().sum(), "with", key, "and", (t[key] <= .05).sum(), "at FDR <= 0.05")
PY
```

### Step A3. Optional trans mapping

```bash
bash hpc_runs/run_m2.sh vumc pqtl trans 2>&1 | tee "$RUN/pqtl-trans.log"
```

Check `6_qtl/*.trans_qtl_pairs.*.parquet`. The configured nominal threshold is
1e-5, MAF ≥ 0.05, batch size 20,000 and cis exclusion window 5 Mb.

## B. PWAS model training and association

### Step B1. Verify observed proteins and existing PEER factors

Use the original `TWAS_modelbuilding_202502_addCovPEER1_noinv.R` inputs under
`/data/l2_bioinfo1/liq17/CRC_proteins_2026/Archive_202609/01_VUMC_colon_protein/`.
The YAML overrides the shared paths for PWAS only. The chromosome-specific
`PWAS.genotype.traw_template`, EUR180K annotation and both mapping files also
use this archive. GENCODE v26 retains the external reference path.

Use `PWAS.phenotype_file` (`annot_file_MedianNorm_Log2_323.csv`),
`PWAS.covariates_file` (`covariates323.csv`) and `PWAS.peer_file`
(`annot_file_MedianNorm_Log2_323.PEERFactors.csv`). The latter two tables
have donors in rows and IDs in column one. Null column selectors use every
remaining column, which must be numeric. Inspect the headers before training.

```bash
"$PYTHON_BIN" - "$CFG" <<'PY' | tee "$RUN/pwas-inputs.txt"
import csv, sys, yaml
with open(sys.argv[1]) as f:
    config = yaml.safe_load(f)
p = config["PWAS"]
for path in (p["covariates_file"], p["peer_file"]):
    with open(path, newline="") as f:
        rows = csv.reader(f)
        header = next(rows)
        ids = [r[0] for r in rows]
    assert len(ids) == len(set(ids)) == 323 and all(ids), path
    print(path, len(ids), "donors,", len(header)-1, "terms", header[1:])
PY
```

VUMC `pwas-prep` checks the trainer inputs. It never estimates factors or
creates a residual matrix. If the factor file is missing, recover the matching
observed-protein factors and verify their provenance before continuing.
The imputed pQTL design belongs to branch A.

### Step B2. Test chromosome 22

Load R for training. The [M2/03 lockfile](../M2_BulkTranscriptomics/03_molecular_association_studies/renv.lock) only pins `renv`. The separate [project lockfile](../renv.lock) records glmnet 5.2, Matrix 1.7-3, data.table 1.18.6.1, dplyr 1.2.1, yaml 2.3.12, DBI 1.3.0 and RSQLite 3.53.3. These are reference versions, not evidence of what ran on ACCRE.

<details>
<summary>First R setup only, for a fresh M2/03 project</summary>

Use a saved full M2 lock from a previous run if available. Otherwise the block below uses the project lock as a starting point in a new project. It saves the original M2 lock first. Skip this for an existing R installation.

```bash
module load r/4.5.0
(
    set -e
    cd "$P"
    if [[ ! -e renv/activate.R && ! -e .Rprofile ]]; then
        if ! grep -q '"glmnet"' renv.lock; then
            cp renv.lock "$RUN/renv-before-setup.lock"
            cp ../../renv.lock renv.lock
        fi
        Rscript setup_renv.R
    fi
)
```

</details>

```bash
module load r/4.5.0
module list > "$RUN/modules-r.txt" 2>&1
(
    set -e
    cd "$P"
    Rscript - <<'RS' > "$RUN/r-session.txt"
pkgs <- c("renv", "glmnet", "Matrix", "data.table", "dplyr", "yaml", "DBI", "RSQLite")
print(.libPaths())
print(sapply(pkgs, function(p) as.character(packageVersion(p))))
print(sessionInfo())
renv::status()
RS
    cp renv.lock "$RUN/renv.lock"
    Rscript -e 'renv::snapshot(type="all", lockfile=commandArgs(TRUE)[1], prompt=FALSE)' "$RUN/r-installed.lock"
)
cat "$RUN/r-session.txt"
```

Check the R versions before training. Keep `r-installed.lock` for future restores.

```bash
bash hpc_runs/run_m2.sh vumc pwas-prep --chrom 22 2>&1 | tee "$RUN/pwas-check.log"
PILOT="$RUN/pilot.yaml"
"$PYTHON_BIN" hpc_runs/rebuild_config.py "$CFG" "$PILOT"
VUMC_PWAS_CONFIG="$PILOT" bash hpc_runs/run_m2.sh vumc pwas --chrom 22 --to 2 2>&1 | tee "$RUN/pwas-pilot.log"
head -n 3 "$MODELS/${PREFIX}_chr22_model_summaries.txt"
head -n 3 "$MODELS/${PREFIX}_chr22_weights.txt"
```

The [shared trainer](../M2_BulkTranscriptomics/03_molecular_association_studies/2_xwas_models_covar.R)
runs as stage 2.

- Match protein IDs to genotype IDs using `ProIDs_MapTo_GenoIDs.csv`. Inspect
  `_protein_genotype_mapping.txt` and `_matched_samples.txt` for dropped donors
  and incomplete adjustments. The dry run checks paths, not the overlap.
- Map UniProt entries to Ensembl IDs with the supplied From/To table and
  GENCODE v26. Inspect `_feature_gene_mapping.txt`. For multiple features per
  gene, the trainer selects the best observed coverage, breaking ties by feature ID.
- Reuse `.GT.traw` dosages and the chromosome-specific EUR180K SNP allowlist.
  Verify that COUNTED is the effect allele. MAF ≥ 0.05 is calculated across matched
  donors. The cis window spans ±1 Mb from the strand-aware TSS.
- For each protein, retain donors with finite observations, covariates and factors.
  Fit an intercept, covariates and PEER together before cross-validation. Skip
  fits with no residual degrees of freedom or no remaining variation. There is no
  100-donor cutoff and no additional inverse-normal transformation.
- Drop missing or monomorphic variants within the retained donors. Require at
  least two usable cis SNPs. Fit Elastic Net with alpha 0.5, three repeats of
  balanced 10-fold CV and seed 202612. Inspect per-protein `n_samples`, fitted
  and skipped counts, nonzero weights and `R2_global`. Resolve any failures
  before combining chromosomes.

### Step B3. Train all chromosomes and build the database

#### B3a. Rebuild in a separate directory (recommended)

Use the existing PWAS inputs from B1. The launcher checks all chromosomes,
refits 1–22 with `2_xwas_models_covar.R` and schedules one database job after
the array succeeds. It reuses the existing PEER factors. Keep the checkout
unchanged until the jobs finish. Submit once from the project checkout on ACCRE.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
test -s hpc_runs/rebuild_config.py || exit 1
JOB=$(sbatch --parsable hpc_runs/sbatch_m2.sh vumc rebuild) || exit 1
JOB=${JOB%%;*}
echo "Save this vumc parent job ID for B4: $JOB"
squeue -u "$USER"
```

Save the **parent job ID** printed above. It identifies the run directory.
The array and database have different IDs. After the parent finishes, check
both child jobs from the same shell.

```bash
cat "crc_m2-$JOB.out"
DB_JOB=$(awk '/^Database job:/ {print $3}' "crc_m2-$JOB.out")
if [[ $DB_JOB =~ ^[0-9]+$ ]]; then
    sacct -j "$DB_JOB" --format=JobID,JobName,State,ExitCode
else
    cat "crc_m2-$JOB.err"
fi
```

Wait for the database job to show `COMPLETED` with exit code `0:0`.
Then go to B4. Both default and explicit rebuild submissions create an isolated
run. Never train directly into the final VUMC directory.

#### B3b. Monitor and retry an isolated run

The first job checks the archived PWAS inputs and runs the trainer in dry-run
mode for all chromosomes. Its `crc_m2-<jobid>.out` log records both child
job IDs. Chromosomes 1–22 run as separate tasks using `2_xwas_models_covar.R`,
including the pilot chromosome. Each requests one CPU, 16 GB and up to three
days. By default all 22 chromosomes can run concurrently, subject to Slurm
resources and account limits. For a lower limit on a new rebuild, use
`VUMC_MAX_PARALLEL=4 sbatch hpc_runs/sbatch_m2.sh vumc rebuild`.

For an existing array, use the numeric **training array ID** from the
`Training array:` line in the parent log. Do not submit a duplicate rebuild.

```bash
squeue -r -u "$USER" -n vumc_train -o "%.18F %.8K %.12T %R"
read -rp "VUMC training array ID: " ARRAY_ID
if [[ $ARRAY_ID =~ ^[0-9]+$ ]]; then
    scontrol update JobId="$ARRAY_ID" ArrayTaskThrottle=22
    squeue -r -j "$ARRAY_ID"
fi
```

The script saves a YAML copy, module list and child logs in
`M2_VUMC/run_records/slurm_<jobid>/`. A single database job
runs after every task succeeds. PEER estimation, pQTL mapping and
S-PrediXcan are separate from this submission.

For retries, use the B3a parent ID and pass its absolute YAML path. For example,
after correcting failures on chromosomes 3 and 8, retry those tasks only.

```bash
RUN="$OUT/run_records/slurm_${JOB:?Set the B3a parent ID}"
RETRY_CFG="$RUN/config_crc_protein_vumc.yaml"
sbatch --array=3,8 hpc_runs/sbatch_m2.sh vumc train "$RETRY_CFG"
```

After all tasks succeed and the original dependent job is cancelled, run
`sbatch hpc_runs/sbatch_m2.sh vumc db "$RETRY_CFG"` once. Use B4a to select
the completed run before checking the models below.

Keep all model files from the same run. The database builder checks for
nonempty summary, weight and covariance files for each chromosome. It keeps
models with finite correlation and **R2_global > 0.01**. Existing database and
covariance files at the M2 destination are replaced.

```bash
ls -lh "$MODELS/$PREFIX.db" "$MODELS/${PREFIX}_model_summaries.csv" "$MODELS/${PREFIX}_cov.txt.gz"
gzip -t "$MODELS/${PREFIX}_cov.txt.gz"
"$PYTHON_BIN" - "$MODELS/$PREFIX.db" <<'PY' | tee "$RUN/db-counts.txt"
import sqlite3, sys
with sqlite3.connect("file:" + sys.argv[1] + "?mode=ro", uri=True) as db:
    print("models, min N, max N", db.execute("SELECT count(*), min(n_samples), max(n_samples) FROM extra").fetchone())
    print("weights", db.execute("SELECT count(*) FROM weights").fetchone()[0])
PY
```

### Step B4. Run S-PrediXcan with the selected models

#### B4a. Select and verify the completed run

Start a compute shell on ACCRE. Enter the **vumc parent ID from B3a**
at the prompt. Enter `final` to inspect the selected VUMC run (15496202).
This also works in a new session. Keep this shell open through B4b.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
set -eo pipefail
module load python/3.12.4 arrow/25.0.0
export PYTHONNOUSERSITE=1
export PYTHON_BIN="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
OUT="/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/M2_VUMC"
PREFIX="VUMC_N323_EUR180K_addCovPEER1_noinv"
read -rp "VUMC rebuild parent ID or final: " JOB
if [[ $JOB =~ ^[0-9]+$ ]]; then
    RUN="$OUT/run_records/slurm_$JOB"
    CFG="$RUN/config_crc_protein_vumc.yaml"
    MODELS="$RUN/pwas_models_covar"
elif [[ $JOB == final ]]; then
    RUN="$OUT/run_records/slurm_15496202"
    CFG="$PWD/config/config_crc_protein_vumc.yaml"
    MODELS="$RUN/pwas_models_covar"
else
    echo "Expected a numeric job ID or final" >&2
    exit 1
fi
ASSOC="$MODELS/SPrediXcan_PWAS_association"
"$PYTHON_BIN" - "$CFG" "$MODELS" "$ASSOC" "$PREFIX" <<'PY'
from pathlib import Path
import sys, yaml
cfg, models, assoc, prefix = sys.argv[1:]
p = yaml.safe_load(Path(cfg).read_text())["PWAS"]
a = p.get("m2_association") or p["association"]
if (Path(p["output_dir"]).resolve(), Path(a["output_dir"]).resolve(), p["model_prefix"]) != (Path(models).resolve(), Path(assoc).resolve(), prefix):
    raise SystemExit("Run YAML and expected model paths disagree. Check the parent ID.")
print("Model directory:", models)
print("Association directory:", assoc)
PY
test -s "$MODELS/$PREFIX.db"
gzip -t "$MODELS/${PREFIX}_cov.txt.gz"
ls -lh "$MODELS/$PREFIX.db" "$MODELS/${PREFIX}_cov.txt.gz" "$MODELS/${PREFIX}_model_summaries.csv"
```

#### B4b. Run stage 4 for EUR and Multi

The command passes the selected YAML to the wrapper for this invocation only.
Check the logs for the expected 22 GWAS chromosomes per release and the matched
model counts. Existing nonempty CSVs in this run are skipped by default.

Use the project's default Conda environment name `spredixcan` or set `PWAS_ASSO_ENV` to the installed equivalent. The YAML calls `python` for MetaXcan. Keep `PYTHON_BIN` pointing to M2 for reading YAML.

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${PWAS_ASSO_ENV:-spredixcan}"
SP=/data/l2_bioinfo1/liq17/biosoft/MetaXcan/software/SPrediXcan.py
module list > "$RUN/modules-metaxcan.txt" 2>&1
conda list --explicit > "$RUN/metaxcan-conda.txt"
python -m pip freeze --all > "$RUN/metaxcan-pip.txt"
python -c 'import sys, pandas; print(sys.executable, sys.version, pandas.__version__)' > "$RUN/metaxcan-python.txt"
sha256sum "$SP" > "$RUN/spredixcan.sha256"
if git -C "$(dirname "$SP")" rev-parse HEAD > "$RUN/metaxcan-commit.txt" 2>/dev/null; then
    git -C "$(dirname "$SP")" status --short >> "$RUN/metaxcan-commit.txt"
fi
python "$SP" --help >/dev/null
VUMC_PWAS_CONFIG="$CFG" bash hpc_runs/run_m2.sh vumc pwas --from 4 --to 4 \
    2>&1 | tee "$RUN/spredixcan.log"
for GW in EUR Multi; do
    csv="$ASSOC/$PREFIX.$GW.PWAS.csv"
    test -s "$csv"
    echo "$csv"
    wc -l "$csv"
    head -n 2 "$csv"
done
```

Expect EUR and Multi results. Existing association files are skipped by default. Keep the recorded versions, code, cohort YAML and logs in `$RUN` with the results. For an exact repeat, check the same input revisions, executable checksums, resolved modules and full package lists. The PEER command specifies no random seed, so identical numeric output is not guaranteed.

## C. Coloc and SMR–HEIDI for the 47 significant PWAS proteins

**Submit once from either guide.** [sbatch_pwas47.sh](sbatch_pwas47.sh) runs both
protein cohorts against both GWAS releases. Skip model training and PEER estimation.
Section D covers the independent GWAS lead-variant screen.

Select `META_P < 0.05 / 2863` separately in each final Cauchy file. Use the
matching GWAS and only the cis-pQTL cohort named in `P driven`. This is the
only available PWAS model or the model with the smaller cohort P value.
The script checks that choice and the counts below before running either method.
A skipped test stays with its assigned cohort. There is no automatic fallback.

| Array task | GWAS | P driven | Output under `$RUN47` | Targets |
| ---: | --- | --- | --- | ---: |
| 0 | EUR | VUMC_N323 | `vumc/EUR/` | 32 |
| 1 | Multi | VUMC_N323 | `vumc/Multi/` | 35 |
| 2 | EUR | GTEx_N107_observed | `gtex/EUR/` | 7 |
| 3 | Multi | GTEx_N107_observed | `gtex/Multi/` | 5 |

EUR has 39 hits and Multi has 40. The 32 shared proteins are assessed once per
release. Both methods use nominal cis-pQTL pairs within **±500 kb of the gene TSS**.
A permutation summary with one top SNP per protein cannot supply regional statistics.

### C1. Check both cohorts before submission

Run on ACCRE from a fresh Bash session. This reads the same
`PWAS.mol_coloc_smr.mol_cis_qtls` templates as the job and checks every expected
chromosome path. Each cohort needs 22 nonempty Parquet files. If any are missing,
review stage A2 for that cohort and verify where nominal pairs were written.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
set -eo pipefail
META="$PWD/../data/pwas_cross_cohort_meta/final_15496202_15496189"
test -s hpc_runs/sbatch_pwas47.sh
for GW in EUR Multi; do
    test -s "$META/PWAS_CauchyMeta.$GW.csv" || { echo "Missing $GW meta results"; exit 1; }
done
module load python/3.12.4 arrow/25.0.0 r/4.5.0
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
Rscript - <<'RS'
bad <- character()
for (cohort in c("vumc", "gtex")) {
    cfg <- yaml::read_yaml(sprintf("config/config_crc_protein_%s.yaml", cohort))
    template <- cfg$PWAS$mol_coloc_smr$mol_cis_qtls
    stopifnot(length(template) == 1, grepl("{chrom}", template, fixed=TRUE))
    paths <- vapply(1:22, function(i) sub("{chrom}", i, template, fixed=TRUE), "")
    ok <- file.exists(paths) & file.access(paths, 4) == 0 & file.size(paths) > 0
    cat(cohort, sum(ok), "/ 22 readable files\n", template, "\n")
    bad <- c(bad, paths[!ok])
}
if (length(bad)) stop("Missing, empty or unreadable files\n", paste(bad, collapse="\n"))
RS
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
"$PLINK2_BIN" --version
test -x "$SMR_BIN" || { echo "Check SMR_BIN"; exit 1; }
test -s "$PWD/../data/02_GTEx_colon_protein/M2_GTEx/pqtl_knn10_residuals/5_bed/GTEx_N107_knn10.residuals.bed.gz"
```

### C2. Submit one four-task array

Keep the same shell. Tasks 0 and 1 run VUMC EUR and Multi. Tasks 2 and 3
run GTEx EUR and Multi. Each task requests 32 GB and up to three days.

```bash
JOB=$(sbatch --parsable hpc_runs/sbatch_pwas47.sh)
JOB=${JOB%%;*}
RUN47="$META/followup/slurm_$JOB"
echo "$RUN47"
squeue -j "$JOB"
```

### C3. Verify coverage after all four tasks finish

Each directory under `$RUN47/{vumc,gtex}/{EUR,Multi}/` should contain the
following files. Replace `<GW>` with EUR or Multi.

| File | What to check |
| --- | --- |
| `targets.csv` | One row per assigned protein. `pvalue` is the meta P, `cohort_P` is the selected model P. Includes `P_driven`, `META_SOURCE` and `GWAS_release` |
| `coloc/omics_coloc_<GW>_cis.coloc.csv` | Mapping, status, SNP overlap and PP.H0–PP.H4 per target |
| `smr/smr_heidi_manifest_<GW>.tsv` | Instrument, input paths and preparation status |
| `smr/smr_heidi_run_status.tsv` | One status for every target, including skipped tests |
| `smr/smr_heidi_results.tsv` | SMR estimates, P values and HEIDI statistics where available. May be empty if nothing completed |
| `coverage.tsv` | Same target count as above, linking coloc status, overlap and PP.H4 to SMR status |

```bash
sacct -j "$JOB" --format=JobID,State,ExitCode,MaxRSS
for C in vumc gtex; do
    for GW in EUR Multi; do
        DIR="$RUN47/$C/$GW"
        echo "$DIR"
        case "$C/$GW" in
            vumc/EUR) N=32 ;;
            vumc/Multi) N=35 ;;
            gtex/EUR) N=7 ;;
            gtex/Multi) N=5 ;;
        esac
        awk -F '\t' -v n="$N" '
            NR==1 {for(i=1;i<=NF;i++) col[$i]=i
                   if(!col["gene_name"] || !col["coloc_status"] || !col["smr_status"]) exit 1
                   next}
            {seen[$col["gene_name"]]++; count[$col["coloc_status"],$col["smr_status"]]++}
            END {if(NR!=n+1 || length(seen)!=n) exit 1
                 for(k in count) {split(k,a,SUBSEP); print a[1],a[2],count[k]}}' "$DIR/coverage.tsv"
        if [[ -s "$DIR/smr/smr_heidi_results.tsv" ]]; then
            head -n 3 "$DIR/smr/smr_heidi_results.tsv"
        else
            echo "No SMR result rows. Inspect smr.log and the run status."
        fi
    done
done
```

Expect **79 target records across four tasks**, representing 47 distinct proteins.
A recorded status does not guarantee a successful test. Coloc needs at least 50
overlapping SNPs. Inspect `coloc.log`, `prep.log`, `smr.log` and
`pwas47-<job>_<task>.err` for missing mappings, insufficient overlap or failures.
Check HEIDI availability separately from SMR completion. Review the GTEx
`GTEx_residual_SD.csv` against the assumed SD of 1 and verify the EUR and ALL
LD panels before interpreting results. Count unique proteins when reporting support.

## D. GWAS lead variants to protein regression and regional pQTLs

To run both cohorts as a single Slurm array, submit
`sbatch hpc_runs/sbatch_protein_leadvar.sh` once from `src` after preparing
the inputs. This writes to configured analysis paths. Use D0 onward for a
manual run instead. Avoid running both routes concurrently.

### D0. Set up the lead-variant workflow

Use a fresh Bash session on an ACCRE compute node. Keep this shell for D1–D5.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
set -eo pipefail
module load python/3.12.4 arrow/25.0.0 r/4.5.0
export PYTHONNOUSERSITE=1
export TENSORQTL_PYTHON="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
CFG="$PWD/config/config_crc_protein_vumc.yaml"
OUT="$PWD/../data/01_VUMC_colon_protein/M2_VUMC"
D="$PWD/GWAS_leadvar_coloc_SMR"
FOLLOW="$OUT/followup/$(date -u +%Y%m%dT%H%M%SZ)_${SLURM_JOB_ID:-shell}"
mkdir -p "$FOLLOW"
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
cp "$CFG" "$FOLLOW/"
module list > "$FOLLOW/modules.txt" 2>&1
Rscript -e 'for (p in c("data.table","yaml","arrow","coloc","R.utils")) {
  stopifnot(requireNamespace(p, quietly=TRUE))
  cat(p, as.character(packageVersion(p)), "\n")
}; print(sessionInfo())' | tee "$FOLLOW/R-session.txt"
echo "$FOLLOW"
```

VUMC uses inverse-normalized residuals. Check that their SD is close to the configured `qtl_sdY: 1.0`. The two GWAS releases are EUR and Multi. Check the configured
GWAS files and allele coding before interpreting either analysis.

### Step D1. Check the inputs and run linear regression

Use the residual BED from A1 and the environment from D0. Both GWAS releases use the shared CRC lead list.
Check that it has rsID and either CHR/BP or a coordinate ID. The screen uses
per-chromosome dosage exports and the stage 5 residual BED. Regional mapping
also needs the merged PLINK 2 files. **Reruns can overwrite existing results**
under `Protein_QTLs.lm_outdir`. Check this directory before running D1.

```bash
ARGS=(--config "$CFG" --analysis Protein)
L=$(Rscript -e 'cat(yaml::read_yaml(commandArgs(TRUE)[1])$Protein_QTLs$lm_outdir)' "$CFG")
echo "$L"
if [[ -d "$L" ]]; then ls -lh "$L"; fi
Rscript "$D/01_LeadVariants_Profile_lm_complete.R" "${ARGS[@]}" --dry-run
```

```bash
Rscript "$D/01_LeadVariants_Profile_lm_complete.R" "${ARGS[@]}" 2>&1 | tee "$FOLLOW/lead-lm.log"
```

### Step D2. Select Bonferroni-significant proteins

Correction is separate by GWAS release and cis/trans class. Run both releases
together to generate the combined tables expected by D3.

```bash
Rscript "$D/01b_LeadVariants_BF_significant.R" "${ARGS[@]}" 2>&1 | tee "$FOLLOW/lead-bf.log"
wc -l "$L"/Protein_EUR_Multi_{cis,trans}_BFsig.csv
```

If both tables contain only headers, stop here. There are no selected pairs to follow up.

### Step D3. Extract proteins and map regional pQTLs

The wrapper runs 01c to align selected proteins to genotype IIDs, then
`run_tensorqtl.R` extracts the union of lead ±500 kb windows with PLINK 2.
TensorQTL trans mode tests selected proteins against variants in these windows,
including cis pairs. MAF ≥0.01 and a p-value threshold of 1 retain all tested
pairs for coloc. The optional A3 genome-wide trans scan is unnecessary here.

```bash
"$PLINK2_BIN" --version
"$TENSORQTL_PYTHON" -c 'import tensorqtl, pgenlib, torch, pyarrow'
"$TENSORQTL_PYTHON" -m pip freeze > "$FOLLOW/regional-python.txt"
bash "$D/run_bf_qtls.sh" "${ARGS[@]}" 2>&1 | tee "$FOLLOW/lead-qtl.log"
ls -lh "$L"/Protein_EUR_Multi.{pheno.txt.gz,trans_qtl_pairs.parquet}
```

### Step D4. Colocalize each lead–protein pair with regional CRC GWAS data

Each test uses the matching GWAS release and that lead's own ±500 kb window.
Review overlap and harmonization status in both output files.

```bash
Rscript "$D/coloc.R" "${ARGS[@]}" 2>&1 | tee "$FOLLOW/lead-coloc.log"
wc -l "$L"/coloc/Protein_EUR_Multi_{cis,trans}_BFsig.coloc.csv
```

### Step D5. Optional regional SMR/HEIDI and combined report

The runner prepares the manifest and executes SMR. Run 01d after D4 and
regional SMR finish. These windows are centered on the GWAS leads, unlike C.

```bash
test -x "$SMR_BIN"
bash "$D/GWAS_leadvar_run_SMR_HEIDI.sh" "${ARGS[@]}" 2>&1 | tee "$FOLLOW/lead-smr.log"
Rscript "$D/01d_LeadVariants_BF_significant_coloc_smrheidi.R" "${ARGS[@]}" 2>&1 | tee "$FOLLOW/lead-merge.log"
ls -lh "$L/Protein_EUR_Multi_cis_trans_BFsig.coloc_smrheidi.csv"
```

## Output history

The model and association directories both use `M2_VUMC/run_records/slurm_15496202/pwas_models_covar`.
Check `SPrediXcan_PWAS_association/logs` and the matched model counts for both releases.
The selected VUMC inputs remain pinned to Slurm 15496202. New training and
S-PrediXcan runs do not change that selection. Keep the final run and its
database, covariance, model summaries and run records together.
