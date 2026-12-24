# GTEx colon proteins on ACCRE · M2

## Final PWAS results · Slurm 15496189

**Use these two files for downstream work.** The association step is complete.
For coloc and SMR, start with **Shared setup for C and D**, then C1. For the
cross-cohort analysis, see [final inputs and file retention](PWAS_final.md).
Sections B1–B4 document how to reproduce the models. Skip them for routine follow-up.

| Release | Final S-PrediXcan CSV | Proteins |
| --- | --- | ---: |
| EUR | [GTEx_N107_observed_CRC180K.EUR.PWAS.csv](../../data/02_GTEx_colon_protein/M2_GTEx/run_records/slurm_15496189/pwas_models_covar/SPrediXcan_PWAS_association/GTEx_N107_observed_CRC180K.EUR.PWAS.csv) | 1,313 |
| Multi | [GTEx_N107_observed_CRC180K.Multi.PWAS.csv](../../data/02_GTEx_colon_protein/M2_GTEx/run_records/slurm_15496189/pwas_models_covar/SPrediXcan_PWAS_association/GTEx_N107_observed_CRC180K.Multi.PWAS.csv) | 1,313 |

The [cohort YAML](../config/config_crc_protein_gtex.yaml) selects these files through
`PWAS.association.result_files`. The model directory on ACCRE is

```text
/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/02_GTEx_colon_protein/M2_GTEx/run_records/slurm_15496189/pwas_models_covar
```

| Training setting | GTEx |
| --- | --- |
| Input | Observed protein values, 107 donors. Retained models used 54–107 donors per protein |
| Adjustment | Age, sex, PC1–PC5 and 15 existing PEER factors from 4,129 complete proteins. Fit OLS on observed donors without inverse normalization |
| Trainer | `2_xwas_models_covar.R`, autosomes 1–22, hg38 |
| SNPs | EUR180K rsID filter, ±1 Mb around TSS, MAF ≥0.05, at least 2 usable cis SNPs |
| Elastic Net | α = 0.5, 10-fold cross-validation repeated 3 times, seed 202612 |
| Eligibility | No extra donor cutoff. Residual degrees of freedom > 30 |
| Retention | Finite correlation and `R2_global > 0.01` |
| Association | CRC EUR and Multi separately. Match RSID, effect A1, other A2, BETA and P |
| Verification | 12 EUR and 10 Multi hits at P < 0.05 / 1313 per release. This is a check, not a filter on the CSV |

Start with **7,774 proteins across 107 donors**. Both workflows remove proteins with **more than 50% missing values**. A protein must have measurements in at least 54 donors. This leaves **6,505 proteins**.

| Step | pQTL mapping | PWAS model training |
| --- | --- | --- |
| Missing values | Fill 44,707 gaps by donor KNN (k = 10) | Keep all 44,707 gaps |
| Estimate PEER factors | All 6,505 proteins after imputation | Only the 4,129 proteins measured in every donor |
| Adjust for PEER and covariates | Stage 3 adjusts protein abundance. TensorQTL maps the residuals. | Fit covariates and PEER factors per protein inside `2_xwas_models_covar.R` |
| Main output | cis-pQTLs and optional trans-pQTLs | Elastic Net models and S-PrediXcan associations |

Each workflow estimates **15 PEER factors** separately using 1,000 iterations and seven known covariates (age, sex and genotype PC1–PC5). The input is already normalized. Neither workflow applies another log2 or inverse normal transformation.

## Step 1. Load modules and record the run

Use an allocated ACCRE compute shell. Run this block from a fresh Bash session. Stop on any failed check. Use the same modules for a repeat run, including the exact Arrow version.

**Earlier run:** the pasted PWAS log loaded pandas from `~/.local/lib/python3.10` and reported Bottleneck 1.3.5. It did not record the full environment. The commands below use the M2 cluster environment and disable Python user-site packages. They cannot establish an exact match to that earlier run.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
module load python/3.12.4 arrow/25.0.0
export PYTHONNOUSERSITE=1
Q="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci"
P="$PWD/M2_BulkTranscriptomics/03_molecular_association_studies"
export PYTHON_BIN="$Q/.venv/bin/python"
OUT="$PWD/../data/02_GTEx_colon_protein/M2_GTEx"
RUN="$OUT/run_records/$(date -u +%Y%m%dT%H%M%SZ)_${SLURM_JOB_ID:-shell}"
mkdir -p "$RUN"
echo "$RUN"
module list > "$RUN/modules-m2.txt" 2>&1
cat "$RUN/modules-m2.txt"
cp "$Q/requirements.cluster.lock" "$RUN/"
cp config/config_crc_protein_gtex.yaml "$RUN/"
tar -czf "$RUN/code.tar.gz" hpc_runs/run_gtex_m2.sh hpc_runs/sbatch_gtex_m2.sh diag/check_m2.py prep/1b_prepare_gtex.py config/config_crc_protein_gtex.yaml \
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
set -o pipefail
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

Start from the same `02_GTEx_colon_protein_N107.csv`, covariates and eGTEx positions TSV. Use the same per-chromosome PLINK files for pQTL and ALT `.traw` exports, GTF, SNP allowlist and GWAS files for PWAS. Paths are in the saved cohort YAML. Record the dataset releases or input checksums with the run. Repeated commands reuse output names, so preserve older results before rerunning.

Run either branch below. Each preparation command applies the 50% filter. Keep the same shell and `$RUN` for the analysis.

If the N107 matrix is missing, prepare it from the normalized eGTEx TSV.
Run from `src` after checking the configured output paths.

```bash
"$PYTHON_BIN" prep/1b_prepare_gtex.py --config config/config_crc_protein_gtex.yaml
```

Use the stage-3 residuals for pQTL mapping. Rebuild from stage 1
after changing preparation settings. Compare hits with observed-only analyses
because imputed measurements contribute to sample size. Before association,
check chromosome 22 alleles and prediction metrics against the previous run.
The SNP allowlist `EUR180K_CRC_Pro_v2_E323.chr1_22.annot.tsv` is read-only.

## Verify an existing run without overwriting it

From `src`, use the [read-only checker](../diag/check_m2.py) before deciding to repeat either branch.
The pQTL check requires completed residual-based cis results in `pqtl_knn10_residuals/`.
The earlier `pqtl_knn10/` run is kept separately.

```bash
bash hpc_runs/run_gtex_m2.sh check pwas
bash hpc_runs/run_gtex_m2.sh check pqtl
```

The first command compares the filtered matrix and complete rows with the N107
source and verifies the design and trainer paths. The second checks the imputed
matrix, design, OLS residuals, filtered residuals, BED and combined cis table. It also recomputes BH values when
`pval_beta_bh` is present. Neither check runs PEER, TensorQTL or model training.
Use the chromosome 22 dry run in B2 to check the genotype and annotation paths.

## A. pQTL mapping

### Step A1. Filter proteins, impute gaps and estimate PEER factors

```bash
bash hpc_runs/run_gtex_m2.sh pqtl-prep 2>&1 | tee "$RUN/pqtl-prep.log"
```

1. Retain 6,505 proteins. For each missing value, use the mean from 10 similar donors with measurements for that protein.
2. Estimate 15 PEER factors from the imputed matrix.
3. Regress each imputed protein on an intercept, age, sex, PC1–PC5 and 15 PEER factors. Use `3_residuals/GTEx_N107_knn10.residuals.csv`. The similarly named file in `2_hidden_factors/` is a PEER output.
4. **Filter residuals.** Stage 4 retains complete residual rows and writes `residuals.filtered.csv` with the cohort prefix. No second imputation or inverse-normal transform is applied.
5. **Build the BED.** Stage 5 writes the filtered residuals with genomic coordinates to `5_bed/GTEx_N107_knn10.residuals.bed.gz`. Stage 6 and the checker read this same file. For an existing residual run with the old `.phenotype.bed.gz` name, sync the updated GTEx YAML and `qtl_common.py`, then rerun only stage 5 before mapping. Expect 6,296 autosomal proteins after excluding 207 on X and 2 on Y.

<details>
<summary>Resume from the existing stage 3 instead of running pqtl-prep again</summary>

Use this alternative only if the N107 input, KNN, PEER and stage-3 settings are unchanged. Run from `src` after Step 1. The block creates a fresh output directory and copies stages 1–3 with timestamps preserved. It stops if the destination exists.

```bash
(
    set -e
    old="$OUT/pqtl_knn10"
    new="$OUT/pqtl_knn10_residuals"
    test -s "$old/3_residuals/GTEx_N107_knn10.residuals.csv"
    mkdir "$new"
    cp -a "$old"/{1_phenotype,2_hidden_factors,3_residuals} "$new/"
    cfg="$PWD/config/config_crc_protein_gtex.yaml"
    "$PYTHON_BIN" "$Q/4_filter_impute.py" --config "$cfg"
    "$PYTHON_BIN" "$Q/5_phenotype_bed.py" --config "$cfg"
)
```

</details>

### Step A2. Map cis-pQTLs from the residual BED

The earlier joint-adjustment run reported 324 of 6,296 phenotypes at BH FDR ≤ 0.05. That count is historical. Recalculate the hit count for residual mapping.
Run the following only for a fresh mapping analysis.

```bash
bash hpc_runs/run_gtex_m2.sh pqtl cis 2>&1 | tee "$RUN/pqtl_cis.log"
```

Stage 6 reads the stage-5 residual BED. Keep `joint_adjustment: false` and omit `--covariates`. Confirm the log shows `none (residual phenotype)`. Genotypes are not projected on the stage-3 design, so estimates and p-values can differ from joint adjustment.

The command runs chromosomes 1–22 with a 1 Mb cis window, 10,000 permutations and FDR correction across chromosomes (seed `20250209`, MAF ≥ 0.01). Record the FDR method from the log. The `qval` route uses R `qvalue` via `rpy2`. If that fails the script applies Benjamini–Hochberg. Use the same method on reruns. Check the combined results for `qval` or the fallback `pval_beta_bh`.

```bash
bash hpc_runs/run_gtex_m2.sh check pqtl
gzip -cd "$OUT/pqtl_knn10_residuals/6_qtl/GTEx_N107_knn10.cis_qtl.txt.gz" | sed -n '1,3p'
```

### Step A3. Map trans-pQTLs (optional)

```bash
bash hpc_runs/run_gtex_m2.sh pqtl trans 2>&1 | tee "$RUN/pqtl_trans.log"
```

## B. PWAS model training and association

### Step B1. Reuse or prepare the observed matrix and the PEER design

The reported ACCRE run retained **6,505 proteins × 107 donors** with 44,707 missing values.
PEER used the 4,129 complete proteins, converged after 159 iterations, and produced
15 factors alongside seven covariates. Reuse these two files if the inputs and settings
are unchanged. With `PWAS.allow_older_design: true`, an older design timestamp
produces a warning in the checker and trainer. The checks verify the observed
matrix, donor order, known covariates, factor names and design rank. They cannot
prove which run generated the PEER factors. Keep the original files and timestamps.

```bash
D="$OUT/pwas_observed"
F="$D/1_phenotype/GTEx_N107_observed.phenotype.full.csv"
X="$D/2_hidden_factors/GTEx_N107_observed.covariates_and_factors.txt"
ls -lh "$F" "$X"
bash hpc_runs/run_gtex_m2.sh check pwas
```

**For a rebuild using the existing design, skip the next block.**
Only use it for a fresh preparation after preserving any previous files.

```bash
bash hpc_runs/run_gtex_m2.sh pwas-prep 2>&1 | tee "$RUN/pwas-prep.log"
```

The wrapper runs M2/02 stages 1 and 2 under `PWAS_PREP`. The earlier stage-3 log
reported 6,505 fits, zero skipped and rank 23 including the intercept. Keep that
residual matrix for comparison. **Do not supply either residual CSV to the trainer.**
The unlabelled `Alpha.csv` warning concerns an unused diagnostic. The earlier pandas
warning identified Bottleneck 1.3.5 in the user library. Use the isolated environment above.

```bash
"$PYTHON_BIN" - "$F" "$X" <<'PY'
import sys, numpy as np, pandas as pd
y = pd.read_csv(sys.argv[1], index_col=0)
x = pd.read_csv(sys.argv[2], sep="\t", index_col=0)
assert y.shape == (6505,107) and y.isna().sum().sum() == 44707
assert x.shape == (22,107) and x.columns.equals(y.columns)
assert sum(x.index.str.startswith("PEER")) == 15
assert np.linalg.matrix_rank(np.column_stack([np.ones(107), x.T])) == 23
print("GTEx PWAS inputs verified")
PY
sha256sum "$F" "$X" > "$RUN/pwas-inputs.sha256"
```

The shared [trainer](../M2_BulkTranscriptomics/03_molecular_association_studies/2_xwas_models_covar.R)
uses the full matrix with its gaps intact. It matches the 22 design rows to donors by ID,
regresses each protein on the intercept and those terms using its observed donors,
and fits Elastic Net to the residuals. Fits with 30 or fewer residual degrees of freedom
are skipped. The genotype input is `PWAS.genotype.traw_template`, the existing ALT export.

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
bash hpc_runs/run_gtex_m2.sh pwas --chrom 22 --to 2 --dry-run || exit 1
PILOT="$RUN/pilot.yaml"
"$PYTHON_BIN" hpc_runs/rebuild_config.py config/config_crc_protein_gtex.yaml "$PILOT"
GTEX_PWAS_CONFIG="$PILOT" bash hpc_runs/run_gtex_m2.sh pwas --chrom 22 --to 2 2>&1 | tee "$RUN/pwas-pilot.log"
head -n 3 "$RUN/pwas_models_covar/GTEx_N107_observed_CRC180K_chr22_model_summaries.txt"
```

Check sample counts, alleles and prediction metrics against the previous run. There is **no 100-donor cutoff**. The Elastic Net uses alpha 0.5, three repeats of 10-fold cross-validation and seed `202612`. Models still require usable cis variants and valid cross-validation folds.

### Step B3. Train all chromosomes and build the database

#### B3a. Rebuild in a separate directory (recommended)

Use the existing PWAS inputs from B1. The launcher checks all chromosomes,
refits 1–22 with `2_xwas_models_covar.R` and schedules one database job after
the array succeeds. It reuses the existing PEER factors. Keep the checkout
unchanged until the jobs finish. Submit once from the project checkout on ACCRE.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
test -s hpc_runs/rebuild_config.py || exit 1
JOB=$(sbatch --parsable hpc_runs/sbatch_gtex_m2.sh rebuild) || exit 1
JOB=${JOB%%;*}
echo "Save this gtex parent job ID for B4: $JOB"
squeue -u "$USER"
```

Save the **parent job ID** printed above. It identifies the run directory.
The array and database have different IDs. After the parent finishes, check
both child jobs from the same shell.

```bash
cat "gtex_m2-$JOB.out"
DB_JOB=$(awk '/^Database job:/ {print $3}' "gtex_m2-$JOB.out")
if [[ $DB_JOB =~ ^[0-9]+$ ]]; then
    sacct -j "$DB_JOB" --format=JobID,JobName,State,ExitCode
else
    cat "gtex_m2-$JOB.err"
fi
```

Wait for the database job to show `COMPLETED` with exit code `0:0`.
Then go to B4. Both default and explicit rebuild submissions create a separate
run. Never train directly into the final GTEx directory.

#### B3b. Monitor and retry an isolated run

The first job checks PWAS preparation and dry-runs the trainer for all chromosomes.
Its `gtex_m2-<jobid>.out` file records the child job IDs. The training array runs
one chromosome per task using `2_xwas_models_covar.R`, including chromosome 22.
Each task requests one CPU, 16 GB and up to three days under `l2_bioinfo1`.
Four tasks may run at once. To choose another limit, prefix the submission command
with e.g. `GTEX_MAX_PARALLEL=2`. A single database job depends on successful
completion of the entire array. This does not rerun PEER, pQTLs or S-PrediXcan.

Find the YAML snapshot, module list and task logs in
`M2_GTEx/run_records/slurm_<jobid>/`. If some tasks fail, inspect
the logs and fix the cause. For example, to retry only chromosomes 3 and 8,
then rebuild after all 22 tasks have succeeded, use the following two commands
separately. Verify the original database job was cancelled before resubmitting it.

```bash
RETRY_CFG="$PWD/../data/02_GTEx_colon_protein/M2_GTEx/run_records/slurm_${JOB:?Set the B3a parent ID}/config_crc_protein_gtex.yaml"
sbatch --array=3,8 hpc_runs/sbatch_gtex_m2.sh train "$RETRY_CFG"
# Only after the retry and every other chromosome have completed successfully
sbatch hpc_runs/sbatch_gtex_m2.sh db "$RETRY_CFG"
```

For a sequential run in an allocated compute shell instead, use the following command.

```bash
SEQ=$(mktemp -d "$OUT/run_records/sequential_XXXXXXXX")
"$PYTHON_BIN" hpc_runs/rebuild_config.py config/config_crc_protein_gtex.yaml "$SEQ/config_crc_protein_gtex.yaml"
GTEX_PWAS_CONFIG="$SEQ/config_crc_protein_gtex.yaml" bash hpc_runs/run_gtex_m2.sh pwas --to 3 2>&1 | tee "$SEQ/pwas-models.log"
```

This reuses the existing ALT `.traw` files and trains chromosomes 1–22, including chromosome 22 again. Stage 3 checks for the summary, weight and covariance files from all configured chromosomes.
New models and associations use `pwas_models_covar`. Earlier `pwas_models` and TF51 outputs remain separate.
The default `pwas` command stops after the database. Run stage 4 explicitly.

### Step B4. Run S-PrediXcan with the selected models

#### B4a. Select and verify the completed run

Start a compute shell on ACCRE. Enter the **gtex parent ID from B3a**
at the prompt. Enter `final` to verify the selected GTEx run (15496189).
This also works in a new session. Keep this shell open through B4b.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
set -eo pipefail
module load python/3.12.4 arrow/25.0.0
export PYTHONNOUSERSITE=1
export PYTHON_BIN="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
OUT="/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/02_GTEx_colon_protein/M2_GTEx"
PREFIX="GTEx_N107_observed_CRC180K"
read -rp "GTEx rebuild parent ID or final: " JOB
if [[ $JOB =~ ^[0-9]+$ ]]; then
    RUN="$OUT/run_records/slurm_$JOB"
    CFG="$RUN/config_crc_protein_gtex.yaml"
    MODELS="$RUN/pwas_models_covar"
elif [[ $JOB == final ]]; then
    RUN="$OUT/run_records/slurm_15496189"
    CFG="$PWD/config/config_crc_protein_gtex.yaml"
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

For the final run, skip this block. Both CSVs are already available. Use this
block only to generate associations for a new model set.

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
GTEX_PWAS_CONFIG="$CFG" bash hpc_runs/run_gtex_m2.sh pwas --from 4 --to 4 \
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

## Shared setup for C and D

Use a fresh Bash session on an ACCRE compute node. Run this setup once, then choose C or D.
C starts with PWAS results and gene-centered cis pairs. D starts with GWAS leads and the
residual BED, independently of PWAS. Keep the same shell for each sequence.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
set -eo pipefail
module load python/3.12.4 arrow/25.0.0 r/4.5.0
export PYTHONNOUSERSITE=1
export TENSORQTL_PYTHON="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
CFG="$PWD/config/config_crc_protein_gtex.yaml"
OUT="$PWD/../data/02_GTEx_colon_protein/M2_GTEx"
O="$PWD/Omics_coloc_SMR"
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

GTEx residuals are not inverse-normalized. Verify the protein SDs before using the configured coloc assumption `qtl_sdY: 1.0` in either workflow. The two GWAS releases are EUR and Multi. Check the configured
GWAS files and allele coding before interpreting either analysis.

## C. PWAS proteins to cis-pQTL coloc and SMR/HEIDI

### Step C1. Verify the final PWAS files and nominal cis pairs

Use the shared setup above with the current cohort YAML. The run snapshot documents
training and may contain historical paths. C2 and C3 read the final CSVs from the
current YAML automatically. Stage A2 nominal cis pairs are also required.
All rows are processed unless you set `PWAS_P_THRESHOLD` before this step.

```bash
FILTER=()
if [[ -n "${PWAS_P_THRESHOLD:-}" ]]; then FILTER=(--p_threshold "$PWAS_P_THRESHOLD"); fi
Rscript - "$CFG" <<'RS' | tee "$FOLLOW/pwas-inputs.txt"
cfg <- yaml::read_yaml(commandArgs(TRUE)[1])
for (gw in c("EUR", "Multi")) {
    path <- cfg$PWAS$association$result_files[[gw]]
    stopifnot(endsWith(path, paste0("/slurm_15496189/pwas_models_covar/SPrediXcan_PWAS_association/GTEx_N107_observed_CRC180K.", gw, ".PWAS.csv")))
    x <- data.table::fread(path)
    stopifnot(nrow(x) == 1313, all(c("gene_name", "pvalue") %in% names(x)),
              !anyNA(x$gene_name), !anyDuplicated(x$gene_name), all(is.finite(x$pvalue)),
              all(x$pvalue >= 0 & x$pvalue <= 1))
    cat(gw, nrow(x), path, "\n")
}
template <- cfg$PWAS$mol_coloc_smr$mol_cis_qtls
files <- vapply(1:22, function(i) sub("{chrom}", as.character(i), template, fixed=TRUE), "")
missing <- files[!file.exists(files) | file.size(files) == 0]
if (length(missing)) stop("Missing nominal cis pairs: ", paste(missing, collapse=", "))
RS
```

Use the full nominal Parquet pairs from stage 6. The permutation summary has only
top hits. Coloc and SMR share the gene TSS ±500 kb window inside the ±1 Mb cis scan.

### Step C2. Run coloc for each GWAS release

```bash
for GW in EUR Multi; do
    Rscript "$O/coloc.R" --config "$CFG" --gwas_cohort "$GW" \
        "${FILTER[@]}" \
        --outdir "$FOLLOW/$GW/coloc" 2>&1 | tee "$FOLLOW/coloc-$GW.log"
    head -n 2 "$FOLLOW/$GW/coloc/omics_coloc_${GW}_cis.coloc.csv"
done
```

Review gene mapping, variant overlap and test status. The configured minimum is
50 overlapping SNPs. A skipped test provides no evidence for or against colocalization.

### Step C3. Prepare the SMR inputs and LD panels

Use the same PWAS selection as C2. The YAML selects 1000 Genomes EUR for EUR
and ALL for Multi. Review the suitability of the ALL panel for the study.

```bash
"$PLINK2_BIN" --version | tee "$FOLLOW/plink2-version.txt"
for GW in EUR Multi; do
    S="$FOLLOW/$GW/smr"
    Rscript "$O/smr_heidi_inputs.R" --config "$CFG" --gwas_cohort "$GW" \
        "${FILTER[@]}" \
        --plink2_bin "$PLINK2_BIN" --outdir "$S" 2>&1 | tee "$FOLLOW/smr-prep-$GW.log"
    head -n 3 "$S/smr_heidi_manifest_$GW.tsv"
done
```

### Step C4. Run SMR and HEIDI

```bash
test -x "$SMR_BIN"
for GW in EUR Multi; do
    S="$FOLLOW/$GW/smr"
    bash "$O/smr_heidi_run.sh" --manifest "$S/smr_heidi_manifest_$GW.tsv" \
        --smr_bin "$SMR_BIN" 2>&1 | tee "$FOLLOW/smr-$GW.log"
    head -n 3 "$S/smr_heidi_run_status.tsv"
    head -n 3 "$S/smr_heidi_results.tsv"
done
```

Check the status table for failed or skipped proteins before summarizing SMR and HEIDI.

## D. GWAS lead variants to protein regression and regional pQTLs

### Step D1. Check the inputs and run linear regression

Start with A1 and the shared setup. Both GWAS releases use the shared CRC lead list.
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

## Configuration

Save [the GTEx cohort YAML](../config/config_crc_protein_gtex.yaml) with each run.
The wrapper selects `PQTL` for mapping and `PWAS_PREP` for the observed matrix and PEER design.
When invoking stages 1–3 directly, pass `--section PWAS_PREP` for PWAS. The default is `PQTL`.
M2/03 reads `PWAS` for training, database construction and association.
The [archived GTEx settings](../Archive/pre_M2/GTEx_inactive_config.txt) record the old TF51 model settings. Keep those results separate from `M2_GTEx`.

The selected GTEx inputs remain pinned to Slurm 15496189. New training and
S-PrediXcan runs do not change that selection. Keep the final run and its
database, covariance, model summaries and run records together.
