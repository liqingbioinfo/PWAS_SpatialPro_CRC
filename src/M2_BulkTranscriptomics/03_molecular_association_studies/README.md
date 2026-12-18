# M2 · 03 Molecular association studies · PWAS (protein-weighted association)

Turns the molecular phenotype and genotypes that `02_quantitative_trait_loci` mapped into **gene-level association
with a disease GWAS**: cis elastic-net prediction models per feature, packaged as a PrediXcan model database, then
tested against GWAS summary statistics with S-PrediXcan. The same code works for any phenotype whose features map to
genes (protein, expression); for a protein cohort this is a PWAS, for expression a TWAS.

## GTEx and VUMC on ACCRE

Run from `src` with the [GTEx guide](../../hpc_runs/2026-12-17_gtex_protein_m2.md)
or the [VUMC guide](../../hpc_runs/2026-12-10_vumc_protein.md). Both cohort files
select [3_xwas_models_covar.R](3_xwas_models_covar.R) at stage 2. GTEx uses
the observed matrix and the combined design from M2/02 stages 1–2. VUMC
uses separate covariate and PEER CSVs. Each protein is adjusted once on observed
donors. Both reuse existing dosages. The default `pwas` command trains and
builds the database. Run stage 4 explicitly in the MetaXcan environment.

## Residual-based example

**Example input** includes the stage-3 residual matrix from 02, genotypes (PLINK 2), a GENCODE-style GTF and GWAS summary statistics.
**Output:** a model DB (`.db` + covariance), per-GWAS association tables (`*.PWAS.csv`), and optionally a cross-cohort
Cauchy (ACAT) meta-analysis.

## Workflow

| Stage | Script | What it does |
|---|---|---|
| 02, stages 1–3 (run first) | `../02_quantitative_trait_loci` | normalise, hidden factors, per-feature residuals → `3_residuals/<COHORT>.residuals.csv` |
| 1 | `1_genotype_to_traw.sh` | PLINK 2 → `.traw` dosages per chromosome (skips files that exist) |
| 2 | `2_pwas_models.R` (+ `pwas_funcs.R`) | per chromosome: cis window ±1 Mb of the TSS, MAF filter, repeated 10-fold cross-validated elastic net per feature; writes model summaries, weights, covariances |
| 3 | `3_pwas_db.R` | collects the chromosomes, keeps models with cross-validated R² (`R2_global`) above a threshold, writes the SQLite model DB and `cov.txt.gz` |
| 4 | `4_spredixcan_pwas.sh` | S-PrediXcan: model DB × GWAS summary statistics, one table per GWAS ancestry |
| 5 | `5_pwas_cross_cohort_meta.R` | optional, not run by `run_pwas.sh`: ACAT meta-analysis of two or more cohorts' stage-4 tables, each GWAS ancestry separately |

Everything reads one YAML: [`config/pwas.example.yaml`](config/pwas.example.yaml). As shipped it points at the 02 example
(chromosome 22, `Example_protein_N107`), so the models use the same data 02 mapped.

## Quick start (example)

```bash
# 1. Make the 02 outputs: in ../02_quantitative_trait_loci run  bash hpc_run.sh example
#    (this workflow needs its stage-3 residuals: results/Example_protein_N107/3_residuals/)
# 2. Here, on the HPC login node (plink2 on PATH):
bash hpc_run.sh                  # first time: copies config/pwas.yaml and stops; set gene_annot_file in it, rerun
bash hpc_run.sh                  # creates the renv library (once), then stages 1-3: .traw export, models, model DB
bash hpc_run.sh --from 4         # stage 4, S-PrediXcan, once the GWAS files and MetaXcan are set in the config
bash hpc_run.sh --dry-run        # input check only (the .traw is reported missing until stage 1 has run)
```

`hpc_run.sh` is the one-step wrapper (modules, renv, plink2 check, then `run_pwas.sh`). The same steps by hand:
`module load r/4.5.0; Rscript setup_renv.R; cp config/pwas.example.yaml config/pwas.yaml; bash run_pwas.sh config/pwas.yaml --to 3`.

`run_pwas.sh` runs the stages in order, stops if the 02 residuals are missing, and accepts `--from`, `--to` and
`--chrom` (one chromosome, for a SLURM array). The stage scripts can still be run one by one:
`bash 1_genotype_to_traw.sh --config C`, `Rscript 2_pwas_models.R --config C --chrom N [--dry-run]`,
`Rscript 3_pwas_db.R --config C`, `bash 4_spredixcan_pwas.sh --config C`.

For a full cohort set `CHROMS` to 1–22 and run stage 2 once per chromosome (SLURM array); stages 1 and 4 are also
sbatch-ready (set `#SBATCH --account` in their headers if your cluster needs it).

## Environment

R packages are managed with [renv](https://rstudio.github.io/renv/), one project library for this folder (the M1
`03_annotation_prioritization` folder has its own, so the analyses do not share a library).

```bash
module load r/4.5.0            # renv.lock was made with R 4.5.0; a renv library belongs to one R version (R_MODULE=... overrides in hpc_run.sh)
Rscript setup_renv.R           # run from this folder
```

- `renv.lock` ships as a bootstrap that lists only `renv`. The first `Rscript setup_renv.R` installs the packages the
  scripts load (`glmnet`, `data.table`, `dplyr`, `yaml`, `DBI`, `RSQLite`; optional `ACAT` for stage 5, which has an
  internal fallback), snapshots a **full** `renv.lock`, and creates `renv/` and `.Rprofile`. Commit `renv.lock`,
  `renv/activate.R`, `renv/settings.json` and `.Rprofile`; the library itself is git-ignored.
- On a fresh clone with the full lock, the same command restores exactly those versions. `Rscript setup_renv.R --update`
  reinstalls and rewrites the lock.
- Because `.Rprofile` sits in this folder, `Rscript 2_pwas_models.R ...` and `bash run_pwas.sh ...` run from here use the
  renv library automatically. To use another renv project, `export PWAS_RENV_ACTIVATE=/path/to/renv/activate.R`.
- Python with PyYAML (config readers in `run_pwas.sh` and stages 1 and 4) and `plink2` come from your cluster. `run_pwas.sh` picks the first Python that imports `yaml`: `PYTHON_BIN` if set, else 02's `.venv`, `python3`, `python`; stage 4 needs
  [MetaXcan](https://github.com/hakyimlab/MetaXcan) in its own Python environment (`PWAS.association.python_bin`).

## Choices and checks

- **Phenotype.** The residual matrix may have gaps. Each feature is fitted on its own observed samples and nothing is
  imputed; `model.min_common_samples` is the floor (100 for a full cohort, 80 for the small example).
- **Feature → gene.** `feature_mapping.mode: gencode` matches the feature ID to a GENCODE gene ID, the ID without version,
  or the gene symbol (in that order); `mapping_file` is for IDs such as UniProt entry names. The unmapped ones are listed in
  `<prefix>_chr<C>_feature_gene_mapping.txt`. If several features map to one gene the one with most observed samples is kept.
- **GTF.** Gene positions come from `gene` lines; a GTF without them (collapsed gene models) is handled from its
  transcript/exon spans. Stage 2's cis window is centred on the strand-aware TSS.
- **Variants.** Only variants with an rsID enter the models (`require_rsid`), because S-PrediXcan keys on rsID; composite
  IDs such as `rs123;chr22_1000_A_G` are split with `snp_id_separator`. Dosages count the `COUNTED` allele, so `effect =
  COUNTED`, `ref = ALT` and no allele realignment is needed. Variants with missing dosages are dropped (or mean-imputed).
- **Model quality.** `R2_global` is the cross-validated coefficient of determination pooled over all held-out predictions
  (centred, no refit; it can be negative). `r_squared_global` is the correlation of held-out prediction and phenotype.
  Stage 3 keeps a model if `R2_global > min_R2_global` (0.01); `--min-r2-global off` keeps all. Optional filters:
  `--min-pred-perf-r2`, `--max-pred-perf-pval`. `pred.perf.qval` in the DB is a copy of the p-value (inherited from the
  TWAS example), not a q-value.
- **Never meta-analyse across GWAS ancestries that overlap** (a multi-ancestry GWAS contains the single-ancestry
  samples). Stage 5 processes each GWAS name separately; the ACAT p-values of cohorts that share one GWAS are
  correlated, which ACAT tolerates.

## Other contents

- [`example/`](example/): placeholder for a small worked example.
- [`TWAS_GeneExp_Enrichment/`](TWAS_GeneExp_Enrichment/): earlier, separate downstream analysis (KEGG/GO and EnrichR enrichment,
  GSEA input preparation, WGCNA, volcano plots) from another project. It is **not** part of the workflow above, its scripts
  still contain local paths, and the folder holds controlled-access tables that must not be published
  (they are excluded by `.gitignore`). Clean it up or move it before the repository is shared.

## Provenance

Stages 2–5 are adapted from a single-cell TWAS model-building workflow (elastic-net models, PredictDB-compatible
schema) and generalised in 2026-12 by Qing (Leah) Li for molecular phenotypes; the output layout is byte-compatible with
PredictDB/S-PrediXcan.
