# src/ -- CRC proteins 2026 pipeline (VUMC N323 and GTEx N107)

Run in numeric order. Parent stages are `N_`, child modules `Na_`.
Stage 1 is cohort-specific; stages 2, 2a and 3 are shared and read only config keys.
Every path comes from `config/config_crc_protein_vumc.yaml`; nothing is
hard-coded in the scripts.

Stages 1-3 are a single thread. After stage 3 the pipeline forks into two
branches that both read the same residual matrix (`PEER$residuals_file`) and
have no dependency on each other:

```
3_residualize_protein.py          proteins x samples residuals
        |
        +-- 4, 4a, 4b, 5, 6, 7    PWAS  -- cis elastic-net models -> SPrediXcan
        |
        +-- 8, 9                  pQTL  -- tensorQTL cis and trans mapping
```

Run either branch, both, or neither; numeric order holds within a branch only.

| # | Script | Does | Key config keys |
|---|--------|------|-----------------|
| 0 | `0_setup_python_env.sh` | Creates `src/pyenv` (venv) from `requirements.txt`, stages 1-9 including tensorQTL; writes `requirements.lock.txt`, records `peertool.path`. Needs Python >= 3.10; `TORCH_INDEX=` picks the torch wheel | - |
| 1 | `1_preprocess_protein.R` | **VUMC only.** Median-normalise, log2, INT, plus a complete-case copy for stage 2 | `PREPROCESS` |
| 1b | `1b_prepare_gtex.py` | **GTEx only.** Phase A defines the cohort (protein ∩ genotype ∩ EUR) and writes its covariates; phase B reshapes/subsets the already-normalised matrix. Never renormalises | `COHORT_BUILD`, `PREPROCESS` |
| 2 | `2_peer_factors.py` | PEER factors from the complete-case matrix, via `peertool` | `PEER.output_dir`, `PEER.prefix` |
| 2a | `2a_peer_func.py` | Child of stage 2: peertool wrapper + output labelling (not run directly) | - |
| 3 | `3_residualize_protein.py` | Per-protein OLS residuals on covariates + PEER factors, for all proteins | `PEER.residuals_file` |
| 4 | `4_pwas_models.R` | **PWAS.** Cis elastic-net protein prediction models, one chromosome per run | `PWAS` |
| 4a | `4a_pwas_funcs.R` | Child of stage 4 and 5: annotation, protein→gene mapping, .traw reader, glmnet, covariance (not run directly) | - |
| 4b | `4b_genotype_to_traw.sh` | Child of stage 4: `plink2 --export A-transpose` when a cohort's genotype is a pgen/bed set. Both cohorts already have `.traw`, so it is currently a no-op for each; kept for rebuilds | `PWAS.genotype` |
| 5 | `5_pwas_db.R` | Per-chromosome models → `<prefix>_model_summaries.csv`, `<prefix>_cov.txt.gz`, SPrediXcan `<prefix>.db` | `PWAS.output_dir` |
| 6 | `6_spredixcan_pwas.sh` | SPrediXcan: protein model DB × CRC GWAS (EUR, Multi), with `R2_global` merged into each result CSV | `PWAS.association` |
| 7 | `7_pwas_cross_cohort_meta.R` | Cauchy (ACAT) meta of the stage-6 results across cohorts (VUMC × GTEx), one GWAS ancestry at a time | `PWAS.association.output_dir`, `PWAS.model_filter` |
| 8 | `8_qtl_phenotype_bed.py` | **pQTL.** Residual matrix → tensorQTL phenotype BED: protein→gene→TSS, protein sample label→genotype ID | `QTL`, `PWAS.feature_mapping`, `PWAS.sample_map` |
| 9 | `9_qtl_map.py` | **pQTL.** cis nominal + cis permutation + trans, via the shared `LQ_frameworks/QTLS` framework | `QTL`, `GENOTYPE.plink_prefix` |

## Current M2 workflows

From `src`, use [GTEx](hpc_runs/2026-12-17_gtex_protein_m2.md) with `config/config_crc_protein_gtex.yaml`
or [VUMC](hpc_runs/2026-12-10_vumc_protein.md) with `config/config_crc_protein_vumc.yaml`.
The GTEx scripts in this directory retain the historical TF51 settings. Use the
numbered M2 directories for current models.

## Historical commands

VUMC:

```bash
CFG=../01_VUMC_colon_protein/config/config_crc_protein_vumc2.yaml

CFG=../02_GTEx_colon_protein/config/config_crc_protein_gtex2.yaml

bash 0_setup_python_env.sh
source pyenv/bin/activate

Rscript 1_preprocess_protein.R   --config $CFG
python  2_peer_factors.py        --config $CFG --peertool "$(cat peertool.path)"
python  3_residualize_protein.py --config $CFG
```

GTEx (stage 1b replaces stage 1; stages 2 and 3 are identical):

```bash
CFG=../02_GTEx_colon_protein/config/config_crc_protein_gtex.yaml

python 1b_prepare_gtex.py       --config $CFG   # add --build-cohort to rebuild the cohort
python 2_peer_factors.py        --config $CFG --peertool "$(cat peertool.path)"
python 3_residualize_protein.py --config $CFG --min-residual-df 30
```

Add `--dry-run` to stage 1, 2, 4, 8 or 9 to resolve and check inputs without
computing.

PWAS (stages 4-6, identical for both cohorts -- only `$CFG` changes):

```bash
# 4b only when a cohort's genotype has no .traw export yet. Both cohorts have
# one (VUMC dosage_pfile/, GTEx GTEx_N107_export/), so this currently exits
# reporting every chromosome as already present.
bash 4b_genotype_to_traw.sh --config $CFG

# 22 chromosomes as a job array, or one at a time
sbatch sbatch_pwas_models.sh $CFG
Rscript 4_pwas_models.R --config $CFG --chrom 1 [--dry-run]

Rscript 5_pwas_db.R --config $CFG [--min-r2 0.01] [--max-pval 0.05]
bash 6_spredixcan_pwas.sh --config $CFG [--cohort EUR]

# stage 7 is cross-cohort, so it takes BOTH configs at once
Rscript 7_pwas_cross_cohort_meta.R \
  --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml \
  --config ../02_GTEx_colon_protein/config/config_crc_protein_gtex.yaml \
  --output-dir /data/l2_bioinfo1/liq17/CRC_proteins_2026/pwas_cross_cohort_meta

# or submit stages 6 + 7 as one ACCRE job (handles the two conda envs itself)
sbatch sbatch_pwas_asso_meta.sh \
  ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml \
  ../02_GTEx_colon_protein/config/config_crc_protein_gtex.yaml
```

`sbatch_pwas_asso_meta.sh` runs stage 6 for each config under `$PWAS_ASSO_ENV`
(default `spredixcan`) and then stage 7 under `$PWAS_R_ENV` (default `twasguo`),
because MetaXcan needs python and the meta needs R. It refuses to start if that
python env has pandas >= 3, which removed the `errors="ignore"` the MetaXcan
checkout passes to `to_numeric` and is what produced
`Unexpected error: invalid error value specified`. `--only-meta` skips the
association, `--skip-meta` stops after it, `--gwas-cohort EUR` restricts both
stages to one ancestry, and stage 6's own `skip_existing` means a cohort already
written is not recomputed.

pQTL (stages 8-9, identical for both cohorts -- only `$CFG` changes):

```bash
# 8: build the phenotype BED once. Minutes, dominated by parsing the GENCODE GTF.
python 8_qtl_phenotype_bed.py --config $CFG [--dry-run]

# 9: check every input for all 22 chromosomes before committing a long job
python 9_qtl_map.py --config $CFG --mode all --dry-run

# then map. --mode cis = cis_nominal + cis_permutation; all = cis + trans
python 9_qtl_map.py --config $CFG --mode cis
python 9_qtl_map.py --config $CFG --mode cis_nominal      # [--chrom 1]
python 9_qtl_map.py --config $CFG --mode cis_permutation
python 9_qtl_map.py --config $CFG --mode trans            # [--chrom 1]
```

Stage 4 needs R with `glmnet`, `data.table`, `dplyr` and `yaml`; stage 5 adds
`DBI` and `RSQLite`; stage 6 needs the MetaXcan environment (`SPrediXcan.py`).
Stages 8-9 need `tensorqtl` (which pulls in `torch`) and `pyarrow` for the
parquet output; stage 9 runs on CPU but is written for a GPU node, where the
cis scan is roughly an order of magnitude faster.

## Why the stages are split this way

`peertool` cannot accept missing values, so stage 2 estimates the factors on
the complete-case subset (proteins observed in all 323 samples). Stage 3 then
residualises *all* proteins by fitting each one only on its own observed
samples, so a residual is NA exactly where the input was NA. Nothing is
imputed at any point, and peertool's own `residuals.csv` is not used.

## Notes

- `2a_peer_func.py` is loaded by path, not `import`: a Python module name
  cannot start with a digit.
- `RNA_peer/process_peer_gtex.py` is the superseded GTEx script; stage 1b + 2 + 3
  replace it.
- The GTEx N107 cohort is colon protein ∩ genotype ∩ EUR ancestry (`RACE == 3`),
  not "donors that have covariates". Phase A of stage 1b writes the subject list;
  phase B uses it when present and refuses if it disagrees with the covariates
  file. Phase A reads four GTEx/dbGaP resource files and is skipped once its
  outputs exist, so routine reruns stay cheap.
- GTEx carries 17.3% missing against 107 samples, so `--min-residual-df` matters
  there: 462 proteins have fewer observations than the ~23 design parameters and
  cannot be fitted at all. Stage 3 reports every skipped feature by name.
- `pyenv/` and `__pycache__/` belong in `.gitignore`; commit `requirements.txt`
  and `requirements.lock.txt`.

## PWAS (stages 4-6)

Adapted from `src/twas_example/`, which builds cell-type scTWAS models. The
differences are forced by the phenotype being bulk colon protein:

- **No cell types.** One model set per cohort, so the `<CT_index>` argument and
  the tissue/cell-type tables are gone; stage 4 takes `--chrom` only.
- **Protein → gene.** A protein needs a gene before a cis window exists. VUMC
  protein IDs are UniProt entry names (`KV37`), resolved through
  `ProteinName_MapToEnsembl_20250122.tsv` keyed `KV37_HUMAN`
  (`feature_mapping.mode: mapping_file`); GTEx features are gene symbols and
  resolve against GENCODE directly (`mode: gencode`). Either way the mapped ID
  is matched exact → version-insensitive → symbol, and every chromosome writes
  a `*_feature_gene_mapping.txt` audit. When two proteins map to one gene the
  one with more observed samples wins, ties broken by feature ID.
- **SNP annotation from the `.traw`.** Dosages count `COUNTED`, so
  `effect = COUNTED` and `ref = ALT` are already in the file and no external
  annotation or allele realignment is needed. The example's external-annotation
  path (`snp_annotation`) was removed: it only ever supplied ref/effect/pos, it
  could not restrict which variants enter a model, and a path written into its
  `source` enum silently produced unrestricted models.
- **Composite variant IDs.** The GTEx export writes
  `rs1266430702;chr10_11404_G_C` in the `SNP` column. `snp_id_separator: ";"`
  with `snp_id_rsid_field: 1` / `snp_id_varid_field: 2` splits it in memory:
  the rsID goes into the weights (SPrediXcan keys on it) and the GTEx varID
  becomes the internal cis/covariance key. No rewritten copy of the `.traw` is
  needed. Variants whose rsID field is `.` are dropped by `require_rsid` and
  counted in the log; if *no* ID looks like an rsID the run stops with a
  message naming these keys, rather than silently emptying the model space.
  VUMC's `.traw` carries bare rsIDs, so the keys are left unset there.
- **Peak filter optional.** The example required a scATAC peak rsID list;
  `snp_filter_rsid_file` is unset in the base configs, so the model space is all
  cis SNPs; `config_crc_protein_*2.yaml` set it to the 51-TF occupancy table
  (`CRC_51TFs_EUR1218K.occupancy.tsv`) with `snp_filter_rsid_column: SNP`, since
  the rsID sits in a named column rather than column 1. This allow-list is now
  the ONLY way to change the model SNP space.
- **Per-protein cross-validation folds.** A protein residual may be NA, so each
  protein is fitted on its own observed subjects and its folds are built on that
  subset. Nothing is imputed, and the model summaries carry an `n_samples`
  column. With the default complete-case residual matrices there are no gaps,
  so this only matters if `residuals_file` is pointed at a gapped matrix.
- **Unchanged downstream.** The `*_model_summaries.txt` / `*_weights.txt` /
  `*_covariances.txt` layout and the SQLite `extra`/`weights` schema are the
  example's, so SPrediXcan and the existing TWAS summarisation scripts
  (`Annotate_CauchyMeta_NL.py`, `Summarize_*.R`) read PWAS output as-is.
- Variants monomorphic within a protein's observed subset are dropped before
  glmnet, whose standardisation would otherwise divide by zero. MAF is applied
  once per chromosome over all common subjects, not per protein.

### Which performance column to report

All of them are computed from the same held-out predictions (`fit.preval` at
the selected lambda); they differ in the denominator and in whether the
prediction may be rescaled before scoring.

| Column | Definition | Use |
|---|---|---|
| `R2_global` | `1 - sum((y-yhat)^2) / sum((y-mean(y))^2)`, pooled over all held-out predictions | **The cross-validated coefficient of determination.** Report this. Can be negative |
| `cv_R2_centred_avg` / `_sd` | the same statistic within each fold, then mean and SD across folds | Spread of the above. Folds hold ~n/10 subjects, so it is noisy and biased low -- use for error bars, not as the headline |
| `pred_perf_R2` | `summary(lm(y ~ yhat))$r.squared`, i.e. `cor(y, yhat)^2` | Correlation only, invariant to scale/offset, so always >= `R2_global`. Kept because MetaXcan and published PredictDB models filter on it |
| `r_squared_global` | `cor(y, yhat)` | Despite the name, the correlation *r*, not r-squared. Signed, so it exposes a model that predicts backwards |
| `cv_R2_avg` / `cv_R2_sd` | per fold `1 - RSS/sum(y^2)`, **uncentred** denominator | PredictDB legacy, kept for comparability with the TWAS models. Not a coefficient of determination; runs optimistic |
| `in_sample_R2` | full-data refit at the best lambda | Optimistic, not held out |

**Model selection.** `5_pwas_db.R` keeps a protein model -- and therefore
carries it into the SPrediXcan association -- only when `R2_global > 0.01`, the
cross-validated coefficient of determination. Config key and flags are named
after the column each one acts on:

| Threshold | Column | Default |
|---|---|---|
| `PWAS.model_filter.min_R2_global`, or `--min-r2-global <x>` / `off` | `R2_global` (strictly greater) | 0.01, applied always |
| `--min-pred-perf-r2 <x>` | `pred_perf_R2` (>=) | off |
| `--max-pred-perf-pval <x>` | `pred_perf_pval` (<=) | off |

The former names (`min_cv_r2`, `--min-cv-r2`, `--min-r2`, `--max-pval`) are
rejected with a message pointing at the replacement, so an old config or command
line fails loudly instead of silently falling back to the default.

Not every column reaches the model DB. The `extra` table carries `gene`,
`genename`, `pred.perf.r2`, `pred.perf.pval`, `pred.perf.qval`,
`n.snps.in.model`, `R2_global`, `r_squared_global`, `r.global`, `n_samples`,
`cv_R2_centred_avg` and `cv_R2_centred_sd` -- the first six are the names
SPrediXcan expects, so `pred_perf_R2`/`pred_perf_pval` appear there as
`pred.perf.r2`/`pred.perf.pval`. `cv_R2_avg`, `cv_R2_sd` and `in_sample_R2`
stay in the per-chromosome `*_model_summaries.txt` only; join on `gene` if you
need them. `6_spredixcan_pwas.sh` merges `R2_global` and `r_squared_global`
into each association CSV, so those two thresholds can also be applied after the
association step without rebuilding anything.

### Cross-cohort meta (stage 7)

`7_pwas_cross_cohort_meta.R` is the PWAS port of
`twas_example/Genes_CauchyMeta_NL_cohort_fixed.R`. It takes one `--config` per
cohort plus `--output-dir`, reads
`<association.output_dir>/<model_prefix>.<GWAS>.PWAS.csv` for each, keeps models
above `model_filter.min_R2_global`, resolves duplicate genes by smallest
p-value, outer-joins on `gene`, and sets `META_P` from ACAT over whichever
p-values a protein has. Output per GWAS ancestry:
`PWAS_CauchyMeta.<GWAS>.csv` plus one `PWAS_CauchyMeta.summary.csv`.

- **Each GWAS ancestry is meta-analysed separately and never combined.** Multi
  contains the EUR samples, so an ACAT across the two would inflate
  significance; the script only meta-analyses across *cohorts*, and only over
  GWAS names present in every config.
- Columns mirror the TWAS output so the existing summarisation scripts apply:
  `META_P`, `META_P_BH`, `META_SOURCE`, `P driven`, `PWAS_zscore_direction`,
  `n_cohorts`, then `pvalue_/zscore_/R2_global_/effect_size_/n_snps_used_` per
  cohort label (the label is the config's `COHORT`).
- Uses the `ACAT` package when installed
  (`devtools::install_github("yaowuliu/ACAT")`) and otherwise an identical
  equal-weight implementation of the same formula; the run logs which. Either
  way p = 0 and p = 1 are clamped into the open interval rather than dropped,
  and a protein present in one cohort only keeps that cohort's p-value.
- ACAT is the conservative choice when cohorts may share samples. For two
  genuinely independent cohorts a sample-size-weighted z-score meta has more
  power, so consider reporting that as a sensitivity analysis.

## pQTL (stages 8-9)

Phenotype is `PEER$residuals_file` -- the same stage-3 matrix the PWAS branch
models, 5,335 complete-case proteins × 323 samples. Genotype is
`GENOTYPE$plink_prefix`, one PLINK2 pgen set per chromosome.

### The shared framework is imported, not copied

The tensorQTL calls live in `/data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/qtls.py`
and are **used unmodified**. Stage 9 adds `QTL$framework_dir` to `sys.path` and
calls:

| From the framework | Used for |
|---|---|
| `run_cis_qtl()` | `--mode cis_nominal` |
| `run_trans_qtl()` | `--mode trans` |
| `load_genotype_chr()` | genotype loading in the permutation pass, so both cis passes read genotypes identically |
| `annotation.get_gene_annotation()` | GTF parsing in stage 8 |

What is *not* in the framework and therefore lives here:

- **The phenotype BED (stage 8).** `phenotype.expr_to_bed_tss()` assumes the
  matrix is already keyed by Ensembl gene ID. VUMC proteins are UniProt entry
  names (`KV37`) and the columns are protein sample labels, so protein→gene,
  gene→TSS and sample-label→genotype-ID all have to happen first.
- **The cis permutation pass.** The framework runs `cis.map_nominal` only, so
  `cis.map_cis` is called from `9_qtl_map.py` directly.

Changing `QTL$framework_dir` is the only edit needed if the framework moves.

### Stage 8, and why the TSS moved by one base

Protein→gene reuses `PWAS$feature_mapping` -- the same table and the same
exact → version-insensitive → symbol resolution order as stage 4 -- so the two
branches cannot disagree about which gene a protein belongs to. Sample columns
are renamed through `PWAS$sample_map`, because tensorQTL matches phenotype to
genotype by column name. Every protein, mapped or not, is written to
`*.bed_feature_map.tsv` with the reason, the same audit stage 4 produces.

GTF coordinates are 1-based inclusive, BED is 0-based half-open, and
`read_phenotype_bed()` takes the BED `end` as the TSS. For a TSS at 1-based
position P, stage 8 writes `start = P-1, end = P`, so the phenotype position
comes back as exactly P -- the GTEx/tensorQTL convention. The framework's
`annotation.get_tss_table()` writes `start = P, end = P+1`, i.e. a position of
P+1. That 1 bp shift is immaterial inside a 1 Mb window but would put the
cis-window edges and any distance column one base off the GTF, so stage 8
derives the interval itself and reuses only the GTF *parser*. This is the one
place where the new code deliberately does not match the shared framework.

### Why no covariates

tensorQTL is given **no covariates**, in either cis pass or trans. The
phenotype is already a residual: stage 3 regressed out the known covariates and
the PEER factors per protein. Passing the same design again would remove the
same variance twice, shrinking effect sizes and overstating residual degrees of
freedom.

`run_cis_qtl()` / `run_trans_qtl()` in the framework read `covariates_file` and
then never pass it to tensorQTL. That is the right behaviour here, but it is
silent, so stage 9 prints the file it is *not* using. `QTL$covariates_file` is
kept for provenance only.

If `QTL$phenotype_file` is ever repointed at a non-residual matrix, pass
`--covariates` to feed the design to the permutation pass. The framework's
nominal and trans runners would still ignore it -- fixing that means editing
`qtls.py`, which this pipeline does not do.

### Outputs

All under `QTL$output_dir`, prefixed `QTL$prefix`:

| File | From | Contents |
|---|---|---|
| `<prefix>.cis_qtl_pairs.<chr>.parquet` | `--mode cis_nominal` | every protein × cis-variant pair within the window |
| `<prefix>.cis_qtl.txt.gz` | `--mode cis_permutation` | one row per protein: top variant, beta-approximated empirical p-value, `qval` |
| `<prefix>.trans_qtl_pairs.<chr>.parquet` | `--mode trans` | trans pairs below `pval_threshold`, cis-proximal pairs already removed |
| `<bed stem>.bed_feature_map.tsv` | stage 8 | protein → gene → TSS audit, including unmapped proteins |

**q-values are calibrated once, across all chromosomes.** The permutation pass
concatenates the per-chromosome `map_cis` results before calling
`calculate_qvalues`; calibrating per chromosome would give 22 incomparable FDR
thresholds.

### trans: `load_mode` and what the framework docstring warns about

`run_trans_qtl()` concatenates every chromosome into one genotype matrix before
mapping, and its docstring warns that looping per chromosome "is not valid
trans-QTL mapping". With `return_sparse=True` that warning does not apply to
the nominal pair output: the statistic for a variant-phenotype pair depends
only on that variant, that phenotype and the sample set, and the MAF filter is
applied per variant. Chunking the variants therefore returns the same pairs,
and `QTL$trans.load_mode: per_chrom` calls the framework function once per
chromosome -- unmodified, with a single-element chromosome list -- so peak
memory is one chromosome instead of the genome. Each call writes its own
`trans_qtl_pairs.<chr>.parquet`, so nothing collides.

The warning *would* apply to anything that pools across variants, i.e. a
genome-wide permutation or an empirical null for trans. Neither is computed
here. Set `load_mode: all` on a high-memory node to reproduce the framework's
original single-matrix shape.

### Before the first run

1. **Genotype format.** `GENOTYPE$plink_prefix` previously ended in `.traw`,
   which tensorQTL cannot read -- it needs the `.pgen`/`.pvar`/`.psam` triplet.
   The key now stops at `...chr{chrom}.GT` and stage 9 refuses to start if it
   sees a `.traw` suffix. The `.traw` itself is untouched; stage 4 still reads
   it through `PWAS$genotype.traw_template`. **This path is unverified** --
   `dosage_pfile/` is not synced locally. Run
   `python 9_qtl_map.py --config $CFG --mode all --dry-run` first: it stats all
   66 files and names anything missing. If only the `.traw` exists, build the
   pgen set once with `plink2 --make-pgen`.
2. **`chrom_style` must stay `chr`.** `run_cis_qtl()` masks phenotype positions
   with a hardcoded `f"chr{chrom_num}"`, so a BED with bare numeric
   chromosomes silently matches nothing. The BED and the `.pvar` must use the
   same style; stage 9 errors rather than letting cis return zero rows.
3. **Two version-sensitive calls**, both reported clearly at runtime rather
   than failing obscurely:
   - `trans.filter_cis()` is called by the framework with
     `phenotype_pos_df.T.to_dict()`. Current tensorQTL expects a DataFrame
     there. If trans aborts inside `filter_cis`, that one line in `qtls.py` is
     the cause -- it is the only change the framework would need, and it is
     deliberately left to you rather than made here.
   - `calculate_qvalues()` needs the R `qvalue` package through `rpy2`. When it
     is unavailable, stage 9 falls back to Benjamini-Hochberg on `pval_beta`
     and names the column `pval_beta_bh` instead of `qval`, logging that it did
     so. Check the log line before reporting an FDR.

None of stages 8-9 has been executed against the real matrices; they are
syntax-checked only, and the config they read has been parsed and
cross-checked against the PWAS keys (`cis_window` and `seed` match
`PWAS$model`).
