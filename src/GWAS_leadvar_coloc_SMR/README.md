# CRC GWAS lead variants and protein QTLs on ACCRE

Run one Slurm job for **VUMC and GTEx together** from `PWAS_SpatialPro_CRC/src`.
Choose the discovery mode before submitting. Both modes run regional tensorQTL,
colocalization and SMR/HEIDI for the significant associations.

| Discovery mode | Starting inputs for `--start prepare` | Output under `data/xQTLs_Genes/Protein_QTLs/` |
| --- | --- | --- |
| `meta` | Full stage 01 regression tables and logs from both cohorts | `Meta_ACAT/EUR_plus_additional_Multi/` with one combined result |
| `cohort` | Stage 01b cis and trans Bonferroni tables from each cohort | `Cohort_followup/` with separate cohort results |

Use `--start lm` to regenerate the inputs inside the chosen output directory.
The wrapper preserves the existing `VUMC/` and `GTEx/` input directories.
[Submit on ACCRE](#submit-on-accre) | [Expected outputs](#expected-output-directory) |
[Direct cohort commands](#direct-cohort-commands) | [Coloc](#regional-coloc) |
[SMR/HEIDI](#regional-smr-and-heidi) | [Workflow checks](#workflow-checks)

## Workflow and configuration

[acat.yaml](acat.yaml) assigns [VUMC](../config/config_crc_protein_vumc.yaml)
to cohort1 and [GTEx](../config/config_crc_protein_gtex.yaml) to cohort2.
Protein is the configured production analysis. See the [ACCRE guide](../hpc_runs/leadvar_acat.md)
for package installation and requirements for other traits.

1. **Regression.** Stage 01 tests lead variants against residual protein
   abundance. For each cohort, meta discovery reads
   `Protein_EUR_leadvar_protein_lm.csv` and `Protein_Multi_leadvar_protein_lm.csv`
   with matching `.log` files. The logs must agree with the chromosome set and row counts.
2. **Discovery.** In meta mode, match the same variant and protein feature,
   harmonize beta to the GWAS effect allele and retain the two-sided P values.
   Shared tests use equal-weight ACAT regardless of direction. Single-cohort
   tests keep their original P value. Each valid test counts once toward
   `0.05 / n_tests` within each GWAS list and cis/trans class. Cohort mode
   uses each cohort's own stage 01b discoveries.
3. **Regional follow-up.** For a shared meta hit, use the cohort with the smaller
   original P value. VUMC wins exact ties by default. For a single-cohort hit,
   use that cohort. Stage 01c extracts the selected phenotypes, then tensorQTL
   generates regional statistics for coloc and SMR/HEIDI.
4. **Evidence.** Coloc support requires `PP.H4 > 0.8`. SMR/HEIDI support requires
   `p_SMR < 0.05 / n_SMR` and `p_HEIDI > 0.05`. Meta mode counts completed
   finite SMR tests across both GWAS lists, classes and selected cohorts.
   The SMR frequency difference limit is 0.20 per SNP, with a 10% exclusion
   proportion limit. Failed and skipped associations retain their statuses.

### EUR and additional Multi leads

Both protein YAMLs reference the same full `CRC_238signals_plus_additional_EUR_MULTI_loci.csv`.
The protein meta workflow uses `analyses.Protein.lists` in `acat.yaml`.
The panel name selects the GWAS statistics for harmonization and follow-up.
The original discovery ancestry of the 238 published signals is unspecified.

| Panel | Catalogue sources | Leads before genotype and P-value QC |
| --- | --- | ---: |
| EUR | `PMID38670944_238signal` (238) and `EUR_additional` (20) | 258 |
| Multi | `MULTI_additional` only | 17 |

The local catalogue contains 275 unique rsIDs. The nearest Multi lead to a
primary lead is 600,756 bp away. The ACCRE check rejects unknown labels and
counts inconsistent with `lead_partition.expected_sources`.

The split is computed on the entire catalogue before checking genotype coverage
or filtering P values. EUR takes precedence over Multi at the same position or
within `overlap_bp` (default 500,000 bp between leads on the same chromosome,
inclusive). This configurable distance is a proxy for locus overlap. It does
not estimate LD or collapse multiple independent leads within the EUR panel.
Review the counts from `--start check` and the nearest-EUR distances in
`lead_assignment.csv`. The per-list Bonferroni denominators are recomputed
from all valid retained tests. Existing cohort results are unaffected.

Start with `reuse` for the previous full run, `prepare` for full stage 01 files,
or `lm` to regenerate regressions. A merge of the earlier union
results cannot recompute discovery. To resume an earlier union run, use its
saved `--config ../data/xQTLs_Genes/Protein_QTLs/Meta_ACAT/settings/analysis.yaml`.

## Submit on ACCRE

Run these commands from the CRC checkout. The [Slurm script](../hpc_runs/sbatch_leadvar_acat.sh)
requests account `l2_bioinfo1`, 8 CPUs, 96 GB and 3 days. It loads the modules
and activates the environment inside the job. For the interactive check,
load the same environment first.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
module load python/3.12.4 arrow/25.0.0 r/4.5.0
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
export R_LIBS="$PWD/.acat-library${R_LIBS:+:$R_LIBS}"
Rscript -e 'for (p in c("ACAT","data.table","yaml","R.utils","arrow","coloc")) stopifnot(requireNamespace(p, quietly=TRUE))'
"${PLINK2_BIN:-plink2}" --version
test -x "${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}" || echo "Set SMR_BIN before submission"
"${TENSORQTL_PYTHON:-$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python}" -c 'import tensorqtl, pyarrow, pgenlib'
```

Resolve missing dependencies before submission. Choose **one** starting point
for a run. Both `prepare` and `lm` require an empty or absent output directory.
Archive a previous run before starting over, or resume it as described below.

### Reuse the previous unrestricted ACAT run

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start reuse
```

This mode requires the original `Meta_ACAT/settings/` and unchanged input data.
It checks the saved settings, reads all four unfiltered `Protein_*_meta.csv.gz`
files and verifies their sizes in rows against `discovery_summary.csv`. If a
table is absent it uses the original full stage 01 regressions instead.
Each panel and class receives a new Bonferroni denominator. Only completed
coloc and SMR results matching the GWAS release, variant, class, feature,
selected cohort and native ID are reused. A missing HEIDI P stays missing.

`selected.csv` contains all discoveries. `reused_evidence.csv` holds matches
when available. `plan.txt` and cohort folders cover only pending tests.
The job recalculates SMR support and validates the final files automatically.
To repeat validation alone, submit the same command with `--start validate`.
If inputs have changed, use a fresh discovery instead.

### A. Meta-analysis from complete regression files

The check reads the lead catalogue and regression headers. Use an interactive compute node
with sufficient memory. The job submits only if the check passes.

```bash
bash GWAS_leadvar_coloc_SMR/run_leadvar_acat.sh --analysis Protein --discovery meta --start check &&
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start prepare
```

### B. Meta-analysis from scratch

Use this if full regression tables or matching logs are missing.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start lm
```

### C. Separate cohort discoveries

This uses existing stage 01b hits. Change `prepare` to `lm` to regenerate both
the regression and Bonferroni tables within `Cohort_followup/full_lm/`.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery cohort --start prepare
```

### Monitor or resume

```bash
squeue -u "$USER" -n crc_acat
ls -lt crc_acat-*.out crc_acat-*.err
```

Logs are written to `src/crc_acat-<jobid>.out` and `src/crc_acat-<jobid>.err`.
After the job stops, reuse its mode, YAML and saved `plan.txt`. Choose the
earliest stage needed. Each option continues through the final merge.

| `--start` | Required existing results |
| --- | --- |
| `tensorqtl` | Selection plan, generated YAMLs and selected hit tables |
| `coloc` | Regional tensorQTL parquet files |
| `smr` | Regional statistics and completed coloc results |
| `collect` | SMR manifests, run-status tables and per-task results |
| `merge` | Coloc CSVs and collected SMR/HEIDI results |

For example, to recollect SMR and rebuild the meta results without rerunning SMR,
submit the following job. Use `--start merge` if collection is already complete.
SMR preparation rejects existing LD/BESD products.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start collect
```

## Expected output directory

The parent is derived from the two configured `Protein_QTLs.lm_outdir` paths.
Braces denote alternatives. A cohort follow-up directory appears only when
that cohort has selected hits. The `full_lm/` directory appears only with `--start lm`.

```text
/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/xQTLs_Genes/Protein_QTLs/
├── GTEx/                                     existing input
├── VUMC/                                     existing input
├── Meta_ACAT/EUR_plus_additional_Multi/
│   ├── lead_assignment.csv
│   ├── settings/
│   ├── full_lm/{VUMC,GTEx}/
│   ├── Protein_{EUR,Multi}_feature_mapping.csv
│   ├── Protein_{EUR,Multi}_allele_qc.csv
│   ├── Protein_{EUR,Multi}_{cis,trans}_meta.csv.gz
│   ├── Protein_{EUR,Multi}_{cis,trans}_meta_BFsig.csv
│   ├── discovery_summary.csv
│   ├── selected.csv
│   ├── plan.txt
│   ├── {VUMC,GTEx}/
│   │   ├── followup.yaml
│   │   ├── Protein_{cis,trans}_BFsig.csv
│   │   ├── Protein.pheno.txt.gz
│   │   ├── Protein.trans_qtl_pairs.parquet
│   │   ├── coloc/Protein_{cis,trans}_BFsig.coloc.csv
│   │   └── SMR_HEIDI/
│   │       ├── SMR_HEIDI.Protein.cis_and_trans.manifest.tsv
│   │       ├── SMR_HEIDI.Protein.cis_and_trans.run_status.tsv
│   │       └── SMR_HEIDI.Protein.cis_and_trans.SMR_HEIDI.results.tsv
│   ├── Protein_meta_BFsig.coloc_smrheidi.csv
│   └── Protein_meta_BFsig.coloc_smrheidi.summary.csv
└── Cohort_followup/
    ├── settings/
    ├── full_lm/{VUMC,GTEx}/
    ├── plan.txt
    └── {VUMC,GTEx}/                          same regional files as above
        ├── Protein_cis_trans_BFsig.coloc_smrheidi.csv
        └── Protein_cis_trans_BFsig.coloc_smrheidi.summary.csv
```

### Inspect the meta-analysis

From `src/`, check the discovery denominators, final support counts and first
two associations. Use `selected.csv` to trace the chosen cohort and native
feature ID. For missing SMR evidence, inspect that cohort's manifest and
`run_status.tsv` before interpreting the support flags.

```bash
out=../data/xQTLs_Genes/Protein_QTLs/Meta_ACAT/EUR_plus_additional_Multi
cat "$out/discovery_summary.csv"
cat "$out/Protein_meta_BFsig.coloc_smrheidi.summary.csv"
head -n 3 "$out/Protein_meta_BFsig.coloc_smrheidi.csv"
```

## Direct cohort commands

Run from `src/` after M2 stage 5. **Direct calls can overwrite existing
results in the original cohort YAML paths.** Use the Slurm workflow above
for isolated outputs. The example runs GTEx through coloc. Change `gtex`
to `vumc` for VUMC.

Stage 01b corrects separately by GWAS cohort and cis/trans class. The regional
wrapper tests variants passing the 0.01 MAF filter in the union of significant
proteins' lead windows. Coloc then uses each lead's own 500 kb flanks.

```bash
set -euo pipefail
D=GWAS_leadvar_coloc_SMR
args=(--config config/config_crc_protein_gtex.yaml --analysis Protein)
Rscript "$D/01_LeadVariants_Profile_lm_complete.R" "${args[@]}"
Rscript "$D/01b_LeadVariants_BF_significant.R" "${args[@]}"
bash "$D/run_bf_qtls.sh" "${args[@]}"
Rscript "$D/coloc.R" "${args[@]}"
```

For PWAS-selected genes, use [gene-centered coloc and SMR](../Omics_coloc_SMR/README.coloc.md)
with M2 stage 6 nominal cis pairs. That workflow does not require this screen.

## Regional coloc

### Logging and troubleshooting

Coloc requires `data.table`, `yaml`, `arrow`, `coloc` and `R.utils` for gzipped text.

The script reports timestamped startup, each package load, task-table reads,
parquet-reader creation, QTL scan counts (first batch and then
approximately every 10 seconds between batches), GWAS reads and each test status.
Long individual file reads or Arrow calls cannot emit intermediate batch messages.
If the `coloc.R started` message never appears, R is still in startup or has not
reached this script. If only a package-loading message appears, that package has
not finished loading. Coloc does not read a GTF. The renv out-of-sync notice
alone does not locate a slow step.

To rerun VUMC coloc and capture both stdout and stderr, run this from `src/`.

```sh
set -o pipefail
Rscript GWAS_leadvar_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml --analysis Protein 2>&1 | tee coloc.Protein.log
```

### Regional inputs and matching

`--analysis Protein` selects `Protein_QTLs`. Every row of `lm_cis` and `lm_trans`
is tested against the GWAS dataset whose `GWAS_SS` name
matches that row's `GWAS_cohort` (EUR or Multi). Coordinates come from
`GWAS_CHR`/`GWAS_BP`, when present, otherwise `GWAS_ID`. Both GWAS and QTL
variants are restricted to lead position +/- `lm_flank_bp`, with the lower
bound clipped to 1. With a 500,000 bp flank, the span is 1,000,000 bp
(1,000,001 positions when both endpoints are counted).

Both task lists read `tensorqtl_gwasloci_trans_parquet`, which accepts a parquet
file, directory of parquet files, or a tensorQTL prefix. Prefixes resolve to
`.trans_qtl_pairs.parquet`, then `.trans_qtl_pairs.txt.gz`. Parquet is streamed
in batches, retaining only candidate genes and regions. Text is read in memory.
Task `gene_id` is matched directly to QTL `phenotype_id`; Ensembl version
suffixes are normalized, while gene symbols (including dots) are preserved.
No GTF is required or read by coloc. The log reports how many genes
have regional QTL data and lists those without a match in the requested regions.

QTL beta/SE/P columns can be `b`/`b_se`/`pval` or
`slope`/`slope_se`/`pval_nominal`. TensorQTL variant IDs may use
`rsID;chr_pos_REF_ALT`, `rsID;chr:pos:REF:ALT`, or coordinates alone.
GWAS columns are `RSID`, `A1`, `A2`, `BETA`, `SE`, `P`, plus
`SNP_CHR_POS`, `POS`, or `BP`. Positions and alleles must match; strand
complements and beta sign flips are handled, and strand-ambiguous SNPs dropped.

### Sample sizes and results

Coloc uses supplied beta and SE squared, case/control GWAS and quantitative
protein abundance, with default priors and at least 50 overlapping SNPs. CRC case
counts are read from the matching `GWAS_SS` entry selected
by each task's `GWAS_cohort`. `N_case`, `N_control`, and `N_total` are required,
must be positive, and must satisfy `N_total = N_case + N_control`. Coloc receives
`N = N_total` and `s = N_case / N_total`. Outputs record these as
`coloc_gwas_N_case`, `coloc_gwas_N_control`, `coloc_gwas_N_total`, and
`coloc_gwas_s`, including skipped or failed rows. These are cohort-level counts,
not the per-variant GWAS `N` values. `coloc.qtl_sdY: 1.0` is
explicitly configured for the VUMC inverse-normalized protein phenotype;
change this if the tensorQTL effect sizes refer to another phenotype scale.

Outputs preserve input row order and columns, adding coordinates, SNP counts,
PP.H0 through PP.H4, and `coloc_status`. They are written under
`Protein_QTLs.lm_outdir/coloc` as `Protein_EUR_Multi_cis_BFsig.coloc.csv` and
`Protein_EUR_Multi_trans_BFsig.coloc.csv`. Override the directory with
`Protein_QTLs.coloc.output_dir`. Existing files at those paths are overwritten.

### Missing regional statistics

The trans source must contain dense statistics for the requested genes and
regions (use tensorQTL `--pval_threshold 1`). Standard tensorQTL trans output
excludes nearby cis pairs. The script does not fabricate these pairs or
redirect cis rows to another source: missing regions are reported as
`no_qtl_variant_in_window` or `too_few_overlap_snps`. Use a QTL source that
includes the requested cis regions to obtain coloc estimates for those rows.
Per-row computation errors are saved in `coloc_status` and cause a nonzero
exit after outputs are written; input/read errors stop immediately.

## Regional SMR and HEIDI

Coloc and SMR/HEIDI use the same task tables, GWAS selection, regional QTL
source, feature matching, lead windows and allele harmonization. Neither regional
step reads a GTF. Choose one of the following commands for VUMC.

```sh
# Prepare inputs only (requires data.table, yaml, arrow and plink2):
Rscript GWAS_leadvar_coloc_SMR/GWAS_leadvar_SMR_HEIDI_inputs.R --config config/config_crc_protein_vumc.yaml --analysis Protein
# Prepare inputs and execute SMR/HEIDI:
bash GWAS_leadvar_coloc_SMR/GWAS_leadvar_run_SMR_HEIDI.sh --config config/config_crc_protein_vumc.yaml --analysis Protein
```

Use YAML for input preparation. To rerun an existing manifest, pass its path as the only argument to `GWAS_leadvar_run_SMR_HEIDI.sh`.
Protein preparation writes one manifest per cis/trans list and a combined manifest
under `Protein_QTLs.lm_outdir/SMR_HEIDI`. Override this with
`Protein_QTLs.smr.output_dir`. A prepared task has a GWAS `.ma`, a pQTL `.esd`,
a probe `.flist`, an rsID SNP list and a harmonization QC table. Original task
columns, lead coordinates, region bounds and instrument are retained in manifests.
Duplicate input rows receive separate task directories. Existing BESD/LD products
require a fresh output directory when preparing again, to prevent stale reuse.

The combined SMR TSV keeps one row per manifest task. Check `run_status`,
`message`, `log_file` and `smr_file` for skipped tasks and failures. The
01d merge carries these fields into the association CSV. Only completed tests
with finite SMR P values count toward Bonferroni correction. When none are
available, `n_tests` is zero and `BF_cutoff` is NA.

### Recollect existing cohort results

To rebuild from saved outputs on ACCRE, run the following from `src/`.
This replaces the combined TSV and merged CSVs without running SMR or PLINK.
The original manifest, run-status TSV and referenced raw results must still
be accessible. Use the actual manifest path if the output directory changed.

```bash
D=GWAS_leadvar_coloc_SMR
for cohort in GTEx VUMC; do
    dir="../data/xQTLs_Genes/Protein_QTLs/$cohort/SMR_HEIDI"
    bash "$D/GWAS_leadvar_run_SMR_HEIDI.sh" --collect-only \
        "$dir/SMR_HEIDI.Protein.cis_and_trans.manifest.tsv" &&
    Rscript "$D/01d_LeadVariants_BF_significant_coloc_smrheidi.R" \
        --config "config/config_crc_protein_${cohort,,}.yaml" --analysis Protein
done
```

### Instrument and LD reference

The instrument is the harmonized regional SNP with the smallest pQTL P value.
Both cis and trans probes are placed at the GWAS lead position, so
`--cis-wind = ceiling(lm_flank_bp / 1000)` covers the chosen region even when
the gene is elsewhere. The actual gene ID and original annotations are retained.

HEIDI LD for Protein comes from the top-level YAML settings `smr_ld_eur` and
`smr_ld_all`, selected by each task's `GWAS_cohort`. These are chromosome-specific
BED/BIM/FAM prefixes. The literal `${chrom}` (or `{chrom}`) is replaced in R.
For the CRC/VUMC config the templates are:

```yaml
smr_ld_eur: /data/l2_bioinfo1/liq17/LQ_references/1KG_hg38/EUR/processed/chr${chrom}.EUR.clean
smr_ld_all: /data/l2_bioinfo1/liq17/LQ_references/1KG_hg38/ALL/processed/chr${chrom}.ALL.clean
```

Unknown cohorts and missing reference files stop preparation before the QTL scan.
There is no fallback to VUMC genotypes or the pre-extracted GWAS-locus genotypes.
The manifest records `bfile_prefix`, `ld_format=bfile`, and `ld_cohort`.
The runner extracts each task's harmonized regional SNPs from the chosen source;
BED-source task references are rebuilt on each runner invocation. Legacy
manifest-only runs with `pfile_prefix` still support PGEN references.
PLINK2 computes allele frequencies separately for each cohort/chromosome from this
reference for missing QTL `af` or GWAS `FRQ`, with allele orientation aligned
to GWAS A1. The QC table records the source frequencies and the manifest counts
GWAS frequency substitutions. Only SNPs present at compatible positions/alleles
in the selected panel can be instruments or HEIDI candidates. Missing GWAS `N`
is written as `NA`, without borrowing sample sizes from CRC analyses.

### SMR settings

Optional settings under `Protein_QTLs.smr` are `min_overlap_snps` (3), `batch_size`
(250000), `peqtl_smr` (5e-8), `peqtl_heidi` (1.57e-3), `heidi_mtd` (1),
`heidi_min_m` (3), `heidi_max_m` (20), `ld_lower_limit` (0.05),
`ld_upper_limit` (0.9), `maf` (0.01), `diff_freq` (0.20), `diff_freq_prop` (0.10),
`thread_num` (8), and `plink2_bin` (`plink2`). Runner executable overrides are
`RSCRIPT_BIN`, `PLINK2_BIN`, and `SMR_BIN`. `PLINK2_BIN` also overrides
`smr.plink2_bin` during frequency preparation. Dense QTL statistics are required
for meaningful HEIDI tests as well as coloc.

## Workflow checks

The [standalone protein report](../reports/01e_crc_protein_results.R) reads
historical cohort results from `SMR_HEIDI_10pct`. It is separate from ACAT.

Run the [workflow checks](../tests/leadvar/) from `src` with the ACAT package installed.

```bash
Rscript tests/leadvar/test_collect_smr.R
Rscript tests/leadvar/test_coloc_sample_sizes.R config/config_crc_protein_vumc.yaml
ACAT_TEST_LM=1 Rscript tests/leadvar/test_meta_acat.R
```
