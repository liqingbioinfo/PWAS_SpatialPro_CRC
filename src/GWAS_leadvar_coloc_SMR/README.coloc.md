# CRC protein follow-up from GWAS lead variants

For cross-cohort P-value discovery, use the [ACAT configuration](acat.yaml)
and [ACCRE commands](../hpc_runs/leadvar_acat.md). The meta workflow reads
full stage 01 regressions before significance filtering, then prepares new
regional inputs for the selected cohort under `Meta_ACAT/`.

Run from src after M2 stage 5. Substitute vumc for gtex to switch cohorts.
Both CRC GWAS releases use the shared lead list. The screen tests each lead against
residual protein abundance. Step 01b applies Bonferroni correction separately by
GWAS cohort and cis/trans class. The wrapper selects significant proteins and
tests all variants passing MAF 0.01 in the union of their lead windows.
Coloc uses each lead's own 500 kb flanks. Verify residual SD before using qtl_sdY = 1.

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

Run from the CRC_proein directory on the machine containing the configured inputs:

```sh
Rscript GWAS_leadvar_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml --analysis Protein
```

Required R packages: data.table, yaml, arrow, coloc, and R.utils for gzipped text.

The script reports timestamped startup, each package load, task-table reads,
parquet-reader creation, QTL scan counts (first batch and then
approximately every 10 seconds between batches), GWAS reads and each test status.
Long individual file reads or Arrow calls cannot emit intermediate batch messages.
If the `coloc.R started` message never appears, R is still in startup or has not
reached this script. If only a package-loading message appears, that package has
not finished loading. Coloc does not read a GTF. The renv out-of-sync notice
alone does not locate a slow step.
Capture both stdout and stderr on the data host:

```sh
set -o pipefail
Rscript GWAS_leadvar_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml --analysis Protein 2>&1 | tee coloc.Protein.log
```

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

The trans source must contain dense statistics for the requested genes and
regions (use tensorQTL `--pval_threshold 1`). Standard tensorQTL trans output
excludes nearby cis pairs. The script does not fabricate these pairs or
redirect cis rows to another source: missing regions are reported as
`no_qtl_variant_in_window` or `too_few_overlap_snps`. Use a QTL source that
includes the requested cis regions to obtain coloc estimates for those rows.
Per-row computation errors are saved in `coloc_status` and cause a nonzero
exit after outputs are written; input/read errors stop immediately.

SMR/HEIDI uses the same Protein task tables, cohort-specific GWAS, QTL source,
lead-centered windows and allele harmonization:

Protein SMR/HEIDI matches task `gene_id` directly to QTL `phenotype_id`, with
Ensembl version suffixes normalized. Like coloc, it does not read a GTF;
the configured parquet source is retained.

```sh
# Prepare inputs only (requires data.table, yaml, arrow and plink2):
Rscript GWAS_leadvar_coloc_SMR/GWAS_leadvar_SMR_HEIDI_inputs.R --config config/config_crc_protein_vumc.yaml --analysis Protein
# Prepare inputs and execute SMR/HEIDI:
bash GWAS_leadvar_coloc_SMR/GWAS_leadvar_run_SMR_HEIDI.sh --config config/config_crc_protein_vumc.yaml --analysis Protein
```

The legacy positional protein commands and manifest-only runner remain supported.
Protein preparation writes one manifest per cis/trans list and a combined manifest
under `Protein_QTLs.lm_outdir/SMR_HEIDI`. Override this with
`Protein_QTLs.smr.output_dir`. A prepared task has a GWAS `.ma`, an pQTL `.esd`,
a probe `.flist`, an rsID SNP list and a harmonization QC table. Original task
columns, lead coordinates, region bounds and instrument are retained in manifests.
Duplicate input rows receive separate task directories. Existing BESD/LD products
require a fresh output directory when preparing again, to prevent stale reuse.

The combined SMR TSV keeps one row per manifest task. Check `run_status`,
`message`, `log_file` and `smr_file` for skipped tasks and failures. The
01d merge carries these fields into the association CSV. Only completed tests
with finite SMR P values count toward Bonferroni correction. When none are
available, `n_tests` is zero and `BF_cutoff` is NA.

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

Optional settings under `Protein_QTLs.smr` are `min_overlap_snps` (3), `batch_size`
(250000), `peqtl_smr` (5e-8), `peqtl_heidi` (1.57e-3), `heidi_mtd` (1),
`heidi_min_m` (3), `heidi_max_m` (20), `ld_lower_limit` (0.05),
`ld_upper_limit` (0.9), `maf` (0.01), `diff_freq` (0.20), `diff_freq_prop` (0.10),
`thread_num` (8), and `plink2_bin` (`plink2`). Runner executable overrides are
`RSCRIPT_BIN`, `PLINK2_BIN`, and `SMR_BIN`. `PLINK2_BIN` also overrides
`smr.plink2_bin` during frequency preparation. Dense QTL statistics are required
for meaningful HEIDI tests as well as coloc.
