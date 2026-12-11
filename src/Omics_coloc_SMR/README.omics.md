# Omics_coloc_SMR: colocalisation and SMR/HEIDI for TWAS genes

Run from `src/` (the scripts source `../GWAS_leadvar_coloc_SMR/coloc.R` for shared helpers).
Requires R with data.table (>= 1.14.2), yaml, arrow, coloc; the SMR step also needs `smr` and `plink2`.

## Inputs

The existing `config/config_crc_protein_vumc.yaml` is used as-is; no new config file is needed. Its
GWAS, TWAS and annotation paths are ACCRE paths, so on another machine pass the local locations
with the options below.

| Input | Default source (config) | Option |
|---|---|---|
| TWAS genes (`gene`, `gene_name`, `pvalue`, `zscore`, `effect_size`) | `PWAS$association$result_files$EUR` | `--sig_genes` |
| cis-QTL pairs (tensorQTL parquet; `phenotype_id` = Ensembl ID, `variant_id` = `rsID;chr_pos_REF_ALT`) | none | `--qtl` (required; file, directory or tensorQTL prefix) |
| GWAS (one file per chromosome) | `GWAS_SS` entry `EUR`: `dir` + `pattern` | `--gwas_cohort`, `--gwas_dir` |
| Gene annotation (symbol to Ensembl ID, TSS) | `gene_annot_file` | `--gtf` |

Local example (Windows paths, original config):

```sh
Rscript Omics_coloc_SMR/omics_coloc.R --config config/config_crc_protein_vumc.yaml \
    --qtl Omics_coloc_SMR/annot_file_imputation_result_MedianNorm_Log2_323.cis_qtl_pairs.chr22.parquet \
    --sig_genes Omics_coloc_SMR/CRC_MedianNorm_323_EUR_CRC.TWAS.csv \
    --gwas_dir Omics_coloc_SMR --gtf Omics_coloc_SMR/gencode.v26.gene_records.gtf
```

Gene selection: no filter by default, so every TWAS gene is tested. Pass `--p_threshold P` to test only genes with `pvalue < P`. Genes that cannot be tested keep a row in the output with the reason in `map_status` or `coloc_status`.

## Environment (ACCRE)

Load the coloc renv before running either script, as the existing coloc README does:

```sh
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src    # where src/ lives on ACCRE
```

In a SLURM job, put the `source` line in the job script before `Rscript`. Confirm the packages are available:

```sh
Rscript -e 'for (p in c("data.table","yaml","arrow","coloc","R.utils")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

`data.table` must be 1.14.2 or later (the scripts use `fcase`). The project's `src/renv.lock` does not list `arrow`, `coloc` or `R.utils`, so use the coloc environment, not the project lock, for these scripts.

## Coloc

```sh
Rscript Omics_coloc_SMR/omics_coloc.R --config config/config_crc_protein_vumc.yaml \
    --qtl /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/processed/protein/qtl_02/6_qtl/annot_file_imputation_result_MedianNorm_Log2_323.cis_qtl_pairs.chr22.parquet \
    --sig_genes /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/PWAS_202611/TFTWAS_EUR180K/addCovPEER1_noinv/CRC_MedianNorm_323_EUR_CRC.TWAS.csv
```

- Each gene is tested in TSS +/- `--flank_bp` (default 500000).
- Allele harmonisation, strand flips and the `coloc.abf` call come from `coloc.R`. Priors and `min_overlap_snps` come from `Expr_QTLs$coloc` in the config.
- Output: `Omics_coloc_SMR/results/omics_coloc_EUR_cis.coloc.csv` (or `--outdir`). One row per TWAS gene. `coloc_status` gives the reason for every row not tested (`map_status` values such as `symbol_not_in_gtf`, `gene_not_in_qtl_source`, `ambiguous_gene_symbol`, or `no_qtl_variant_in_window`, `too_few_overlap_snps`).

## SMR/HEIDI

```sh
Rscript Omics_coloc_SMR/omics_smr_heidi.R --config config/config_crc_protein_vumc.yaml --qtl ... --sig_genes ... \
    --smr_bin /path/to/smr --plink2_bin plink2 [--run_smr FALSE]
```

- Per gene, the instrument (target SNP) is the harmonised cis SNP with the smallest QTL P value. The probe sits at the gene TSS, and `--cis-wind` = `flank_bp / 1000` kb.
- Regional LD is extracted with plink2 from `smr_ld_eur` (cohort-matched 1000G panel in the config). GWAS `FRQ` is used when numeric; otherwise the LD panel frequency is used.
- Task files go to `Omics_coloc_SMR/smr_heidi/tasks/<cohort>_<gene>/`. These are `gwas.ma`, `eqtl.esd`, `eqtl.flist`, the SNP list, LD files and logs.
- `--run_smr FALSE` writes the inputs only. Otherwise the script runs `smr --make-besd` and `smr --heidi`.
- Output: `Omics_coloc_SMR/smr_heidi/omics_smr_heidi_EUR.tsv`, with `smr_status` per gene.

## Checks before a full run

- Confirm the QTL `phenotype_id` values are Ensembl IDs. The cis parquet uses versioned ENSG IDs; the TWAS uses gene symbols, so the GTF mapping is required.
- Confirm the cis window used for QTL mapping covers `flank_bp`. Genes whose window extends past the QTL source will be tested on the available SNPs only.
- Confirm `FRQ` in the GWAS file is the frequency of `A1`.
