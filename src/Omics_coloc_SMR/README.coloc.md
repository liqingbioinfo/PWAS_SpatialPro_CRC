# CRC PWAS follow-up with gene-centered pQTLs

Use config/config_crc_protein_gtex.yaml or config/config_crc_protein_vumc.yaml.
PWAS.mol_coloc_smr selects nominal M2 cis pairs for each gene. Use --sig_genes
to override the selected final PWAS paths and --p_threshold to restrict the input.
Without a threshold, every input row is tested. Check the GTEx residual SD
before using qtl_sdY = 1. Multi uses the configured ALL LD reference.

# Omics_coloc_SMR: colocalisation and SMR/HEIDI for TWAS genes

Layout mirrors `GWAS_leadvar_coloc_SMR/`:

| File | Role |
|---|---|
| `coloc.R` | colocalisation per gene (sources `../GWAS_leadvar_coloc_SMR/coloc.R` for shared helpers) |
| `smr_heidi_inputs.R` | SMR/HEIDI preparation: per-gene `.ma`, `.esd`, `.flist`, LD; writes a manifest |
| `smr_heidi_run.sh` | SMR runner: `smr --make-besd` and `smr --heidi` from the manifest |
| `gencode.v26.gene_records.gtf` | gene-only annotation for local runs (from `gencode.v26.annotation.gtf`) |

Requires R with data.table (>= 1.14.2), yaml, arrow, coloc, R.utils. The SMR runner also needs `smr`, and the preparation step needs `plink2`.

## Environment (ACCRE)

Load the coloc renv before running the R scripts, as the existing coloc README does:

```sh
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src    # where src/ lives on ACCRE
```

In a SLURM job, put the `source` line in the job script before `Rscript`. Confirm the packages are available:

```sh
Rscript -e 'for (p in c("data.table","yaml","arrow","coloc","R.utils")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

The project's `src/renv.lock` does not list `arrow`, `coloc` or `R.utils`, so use the coloc environment for these scripts.

## Inputs

The existing `config/config_crc_protein_vumc.yaml` is used as-is. Its GWAS, TWAS and annotation paths are ACCRE paths, so on another machine pass local paths with the options below.

| Input | Default source (config) | Option |
|---|---|---|
| TWAS genes (`gene`, `gene_name`, `pvalue`, `zscore`, `effect_size`) | `PWAS$association$result_files$EUR` | `--sig_genes` |
| cis-QTL pairs, one file per chromosome (`phenotype_id` = gene symbol or Ensembl ID, `variant_id` = `rsID;chr_pos_REF_ALT`) | `PWAS$mol_coloc_smr$mol_cis_qtls`, with `{chrom}` expanded to chr1–chr22 | `--qtl` (optional override: a file, a directory or a tensorQTL prefix) |
| GWAS (one file per chromosome) | `GWAS_SS` entry `EUR`: `dir` + `pattern` | `--gwas_cohort`, `--gwas_dir` |
| Gene annotation (symbol to Ensembl ID, TSS) | `gene_annot_file` | `--gtf` |

Gene selection: no p-value filter by default, so every TWAS gene is tested. `--p_threshold P` restricts the run to `pvalue < P`. Every gene keeps a row in the output, with the reason in `map_status` or `coloc_status` if it was not tested.

## Coloc

On ACCRE, no options are needed. The cis-QTL files, TWAS file, GWAS files and GTF all come from the config:

```sh
Rscript Omics_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml
```

The cis-QTL files are read per chromosome from `PWAS.mol_coloc_smr`. The log reports how many of chr1–chr22 have a file, and names any that are missing. Genes on a missing chromosome are recorded as `gene_not_in_qtl_source`.

Local test run (your computer, where the config paths do not exist), with the local copies:

```sh
Rscript Omics_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml \
    --qtl Omics_coloc_SMR/annot_file_imputation_result_MedianNorm_Log2_323.cis_qtl_pairs.chr22.parquet \
    --sig_genes Omics_coloc_SMR/CRC_MedianNorm_323_EUR_CRC.TWAS.csv \
    --gwas_dir Omics_coloc_SMR --gtf Omics_coloc_SMR/gencode.v26.gene_records.gtf
```

- Each gene is tested in TSS ± `--flank_bp` (default 500000).
- GWAS sample sizes come from the config: N_case, N_control and N_total, with s = N_case / N_total. The GWAS is treated as case-control, and the QTL side as quantitative with `qtl_sdY` (1.0 from config). The QTL phenotype is the PEER-residual, inverse-normal (INT) protein file from `config/config_crc_protein_vumc.yaml` (`PQTL.RESIDUALS: inverse_normal: true`), so its SD is about 1 and sdY = 1 is justified. Check that the per-protein SD in that file is close to 1 before changing this value. The per-gene output records the cohort values in `coloc_gwas_N_case`, `coloc_gwas_N_control`, `coloc_gwas_N_total` and `coloc_gwas_s`.
- Priors and `min_overlap_snps` come from `PWAS$mol_coloc_smr$coloc` in the config: p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, min overlap 50.
- Output: `Omics_coloc_SMR/results/omics_coloc_EUR_cis.coloc.csv` (or `--outdir`), one row per TWAS gene.

## SMR/HEIDI

Step 1, preparation:

On ACCRE:

```sh
Rscript Omics_coloc_SMR/smr_heidi_inputs.R --config config/config_crc_protein_vumc.yaml --plink2_bin plink2
```

`plink2` must be on PATH, or give its full path to `--plink2_bin`.

- Per gene, the instrument (target SNP) is the harmonised cis SNP with the smallest QTL P value. The probe sits at the gene TSS, and `cis-wind` = flank / 1000 kb.
- GWAS frequencies come from the FRQ column when numeric, otherwise from the cohort LD panel (`smr_ld_eur` in the config).
- Output: `Omics_coloc_SMR/smr_heidi/smr_heidi_manifest_EUR.tsv` and per-gene folders in `smr_heidi/tasks/`.

Step 2, SMR and HEIDI:

```sh
bash Omics_coloc_SMR/smr_heidi_run.sh --manifest Omics_coloc_SMR/smr_heidi/smr_heidi_manifest_EUR.tsv --smr_bin /path/to/smr
```

- Only rows with `smr_status = prepared` are run.
- Outputs next to the manifest: `smr_heidi_run_status.tsv` (one row per gene) and `smr_heidi_results.tsv` (SMR/HEIDI rows for completed genes).
- Defaults: `peqtl_smr` 5e-8, `peqtl_heidi` 1.57e-3, `heidi_mtd` 1, `heidi_min_m` 3, `heidi_max_m` 20, `ld_lower` 0.05, `ld_upper` 0.9, `maf` 0.01, `diff_freq` 0.20, `diff_freq_prop` 0.05, `thread_num` 8.

## Checks before a full run

- The cis parquet uses versioned Ensembl IDs, and the TWAS uses gene symbols, so the GTF mapping is required.
- QTL SNPs are read only from the parquet. A gene whose TSS ± `flank_bp` window is only partly covered by the QTL file is tested on the SNPs present.
- `FRQ` in the GWAS file is assumed to be the frequency of `A1`.
