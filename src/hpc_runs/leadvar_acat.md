# Cross-cohort CRC lead-variant analysis on ACCRE

Run from the CRC checkout's `src/` directory. The submission script uses
`--account=l2_bioinfo1`. One job processes one molecular analysis. No array
is required. The default configuration uses VUMC as cohort1 and GTEx as
cohort2. The separate [ACAT YAML](../GWAS_leadvar_coloc_SMR/acat.yaml)
references the two existing CRC configurations.

## Set up the environment

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
module load python/3.12.4 arrow/25.0.0 r/4.5.0
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
export R_LIBS="$PWD/.acat-library${R_LIBS:+:$R_LIBS}"
mkdir -p "$PWD/.acat-library"
# Only if the active environment lacks ACAT, install the tested source revision.
if ! Rscript -e 'stopifnot(requireNamespace("ACAT",quietly=TRUE))'; then
    archive=$(mktemp --suffix=.tar.gz)
    curl -fLsS https://codeload.github.com/yaowuliu/ACAT/tar.gz/e737d7d188ba6731800c5e6971539ca6a3888405 -o "$archive" &&
    R CMD INSTALL --library="$PWD/.acat-library" "$archive"
fi
Rscript -e 'for(p in c("ACAT","data.table","yaml","R.utils","arrow","coloc")) {
  stopifnot(requireNamespace(p,quietly=TRUE))
  print(c(p,as.character(getNamespaceVersion(p))))
}'
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
export TENSORQTL_PYTHON="${TENSORQTL_PYTHON:-$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python}"
"$PLINK2_BIN" --version
test -x "$SMR_BIN" || echo "Set SMR_BIN before submission"
"$TENSORQTL_PYTHON" -c 'import tensorqtl, pyarrow, pgenlib'
ACAT_TEST_LM=1 Rscript tests/leadvar/test_meta_acat.R
```

Use an approved network-enabled host for the package download, or supply
the tarball offline. The synthetic test uses temporary directories, 12
artificial donors and simulated regional outputs.

## Submit one of the following jobs

For the completed unrestricted Protein run, keep the original `Meta_ACAT/`
directory in place. Use the [reuse workflow](../GWAS_leadvar_coloc_SMR/README.md#reuse-the-previous-unrestricted-acat-run)
if the underlying data are unchanged. It recomputes the four testing families,
processes only pending regional tests and validates the merged results.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start reuse
```

After completion, use `--start validate` in place of `--start reuse` to repeat
the checks without rerunning discovery or regional tests.

For existing complete stage 01 files and logs, first check the headers and
paths. This step needs no regional computation.

```bash
bash GWAS_leadvar_coloc_SMR/run_leadvar_acat.sh --analysis Protein --discovery meta --start check
```

If the check passes, submit the full meta workflow from the existing regressions.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start prepare
```

If only filtered files remain, use this alternative to regenerate stage 01 for
both cohorts in `Meta_ACAT/EUR_plus_additional_Multi/full_lm/` and then continue through the merge.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start lm
```

For an independent cohort-based rerun, the command below uses the original
01b hits and redirects follow-up to `Cohort_followup/`. Use `--start lm`
instead to regenerate both regression and cohort-level Bonferroni tables there.

```bash
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery cohort --start prepare
```

Both modes refuse to start a new discovery in a nonempty run directory. Archive
that directory before a fresh run. The original cohort directories remain
inputs. The generated follow-up YAMLs keep the original genotype, phenotype,
LD and GWAS paths, with new output paths for 01c, TensorQTL, coloc and SMR.
New meta hits may be absent from the original cohort-selected QTL parquet.
The job therefore computes regional QTLs for the selected native phenotypes.

## Resume a saved run

Use the same YAML, trait and discovery mode. Choose only the first stage
needed. Each stage continues through merging for all selected cohorts.

```bash
# If regional outputs already exist, rebuild only the final tables.
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start merge
# If individual SMR files, status TSV and manifests exist, recollect before merging.
sbatch hpc_runs/sbatch_leadvar_acat.sh --analysis Protein --discovery meta --start collect
```

Other start points are `tensorqtl`, `coloc` and `smr`. They require a saved
selection plan. SMR preparation rejects existing LD/BESD products. For a partial
regional failure, preserve the existing outputs and use a fresh run if needed.

## Inputs, matching and statistical conventions

- Full LM filenames follow `<trait>_<GWAS>_leadvar_<lowercase trait>_lm.csv`
  under each trait's `lm_outdir`. The default requires matching stage 01 logs
  with the configured chromosome set and exact row count. Missing P values
  are excluded independently in each cohort. Invalid probabilities, identical
  IDs mapping to conflicting variants, duplicate mapped tests and discordant
  cis/trans annotations stop the run.
- Each configured EUR or Multi list is a separate family for each cis/trans
  class. Review the [CRC lead split](../GWAS_leadvar_coloc_SMR/README.md#eur-and-additional-multi-leads)
  before submitting. Protein uses EUR statistics for 238 published signals
  and 20 EUR additions, then Multi statistics for 17 additional leads.
  Multi leads within 500 kb of a primary lead are excluded. Check
  `lead_assignment.csv` for the full catalogue and exclusion reasons.
- The configured GWAS file supplies A1 (effect) and A2 (other), matched on
  chromosome, position, rsID and allele pair. The shared lead list's allele
  order is insufficient. For annotated full regressions, `allele_source:
  embedded` uses explicit GWAS_EFFECT and GWAS_OTHER columns. A direct swap
  negates the beta only. Strand complements are never guessed. Ambiguous
  A/T and C/G pairs are flagged even when the recorded alleles match.
  Unresolved pairs have missing aligned effects. Valid P values from either
  group remain eligible. Ambiguous, unresolved and zero effects have unknown
  concordance. Percentages use all significant shared tests, including unknowns.
- Expression and protein use ENSG IDs without versions. A unique GTF gene
  symbol can bridge native labels. Splice keys use chr:start:end:ENSG
  with version-free sorted gene sets. APA keys use version-free transcript
  plus exact site coordinates, checked against gene annotations. Unmapped
  native IDs are cohort-specific and excluded from gene counts. Multi-gene
  introns count once as a test and each annotated gene once in gene counts.
  Review the mapping CSVs. For curated Protein/APA mappings use a CSV with
  `Analysis,cohort,native_id,gene_id,feature`, one row per native ID.
  Use cohort1/cohort2 labels and a shared canonical feature and ENSG per pair.
- Each shared pair gets equal-weight ACAT via `ACAT::ACAT` regardless of
  sign. Only the ACAT copy of exact 0 and 1 is bounded to the smallest normal
  double and 1 minus machine epsilon. Single-cohort P values are unchanged.
  The cutoff is 0.05 divided by all unique valid entries in the family.
  Significance uses strict less-than. No pooled beta or SE is estimated.
- The smaller original P selects the native follow-up cohort. Exact ties
  default to cohort1. One SMR correction family covers all completed finite
  SMR P values for the molecular analysis across both lists, both classes
  and both selected cohorts. A missing HEIDI P cannot support a hit.
  Coloc requires PP.H4 > 0.8. SMR requires P < 0.05/n_SMR and HEIDI P > 0.05.
  Failed or untested rows carry status fields. The existing SMR frequency
  check remains at 0.20 per SNP and 0.10 for the exclusion proportion.

## Outputs and other traits

```bash
out=../data/xQTLs_Genes/Protein_QTLs/Meta_ACAT/EUR_plus_additional_Multi
cat "$out/Protein_meta_BFsig.coloc_smrheidi.summary.csv"
head -n 3 "$out/Protein_meta_BFsig.coloc_smrheidi.csv"
```

Inspect `*_meta.csv.gz` for all tests, `*_meta_BFsig.csv` for discoveries,
`*_feature_mapping.csv` for mapping provenance, `discovery_summary.csv`
for denominators, `selected.csv` for both native IDs and the selection rule,
and the final table and summary above. The overall summary deduplicates
genes across all families. A missing cutoff denotes an empty family or an
overall row spanning different discovery thresholds.

Only Protein currently has production paths in the CRC checkout. For
`Expr`, `Splice` or `APA`, set `analyses.<trait>.cohorts` in the ACAT YAML
to the two relevant CRC YAML files. They must carry the existing
`<trait>_QTLs` settings for stage 01 and regional follow-up (including
`lm_outdir`, `lm_flank_bp`, `tensorqtl_gwasloci_regions`, `coloc.qtl_sdY`,
genotype and sample definitions), a common build, GWAS definitions and
GENCODE annotation, LD paths, and `tensorqtl_defaults`. Expression needs
`TWAS.residuals_file`, and the others need `tensorqtl_bed_file`. The two
trait directories must be siblings under a trait-specific parent. Supply
`--analysis Expr`, `--analysis Splice` or `--analysis APA` in the same commands.
