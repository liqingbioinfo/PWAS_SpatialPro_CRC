# CRC cis-eQTL and cis-pQTL follow-up

Run from the project `src` directory. This workflow reads existing discovery
results and nominal molecular QTLs. It never reruns the GWAS or protein models.

| Discovery | Records | Genes | Protein cohort | Requested interval (hg38) |
| --- | ---: | ---: | --- | --- |
| Final Cauchy PWAS | 79 | 47 | P driven separately for EUR and Multi | Strand-aware gene TSS ±500 kb |
| Source-matched significant lead pairs | 35 | 32 | Original regression cohort | GWAS_CHR and GWAS_BP ±500 kb |

The combined list has 61 genes. Every task uses VUMC RNA. Repeated gene, cohort
and interval combinations are tested once and linked back to all 114 records.
The requested interval is intersected with actual same-gene nominal cis pairs
in both Parquet sources. No trans associations are substituted. A lead on a
different chromosome is marked `no_cis_region_overlap`. An empty regional input
is reported as `no_cis_pairs_in_window`, which can also reflect missing data
or ID mapping. A missing test provides no evidence against a shared signal.

## 1. Check targets and HPC inputs

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
D=PWAS_LeadVarpQTLs_proteins_pqtls_eqtls_coloc_smr
OUT="$PWD/../data/eqtl_pqtl_followup"
JOB=$(sbatch --parsable "$D/sbatch_eqtl_pqtl.sh" plan)
JOB=${JOB%%;*}
echo "$JOB"
squeue -j "$JOB"
```

After completion, inspect the mapped genes and the input paths.

```bash
sacct -j "$JOB" --format=JobID,State,ExitCode
cat "eqtl_pqtl-$JOB.err"
head "$OUT/plan_$JOB/discovery.tsv"
head "$OUT/plan_$JOB/inputs.tsv"
```

The optional `targets` mode reads only the two final Cauchy files and the
source-matched lead association CSV. The default `plan` mode adds GTF mapping,
file checks and Parquet schema checks. It does not run coloc or SMR.

## 2. Confirm the inputs

- Expression path comes from `vumc_cis_eqtls` in the GTEx YAML for both cohorts.
  Override with `EQTL_PATH` containing a literal `{chrom}`.
- Protein paths use each YAML's `PWAS.mol_coloc_smr.mol_cis_qtls`. Check that
  `Protein_QTLs.tensorqtl_bed_file` is the actual phenotype used to map those
  pairs, especially for the historical VUMC qtl_02 files. Override with
  `VUMC_BED` and `GTEX_BED` as needed. Expected samples are 323 and 107.
- Both BEDs and the optional RNA BED require four annotation columns, with
  phenotype ID fourth, then sample values. Use the transformed phenotype that
  was actually mapped. Check donor overlap using approved sample mappings.
  These tests do not adjust for shared donors. Treat overlapping-sample results
  as exploratory and examine independent replication before inferring mechanisms.
- Verify hg38 positions, ALT-coded slopes and ALT frequencies in both sources.
  The shared reader accepts phenotype_id, variant_id, af and either
  slope/slope_se/pval_nominal or b/b_se/pval. IDs need chr_pos_REF_ALT or
  chr:pos:REF:ALT, optionally prefixed by rsID and a semicolon. Bare rsIDs need
  annotation first. Ambiguous SNPs, duplicated positions and conflicting rsIDs
  are excluded. Reversed alleles are aligned to the protein ALT.
- LD defaults to the cohort YAML's `smr_ld_eur`. Confirm ancestry compatibility
  or export `LD_PREFIX` with a literal `{chrom}` before submission. EUR/Multi
  identifies the discovery GWAS only. These tests use no GWAS effects.
- Modules and the coloc renv environment load in the launcher. Ensure PLINK2
  is on PATH or export `PLINK2_BIN`. Override `SMR_BIN` if necessary.

## 3. Submit one joint run

Prefer the matching RNA phenotype BED. Enter its absolute HPC path when prompted.

```bash
read -r -p 'RNA phenotype BED path: ' EQTL_BED
export EQTL_BED
test -s "$EQTL_BED" || exit 1
```

If the BED is unavailable, instead use a verified common RNA sample count.
Coloc will estimate expression SD using allele frequencies, SEs and sample size.
Do not use this option when the RNA sample count differs between genes.

```bash
unset EQTL_BED
read -r -p 'Verified RNA sample count: ' EQTL_N
export EQTL_N
```

Run once after choosing one of the two options.

```bash
JOB=$(sbatch --parsable "$D/sbatch_eqtl_pqtl.sh" run)
JOB=${JOB%%;*}
RUN="$OUT/run_$JOB"
echo "$RUN"
squeue -j "$JOB"
```

## 4. Review results

```bash
sacct -j "$JOB" --format=JobID,State,Elapsed,MaxRSS,ExitCode
tail -n 30 "eqtl_pqtl-$JOB.err"
wc -l "$RUN"/{unique_tests,discovery_results}.tsv
head "$RUN/unique_tests.tsv"
```

- `discovery_results.tsv` links each discovery record to the corresponding test.
- `unique_tests.tsv` has one row per planned task, including skipped loci.
  Use this file for counts. Deduplicate gene_name when summarizing genes.
- `statistics.tsv`, `manifest.tsv`, `smr_heidi_run_status.tsv` and
  `smr_heidi_results.tsv` document intermediate steps. Keep the run and
  genotype-derived `tasks/` files on HPC. Avoid staging the output directory.

Coloc uses two quantitative traits, per-protein measured SD, at least 50
shared SNPs, and the cohort YAML priors. PP.H4 ≥ 0.80 defines support.
SMR uses the strongest available cis-eQTL with P < 5e-8 among shared LD-matched
variants as instrument. RNA is the exposure and protein is the quantitative
outcome in SMR .ma format. The probe anchor follows the requested window.
SMR support requires P < 0.05 divided by all unique planned tasks (including
skips, a conservative default) and HEIDI P > 0.05. Missing values are retained.
A positive finding is compatible with shared genetic regulation and does not
prove mediation or causality. The workflow is independent of the previous CRC
support flags. It does not edit the manuscript workbook.

## Local regression test

From `src`, run `Rscript PWAS_LeadVarpQTLs_proteins_pqtls_eqtls_coloc_smr/test_local.R`
with data.table, yaml and the discovery CSVs. The test uses artificial gene
coordinates and mock LD output. Its counts are not biological results.
