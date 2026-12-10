# VUMC protein QTL run, 2026-12-10

Config: `src/config/qtl_vumc_protein.yaml`
Output prefix (`COHORT`): `annot_file_imputation_result_MedianNorm_Log2_323`
Input: `data/01_VUMC_colon_protein/processed/protein/annot_file_imputation_result_MedianNorm_Log2_323.csv.bed.gz` (imputed; sample columns are genotype IDs)
Covariates: `src/metadata/covariates323_genoIDs.csv` (keyed by `GenotypeIDInVCF`; 7 columns: SexEncoded, AgeImputedMedian, PC1–PC5)
Output folder: `data/01_VUMC_colon_protein/processed/protein/qtl_02`

## Settings
- Hidden factors: PEER, `peertool` at `/data/l2_bioinfo1/liq17/biosoft/bin/peertool`, `n_factors: null` (sample-size rule: 60 for N=323), 1000 iterations
- cis: window 1 Mb, MAF 0.01, nperm 10000, seed 20250209, FDR 0.05
- trans: not run

## Commands (run on ACCRE)
```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src/M2_BulkTranscriptomics/02_quantitative_trait_loci
CFG=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src/config/qtl_vumc_protein.yaml
PY=.venv/bin/python
GT=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/processed/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile

# stage 1 (real)
$PY 1_prepare_phenotype.py --config $CFG

# stages 2-5
$PY 2_hidden_factors.py --config $CFG || exit 1
for s in 3_residualize 4_filter_impute 5_phenotype_bed; do
  $PY $s.py --config $CFG || exit 1
done

# per-chromosome genotype files for stage 6
which plink2 || module load plink2
mkdir -p $GT/perchr
for c in $(seq 1 22); do
  plink2 --pfile $GT/chr1_22/CRC_Pro_v2_E323.chr1_22 --chr $c --make-pgen --out $GT/perchr/CRC_Pro_v2_E323.chr$c || exit 1
done
sed -i "s#^  genotype_perchr: .*#  genotype_perchr: $GT/perchr/CRC_Pro_v2_E323.chr{chrom}#" $CFG
grep '^  genotype_perchr' $CFG

# stage 6: cis per chromosome, then FDR
for C in $(seq 1 22); do
  $PY 6_qtl_map.py --config $CFG --mode cis --chrom $C || exit 1
done
$PY 6_qtl_map.py --config $CFG --mode cis_fdr
```

## Checks
- Stage 1: 323 samples with covariates and genotypes (to fill in from the stage 1 output).
- Stage 2 dry run: 8766 complete features × 323 samples, 7 covariates, method peer.
- Results (to fill in): features tested, cis QTLs at FDR 0.05, and output file names.

## Notes
- `hpc_run.sh run` reruns stages 1–5, including PEER, then runs cis and FDR. Use the explicit commands above to run stage 6 only.
- The per-chromosome `sed` edit was made on ACCRE only. The repo config needs the same `genotype_perchr` value before it is committed.

## Open items
- `n_factors`: 60 (current) or 30 (old run, per the config comment).
- Repo config `genotype_perchr` still has the `{chrom}` TODO comment; update after the split.
