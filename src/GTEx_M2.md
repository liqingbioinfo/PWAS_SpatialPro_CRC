# GTEx colon proteomics with M2

Run from src on ACCRE with M2 Python dependencies, peertool and the M2/03 R environment.
Use the existing N107 full CSV, genotype covariates and original eGTEx TSV. If the
N107 CSV is absent, first run python 1b_prepare_gtex.py --config config/config_crc_protein_gtex.yaml.
The new runs write under processed/M2_GTEx only. They reuse existing ALT .traw exports.

    bash run_gtex_m2.sh pqtl-prep
    bash run_gtex_m2.sh pqtl cis
    bash run_gtex_m2.sh pqtl trans
    bash run_gtex_m2.sh pwas-prep
    bash run_gtex_m2.sh pwas --chrom 22 --to 2
    bash run_gtex_m2.sh pwas --to 3
    # Activate the MetaXcan environment before association.
    bash run_gtex_m2.sh pwas --from 4 --to 4

Check the chromosome 22 model counts, alleles and prediction metrics against the
previous pipeline before the last command. The active legacy SNP allowlist is
EUR180K_CRC_Pro_v2_E323.chr1_22.annot.tsv. Its path is read-only input.
Use the numbered M2 subfolders. The older top-level src README describes a different path.

Both preparations retain proteins observed in at least half of 107 donors, with
no further normalization. PEER fits 15 factors separately per branch alongside
age, sex and genotype PCs 1-5. There is no explicit batch variable in these inputs.

* `PQTL` in `config/config_crc_protein_gtex.yaml` writes pqtl_knn10. Stage 1 archives the observed matrix,
  then uses uniform donor KNN (k=10, nan-euclidean distance). Stage 3 fits residuals,
  stage 4 checks eligibility without filling any gaps. Stage 5 takes those rows from
  the imputed abundance matrix and uses original eGTEx gene spans keyed by gene_name.
  Stage 6 supplies the design for joint adjustment. Keep joint_adjustment enabled
  for this BED. Rebuild from stage 1 after any setting change. Compare hits with
  observed-only analyses because imputed values contribute to the nominal sample size.
* `PWAS_PREP` runs stages 1 and 2. The 4,129 complete proteins inform PEER.
  Reuse the full observed matrix and the 22-term design if they already exist.
  As in VUMC, `3_xwas_models_covar.R` fits each protein on observed donors,
  adjusting once for PEER and known covariates before Elastic Net. GTEx requires
  more than 30 residual degrees of freedom. The old stage-3 residual CSV is unused.
  M2 writes `pwas_models_covar` separately from earlier models.
  See the [ACCRE run guide](hpc_runs/2026-12-17_gtex_protein_m2.md) for checks.
