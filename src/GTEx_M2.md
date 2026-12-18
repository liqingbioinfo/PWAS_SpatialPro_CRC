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
    bash run_gtex_m2.sh pwas

Check the chromosome 22 model counts, alleles and prediction metrics against the
previous pipeline before the last command. The active legacy SNP allowlist is
EUR180K_CRC_Pro_v2_E323.chr1_22.annot.tsv. Its path is read-only input.
Use the numbered M2 subfolders. The older top-level src README describes a different path.

Both preparations retain proteins observed in at least half of 107 donors, with
no further normalization. PEER fits 15 factors separately per branch alongside
age, sex and genotype PCs 1-5. There is no explicit batch variable in these inputs.

* config/qtl_gtex_protein.yaml writes pqtl_knn10. Stage 1 archives the observed matrix,
  then uses uniform donor KNN (k=10, nan-euclidean distance). Stage 3 fits residuals,
  stage 4 checks eligibility without filling any gaps. Stage 5 takes those rows from
  the imputed abundance matrix and uses original eGTEx gene spans keyed by gene_name.
  Stage 6 supplies the design for joint adjustment. Keep joint_adjustment enabled
  for this BED. Rebuild from stage 1 after any setting change. Compare hits with
  observed-only analyses because imputed values contribute to the nominal sample size.
* config/pwas_prep_gtex.yaml writes pwas_observed. Only complete proteins inform
  PEER. Stage 3 fits each protein using its observed donors. Skipped regressions
  remain missing. config/pwas_gtex_protein.yaml directs M2/03 to these residuals
  and writes pwas_models. There is no additional minimum donor count.
  Residual degrees of freedom, usable cis variants and valid CV folds still apply.
