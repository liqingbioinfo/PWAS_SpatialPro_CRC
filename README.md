# Tissue-Based Proteome-Wide Association Study Identifies Novel Risk Proteins and Candidate Drug Targets for Colorectal Cancer

This project integrates normal colon tissue proteomics, matched germline genotypes, and colorectal cancer (CRC) genome-wide association study (GWAS) summary statistics to identify proteins associated with inherited CRC susceptibility. Proteome-wide association studies (PWAS), protein quantitative trait locus (pQTL) analyses, and genetic colocalization prioritize risk proteins for functional evaluation and drug-target annotation.

The study profiled **323 normal colon tissue samples** from the Tennessee Colorectal Polyp Study and BarcUVa-seq studies, quantifying **more than 9,000 proteins** using data-independent acquisition mass spectrometry. Follow-up analyses assess protein expression in colorectal tissues, spatial protein distribution, functional relevance, and potential therapeutic applications.

## Study overview

[![Study design integrating normal colon proteomics, matched blood genotypes, CRC GWAS, and functional and therapeutic evaluations](Abstract_Figure1.png)](Abstract_Figure1.png)

**Study design and analytical framework.** Normal colon protein abundance and matched whole-blood genotypes from 323 European-ancestry participants are integrated with CRC GWAS summary statistics using sTF-PWAS, transTF-PWAS, FUSION, and colocalization. Follow-up components include differential protein expression, spatial proteomics, in vitro functional assays, drug-target mapping, and evaluation of therapeutic associations.

## Main findings

- **41 proteins** were significantly associated with CRC risk after Bonferroni correction, including **12 proteins not previously linked to CRC**.
- pQTL analyses identified **14 risk proteins**, of which **five** showed strong genetic colocalization with CRC risk signals (**PP.H4 > 0.8**).
- PWAS or pQTL signals at nominal **P < 0.05** supported **76 previously reported CRC risk genes**.
- **13 potentially druggable proteins** were linked to **235 candidate therapeutic compounds**. The poster further reports that 11 proteins were targeted by 60 drugs in Phase I or later clinical development, including 11 drugs with approved or investigational cancer indications.
- Spatial proteomics evaluated **10 promising risk and druggable proteins** across normal colon, adenoma, and carcinoma tissues.

## Current analyses (updated 2026-12-11)

### VUMC protein PWAS (non-imputed protein)
- **Input:** non-imputed, median-normalized log2 protein matrix for the 323 VUMC samples.
- **PEER:** computed on the complete-case matrix, with proteins that have any missing values removed. 
- **PWAS model code:** `/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/data/01_VUMC_colon_protein/src/GT_323_code/` .

### VUMC protein cis-QTL analysis (imputed protein)
- **Input:** imputed protein BED, `annot_file_imputation_result_MedianNorm_Log2_323.csv.bed.gz`. Sample labels are genotype IDs. N = 323.
- **Covariates:** sex, age, and PC1-PC5, from `src/metadata/covariates323_genoIDs.csv`.
- **Hidden factors:** PEER via peertool, with the sample-size rule (45 factors for N = 323). The alternative is 30, which the earlier run used. Final choice to confirm.
- **Pipeline:** stages 1-6 in `src/M2_BulkTranscriptomics/02_quantitative_trait_loci/`. Config: `src/config/config_crc_protein_vumc.yaml` (section `PQTL`). Run records: `src/hpc_runs/`.
- **Mapping:** cis window 1 Mb, MAF >= 0.01, 10,000 permutations, FDR 0.05. Trans was not run.
- **Output:** `data/01_VUMC_colon_protein/processed/protein/qtl_02/` on the HPC. Results are not in git. Summary: [to fill in].

### Colocalisation and SMR/HEIDI for TWAS genes (`Omics_coloc_SMR`)
- **Input:** TWAS genes from `CRC_MedianNorm_323_EUR_CRC.TWAS.csv`, with no p-value filter. Cis-QTLs from the tensorQTL pairs files `annot_file_imputation_result_MedianNorm_Log2_323.cis_qtl_pairs.chr{1-22}.parquet`. EUR CRC GWAS (N = 1,218,772; 99,260 cases).
- **Region:** TSS ± 500 kb, with the strand-aware TSS taken from GENCODE v26.
- **Colocalisation:** `coloc.abf`, with the GWAS as case-control and the QTL as quantitative with sdY = 1, because the QTL phenotype is inverse-normal residuals. Priors p1 = p2 = 1e-4 and p12 = 1e-5. At least 50 overlapping SNPs are required.
- **SMR/HEIDI:** the instrument is the smallest-P cis SNP. SMR 1.4.2, cis-window 500 kb, p-threshold 5e-8, HEIDI with 3–20 SNPs.
- **Scripts:** `Omics_coloc_SMR/coloc.R`, `smr_heidi_inputs.R`, `smr_heidi_run.sh`. Config: `config/config_crc_protein_vumc.yaml`.
- **Status (2026-12-11):** checked on one gene (C1orf109), which gives 2,162 overlapping SNPs after harmonisation. The full coloc run and SMR/HEIDI run are not yet complete.

Note that the two cis-QTL-based analyses use different PEER inputs. The PWAS uses the complete-case, non-imputed matrix, and the cis-QTL run uses the imputed matrix.

## Data and analytical workflow

### Proteomics and genotype preprocessing

Protein abundance preprocessing includes low-abundance filtering, median normalization, log2 transformation, and adjustment for technical and biological covariates. The abstract specifies protein batch, tissue preservation, sex, age, five genotype principal components, and 45 probabilistic estimation of expression residuals (PEER) factors.

Matched whole-blood genotypes were generated using the Multi-Ethnic Global Array (MEGA). The poster describes exclusion of variants with call rate <95%, Hardy-Weinberg equilibrium P < 1 x 10^-6, or imputation quality R2 < 0.3. Approximately five million common variants with minor allele frequency >0.05 were retained for protein-prediction model construction.

### Protein prediction and CRC association testing

Genetically predicted protein abundance models incorporate susceptible transcription factor occupancy at cis-regulatory elements. The broader framework includes sTF-PWAS, transcription factor-linked trans-variant models (transTF-PWAS), and FUSION.

Separate analyses use two CRC GWAS datasets, with results combined to prioritize risk proteins. Counts below are from the current config (`config_crc_protein_vumc.yaml`, Metal_202608 meta-analysis):

| GWAS dataset | Cases | Controls |
|---|---:|---:|
| European ancestry | 99,260 | 1,119,512 |
| Trans-ancestry meta-analysis | 132,261 | 1,752,398 |

### pQTL analysis and colocalization

Known CRC GWAS lead variants are tested for associations with protein abundance. Bayesian colocalization evaluates whether protein abundance and CRC susceptibility share a genetic signal, with **PP.H4 > 0.8** used to indicate strong colocalization support.

### Functional evaluation

The study framework includes differential protein expression analyses using CPTAC colorectal cancer proteomics and GeoMx spatial proteomics across **150 slides**, comprising 50 each from normal colon, adenoma, and carcinoma tissues. Functional evaluation of selected genes/proteins includes CRISPR-Cas9 and in vitro proliferation, migration, invasion, and colony-formation assays.

### Drug-target annotation and therapeutic evaluation

Risk proteins are mapped to drug-target interactions using **DrugBank, ChEMBL, the Therapeutic Target Database (TTD), and Open Targets**. The poster also describes target trial emulation using the Vanderbilt University Medical Center Synthetic Derivative (VUMC-SD), a resource containing more than 3.5 million electronic health records. The analytical framework uses inverse probability of treatment weighting (IPTW) and Cox proportional hazards models to compare cancer risk between focal-drug and control-drug groups.

## Repository contents

```text
PWAS_pQTLs_in_CRC/
|-- Abstract_Figure1.png   Study design and analytical framework
|-- code/                 Analysis code directory (currently empty)
|-- env/                  Environment directory (currently empty)
|-- res/                  Results and resources directory (currently empty)
|-- README.md             Project overview
`-- LICENSE               MIT License
```

The local `manuscript_text/` directory contains the AACR 2026 abstract and poster used to document the study. This directory is excluded from version control by `.gitignore`.

## Reproducibility and data access

The current repository does not yet include analysis scripts, environment specifications, input datasets, trained protein-prediction models, or result tables. The workflow above describes the study methods; executable reproduction instructions depend on those materials being added.

Reproducing the analyses requires the tissue proteomics and matched genotype data, CRC GWAS summary statistics, regulatory annotations, and relevant functional and drug-target resources. Spatial proteomics and VUMC-SD data are also needed for the corresponding follow-up analyses. Data access must follow the requirements of the respective cohorts and resources; access instructions are not currently provided in this repository.

## Citation

Qing Li et al. *Tissue-Based Proteome-Wide Association Study Identifies Novel Risk Proteins and Candidate Drug Targets for Colorectal Cancer*. [AACR 2026 abstract](https://aacrjournals.org/cancerres/article/86/7_Supplement/3607/778827).

## License

Repository code is released under the [MIT License](LICENSE). Access and reuse of external datasets and database content are governed by their respective terms.

## Contact

- Qing Li: [qing.li@vumc.org](mailto:qing.li@vumc.org)
- Xingyi Guo: [xingyi.guo@vumc.org](mailto:xingyi.guo@vumc.org)
