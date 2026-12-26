# CRC colon protein analyses

Run cohort commands from `src` on ACCRE. The run guides cover environment setup, input checks, chromosome pilots and expected outputs.

| Cohort | Run guide | Configuration | PWAS submission |
| --- | --- | --- | --- |
| GTEx N107 | [GTEx](hpc_runs/2026-12-17_gtex_protein_m2.md) | [GTEx YAML](config/config_crc_protein_gtex.yaml) | `sbatch hpc_runs/sbatch_m2.sh gtex rebuild` |
| VUMC N323 | [VUMC](hpc_runs/2026-12-10_vumc_protein.md) | [VUMC YAML](config/config_crc_protein_vumc.yaml) | `sbatch hpc_runs/sbatch_m2.sh vumc rebuild` |

**Final PWAS inputs** are VUMC 15496202 and GTEx 15496189. See the
[release checks, meta-analysis and file retention plan](hpc_runs/PWAS_final.md).
Submission commands above are optional reruns.

## Check existing inputs

```bash
bash hpc_runs/run_m2.sh gtex check pwas
bash hpc_runs/run_m2.sh vumc check pwas
```

Use `check pqtl` after mapping to verify the prepared matrices and cis results.
These checks leave analytical outputs unchanged.

## Preparation and training

- [VUMC preprocessing](prep/1_preprocess_protein.R) handles sample median normalization and log2 transformation. The current YAML uses processed inputs. Rebuilding from raw data requires a separate PREPROCESS block with raw input and output paths. VUMC `pwas-prep` checks the supplied covariates and PEER files.
- [GTEx preparation](prep/1b_prepare_gtex.py) creates the donor subset from normalized eGTEx data. GTEx `pwas-prep` produces the observed matrix and estimates PEER factors from complete proteins.
- [M2/02](M2_BulkTranscriptomics/02_quantitative_trait_loci/) handles pQTL preparation and mapping. Use the cohort wrapper with `pqtl-prep` and `pqtl cis` for new runs.
- [M2/03](M2_BulkTranscriptomics/03_molecular_association_studies/) uses [2_xwas_models_covar.R](M2_BulkTranscriptomics/03_molecular_association_studies/2_xwas_models_covar.R) for both cohorts. Each array trains chromosomes 1–22 and schedules one database job after successful training. Run S-PrediXcan separately. Check the explicit association result paths before cross-cohort meta-analysis.

## Diagnostics and history

Use `python diag/check_variant_ids.py --config config/config_crc_protein_vumc.yaml --chroms 22` for the pQTL genotype IDs. Add `--source pwas` to inspect the training dosages.

The shared runner calls [the shared checker](diag/check_m2.py). Run
`python tests/test_gtex_m2.py` with local GTEx inputs for a regression test.
Use [M2/02 setup](M2_BulkTranscriptomics/02_quantitative_trait_loci/setup_env.sh)
for Python and the cohort run guides for R. Keep `renv.lock` beside `renv/`.

The [pre-M2 archive](Archive/pre_M2/) holds the earlier scripts, GTEx notebook,
Python environment files and original guide. Historical commands assume the old layout.
