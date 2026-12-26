# Final CRC PWAS inputs and retention plan

| Cohort | Parent job | Models per release | Guide |
| --- | ---: | ---: | --- |
| VUMC | 15496202 | 2,021 | [Parameters and CSVs](2026-12-10_vumc_protein.md) |
| GTEx | 15496189 | 1,313 | [Parameters and CSVs](2026-12-17_gtex_protein_m2.md) |

The two current cohort YAMLs in `src/config` select EUR and Multi explicitly through
`PWAS.association.result_files`. Model and association directories point to VUMC 15496202 and GTEx 15496189.
The shared Slurm launcher isolates new training in separate job directories. Leave the original Slurm YAML snapshots unchanged.
They record training inputs and may still refer to previous association releases.

## HPC scripts

Run from `src`. Replace `<cohort>` with `vumc` or `gtex`. The two shared
M2 scripts now take the cohort as their first argument. Use the cohort guides
above for modules, preparation and retries.

| Task | Command or helper | Scope |
| --- | --- | --- |
| Check inputs or run individual stages | `bash hpc_runs/run_m2.sh <cohort> check pwas` | Also accepts `check pqtl`, `pqtl-prep`, `pqtl`, `pwas-prep` and `pwas` |
| Optional model rebuild | `sbatch hpc_runs/sbatch_m2.sh <cohort> rebuild` | Reuses PEER, trains chromosomes 1–22 and builds the database after successful training. Run S-PrediXcan separately in B4 |
| Prepare an isolated YAML | [rebuild_config.py](rebuild_config.py) | Used by the rebuild and pilot commands to keep final models intact |
| PWAS follow-up | `sbatch hpc_runs/sbatch_pwas47.sh` | Submit once for 39 EUR and 40 Multi hits. Each uses the P-driven cohort’s cis-pQTLs |
| GWAS lead-variant follow-up | `sbatch hpc_runs/sbatch_protein_leadvar.sh` | Submit once for both cohorts. Runs lead regression, selection and regional follow-up |

The two follow-up arrays are independent. For the existing 47 PWAS hits, go
directly to section C of either cohort guide. Rebuilding is optional.
The rebuild defaults are 22 concurrent chromosomes for VUMC and 4 for GTEx.
Parent logs use `crc_m2-<jobid>.out` and `.err`. Child jobs retain their cohort names.

## Verify the four inputs

Run from the repository root. The checksums below normalize Windows CRLF to LF.
Stop if the check fails and compare the copy against the original job outputs.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC || exit 1
python3 - <<'PY'
from pathlib import Path
from hashlib import sha256
manifest = '''4dbd6a49ac62500d56de1815aa1b832242c779332d5b1afb226b368b1cf0dc24  data/02_GTEx_colon_protein/M2_GTEx/run_records/slurm_15496189/pwas_models_covar/SPrediXcan_PWAS_association/GTEx_N107_observed_CRC180K.EUR.PWAS.csv
f03d48a0b3fb7186c2e40bc1ff13b4aba7adf05afd3a045b85fabaa7885a85ea  data/02_GTEx_colon_protein/M2_GTEx/run_records/slurm_15496189/pwas_models_covar/SPrediXcan_PWAS_association/GTEx_N107_observed_CRC180K.Multi.PWAS.csv
e65c9f3af553aad4bce65618fc557ed2ecf57f3f8ce993e0ce177d98ae0ad55c  data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_15496202/pwas_models_covar/SPrediXcan_PWAS_association/VUMC_N323_EUR180K_addCovPEER1_noinv.EUR.PWAS.csv
ed46c93e2af7da4cafc77e30cf54bebafd5e13982c0d4393362276a20583f0a9  data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_15496202/pwas_models_covar/SPrediXcan_PWAS_association/VUMC_N323_EUR180K_addCovPEER1_noinv.Multi.PWAS.csv'''
for row in manifest.splitlines():
    digest, path = row.split(maxsplit=1)
    content = Path(path).read_bytes().replace(b'\r\n', b'\n')
    if sha256(content).hexdigest() != digest:
        raise SystemExit(f"Checksum mismatch for {path}")
    print("Verified", path)
PY
```

## Cross-cohort meta-analysis

After verification, run on an ACCRE compute node with R packages yaml, data.table
and dplyr. The script records whether ACAT or its internal implementation was used.
Match on `gene_name`, keep `R2_global > 0.01`, and process EUR and Multi separately.
Check the output cohort labels and coverage. Shared proteins and single-cohort
proteins contribute different amounts of evidence. The two GWAS releases can overlap.

```bash
cd /data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC/src || exit 1
set -eo pipefail
module load r/4.5.0
Rscript -e 'stopifnot(all(vapply(c("yaml","data.table","dplyr"), requireNamespace, logical(1), quietly=TRUE)))'
META=../data/pwas_cross_cohort_meta/final_15496202_15496189
mkdir -p ../data/pwas_cross_cohort_meta
mkdir "$META"
Rscript M2_BulkTranscriptomics/03_molecular_association_studies/5_pwas_cross_cohort_meta.R \
    --config config/config_crc_protein_vumc.yaml \
    --config config/config_crc_protein_gtex.yaml \
    --output-dir "$META" --min-r2-global 0.01 2>&1 | tee "$META/run.log"
cat "$META/PWAS_CauchyMeta.summary.csv"
```

The new directory must be absent before this command. Choose a new directory
for an independent repeat. The older top-level `PWAS_CauchyMeta.*` files use
GTEx TF51 and historical VUMC inputs. Keep them separate from the final analysis.
For the 47 significant proteins, follow section C in either guide and submit
[sbatch_pwas47.sh](sbatch_pwas47.sh) once for both cohorts and both GWAS releases.
Section D is an independent lead-variant screen.

## File retention

**Keep both selected run directories intact.** Protect the four CSVs, retained
model summaries, SQLite databases, covariance archives, run YAMLs, environment
records, logs and chromosome outputs. Keep original protein matrices, genotypes,
mapping files, covariates, PEER inputs and factors, GWAS and LD resources, and
pQTL inputs including nominal cis pairs. Do not use this review to prune HPC files
that were absent locally. The local GTEx run contains only summaries and CSVs.
Verify the GTEx database, covariance and run provenance on HPC before retiring
other copies. Preserve sensitive sample mappings in approved storage.

### Completed local archive

Both previous top-level M2 `pwas_models_covar` directories were archived in
`data/Archive/PWAS_pre_rebuild/` on the Windows checkout. These local ZIPs
and checksum lists are excluded from Git. They do not transfer to HPC on pull.
Keep a separate backup in approved storage. No HPC cleanup was performed.

| Archive | Files verified | Identical to final copies | Distinct files preserved |
| --- | ---: | ---: | ---: |
| `VUMC_previous_pwas_models_covar.zip` | 157 | 115 | 42 |
| `GTEx_previous_pwas_models_covar.zip` | 25 | 16 | 9 |

The GTEx archive covers the available local summaries and association tables.
After SHA-256 verification of every archived file, both superseded working
directories were removed. All 1,060 other local data files matched their
pre-cleanup hashes. The [duplicate inventory](../metadata/PWAS_duplicate_candidates.tsv)
records the 131 original pairs for audit. Do not delete the retained copies.

To recover an earlier set, verify the ZIP against `archives.sha256`, then
extract it into an empty directory outside the active checkout. Entries use
repository-relative paths under `data/`. Check the extracted files against
`archived_files.sha256`. The separate `protected_before.sha256` records the
other local data files at cleanup time.

### Other records retained

- Keep `01_VUMC_colon_protein/PWAS_202611/` for historical comparisons. Its
  filtered 2,024-model set differs from the final 2,021-model set.
- The local VUMC records `slurm_15443589` and `slurm_15443929` contain only YAMLs
  and module lists. They are small and document earlier runs.
- Leave GTEx `pqtl_knn10` and `pqtl_knn10_residuals` separate. Their output
  archives differ and serve different analyses.
