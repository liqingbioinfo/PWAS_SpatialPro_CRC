# M2 bulk molecular analyses

Use these modules for new runs.

| Module | Purpose | Entry point |
| --- | --- | --- |
| [02_quantitative_trait_loci](02_quantitative_trait_loci/README.md) | Phenotypes, PEER, residuals and QTL mapping | Run hpc_run.sh in 02 |
| [03_molecular_association_studies](03_molecular_association_studies/README.md) | Elastic Net, model databases and S-PrediXcan | Run run_pwas.sh in 03 |

## Project runs

For GTEx, follow the [GTEx instructions](../hpc_runs/2026-12-17_gtex_protein_m2.md) and use
[run_m2.sh](../hpc_runs/run_m2.sh) with `gtex` as the first argument from src. Keep the imputed pQTL and
observed PWAS branches separate. The project YAML files live in [src/config](../config/).

For VUMC, see the [recorded pQTL commands](../hpc_runs/2026-12-10_vumc_protein.md).

## Examples and history

The 02 module contains the example CSVs and synthetic tests. The tutorial
also requires external genotype files and a GTF. New tutorial outputs use
the module-relative results directories. The [saved tutorial outputs](results/)
remain here for reference.

[Archived QTL scripts](../Archive/M2_2026-12-17/ARCHIVE.md) preserve the old
root-level implementation, its configuration, tests, environment files and original scripts.
