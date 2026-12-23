#!/bin/bash
#SBATCH --job-name=vumc_m2
#SBATCH --account=l2_bioinfo1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

# From src on ACCRE: sbatch hpc_runs/sbatch_vumc_m2.sh
# Slurm spools the script, so locate the checkout via the submission directory.
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the project src directory}"
if [[ "${PWD##*/}" == hpc_runs ]]; then cd ..; fi
script="$PWD/hpc_runs/sbatch_vumc_m2.sh"
[[ -f "$script" && -f hpc_runs/run_vumc_m2.sh && -f config/config_crc_protein_vumc.yaml ]] || {
    echo "Submit from PWAS_SpatialPro_CRC/src or src/hpc_runs" >&2; exit 2
}
module load python/3.12.4 arrow/25.0.0 r/4.5.0
set -u
export PYTHONNOUSERSITE=1
export PYTHON_BIN="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
[[ -x "$PYTHON_BIN" ]] || { echo "Missing M2 Python: $PYTHON_BIN" >&2; exit 1; }

# The M2 runner selects the trainer from the cohort YAML for each array task.
"$PYTHON_BIN" - <<'PY'
import yaml
with open("config/config_crc_protein_vumc.yaml", encoding="utf-8") as f:
    cfg = yaml.safe_load(f)
p = cfg["PWAS"]
if p.get("trainer") != "2_xwas_models_covar.R":
    raise SystemExit("Expected PWAS.trainer = 2_xwas_models_covar.R")
if list(map(int, p.get("chromosomes") or cfg["CHROMS"])) != list(range(1, 23)):
    raise SystemExit("The VUMC array requires chromosomes 1-22")
PY

case "${1:-submit}" in
    submit|rebuild)
        [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]] || {
            echo "Do not use --array with submit. For a manual array use train." >&2; exit 2
        }
        # Check archived protein, covariate and PEER files before training.
        bash hpc_runs/run_vumc_m2.sh check pwas
        bash hpc_runs/run_vumc_m2.sh pwas-prep
        limit="${VUMC_MAX_PARALLEL:-4}"
        [[ "$limit" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || { echo "Use a limit from 1 to 22" >&2; exit 2; }
        logs="$PWD/../data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_$SLURM_JOB_ID"
        mkdir -p "$logs"
        cfg="$logs/config_crc_protein_vumc.yaml"
        if [[ ${1:-submit} == rebuild ]]; then
            "$PYTHON_BIN" hpc_runs/rebuild_config.py "config/config_crc_protein_vumc.yaml" "$cfg"
        else
            cp "config/config_crc_protein_vumc.yaml" "$cfg"
        fi
        module list > "$logs/modules.txt" 2>&1
        echo "Logs: $logs"
        array=$(sbatch --parsable --job-name=vumc_train --array="1-22%$limit" \
            --output="$logs/train-%A_%a.out" --error="$logs/train-%A_%a.err" "$script" train "$cfg")
        array=${array%%;*}
        [[ "$array" =~ ^[0-9]+$ ]] || { echo "Unexpected array ID: $array" >&2; exit 1; }
        echo "Training array: $array"
        db=$(sbatch --parsable --job-name=vumc_db --dependency="afterok:$array" \
            --kill-on-invalid-dep=yes --output="$logs/db-%j.out" --error="$logs/db-%j.err" "$script" db "$cfg")
        echo "Database job: ${db%%;*}"
        ;;
    train)
        if [[ -n "${2:-}" ]]; then export VUMC_PWAS_CONFIG="$2"; fi
        chrom="${SLURM_ARRAY_TASK_ID:?Use sbatch --array=1-22%4 hpc_runs/sbatch_vumc_m2.sh train}"
        [[ "$chrom" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || exit 2
        exec bash hpc_runs/run_vumc_m2.sh pwas --chrom "$chrom" --to 2
        ;;
    db)
        if [[ -n "${2:-}" ]]; then export VUMC_PWAS_CONFIG="$2"; fi
        [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]] || { echo "Submit db once without --array" >&2; exit 2; }
        exec bash hpc_runs/run_vumc_m2.sh pwas --from 3 --to 3
        ;;
    *) echo "Expected submit, rebuild, train or db" >&2; exit 2 ;;
esac
