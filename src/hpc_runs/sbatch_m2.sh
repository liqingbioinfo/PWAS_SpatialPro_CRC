#!/bin/bash
#SBATCH --job-name=crc_m2
#SBATCH --account=l2_bioinfo1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

# From src on ACCRE: sbatch hpc_runs/sbatch_m2.sh {vumc|gtex} rebuild
# Slurm spools the script, so locate the checkout via the submission directory.
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the project src directory}"
if [[ "${PWD##*/}" == hpc_runs ]]; then cd ..; fi
case "${1:-}" in
    vumc) root=01_VUMC_colon_protein/M2_VUMC; limit="${VUMC_MAX_PARALLEL:-22}" ;;
    gtex) root=02_GTEx_colon_protein/M2_GTEx; limit="${GTEX_MAX_PARALLEL:-4}" ;;
    *) echo "Expected vumc or gtex before the action" >&2; exit 2 ;;
esac
cohort=$1
shift
script="$PWD/hpc_runs/sbatch_m2.sh"
yaml="config/config_crc_protein_${cohort}.yaml"
runner=(bash hpc_runs/run_m2.sh "$cohort")
[[ -f "$script" && -f hpc_runs/run_m2.sh && -f "$yaml" ]] || {
    echo "Submit from PWAS_SpatialPro_CRC/src or src/hpc_runs" >&2; exit 2
}
module load python/3.12.4 arrow/25.0.0 r/4.5.0
set -u
export PYTHONNOUSERSITE=1
export PYTHON_BIN="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
[[ -x "$PYTHON_BIN" ]] || { echo "Missing M2 Python: $PYTHON_BIN" >&2; exit 1; }

if [[ $cohort == vumc ]]; then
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
fi

case "${1:-submit}" in
    submit|rebuild)
        [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]] || {
            echo "Do not use --array with submit. For a manual array use train." >&2; exit 2
        }
        # Check archived protein, covariate and PEER files before training.
        "${runner[@]}" check pwas
        # Rebuilds reuse the existing PEER design in both cohorts.
        "${runner[@]}" pwas --to 2 --dry-run
        [[ "$limit" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || { echo "Use a limit from 1 to 22" >&2; exit 2; }
        logs="$PWD/../data/$root/run_records/slurm_$SLURM_JOB_ID"
        mkdir -p "$logs"
        cfg="$logs/${yaml##*/}"
        # Always isolate new training from the selected final model set.
        "$PYTHON_BIN" hpc_runs/rebuild_config.py "$yaml" "$cfg"
        module list > "$logs/modules.txt" 2>&1
        echo "Logs: $logs"
        array=$(sbatch --parsable --job-name="${cohort}_train" --array="1-22%$limit" \
            --output="$logs/train-%A_%a.out" --error="$logs/train-%A_%a.err" "$script" "$cohort" train "$cfg")
        array=${array%%;*}
        [[ "$array" =~ ^[0-9]+$ ]] || { echo "Unexpected array ID: $array" >&2; exit 1; }
        echo "Training array: $array"
        db=$(sbatch --parsable --job-name="${cohort}_db" --dependency="afterok:$array" \
            --kill-on-invalid-dep=yes --output="$logs/db-%j.out" --error="$logs/db-%j.err" "$script" "$cohort" db "$cfg")
        echo "Database job: ${db%%;*}"
        ;;
    train)
        export "${cohort^^}_PWAS_CONFIG=${2:?Pass the run-specific YAML for this job}"
        chrom="${SLURM_ARRAY_TASK_ID:?Use sbatch --array=1-22 hpc_runs/sbatch_m2.sh $cohort train}"
        [[ "$chrom" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || exit 2
        exec "${runner[@]}" pwas --chrom "$chrom" --to 2
        ;;
    db)
        export "${cohort^^}_PWAS_CONFIG=${2:?Pass the run-specific YAML for this job}"
        [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]] || { echo "Submit db once without --array" >&2; exit 2; }
        exec "${runner[@]}" pwas --from 3 --to 3
        ;;
    *) echo "Expected submit, rebuild, train or db" >&2; exit 2 ;;
esac
