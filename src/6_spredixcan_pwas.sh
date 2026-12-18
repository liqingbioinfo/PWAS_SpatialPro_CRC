#!/bin/bash
#SBATCH --job-name=pwas_asso
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=2-00:00:00
#SBATCH --account=l2_bioinfo1

set -euo pipefail

# ==============================================================================
# 6_spredixcan_pwas.sh -- PWAS association: stage-5 protein model DB x CRC GWAS.
#
# Usage
#   bash   6_spredixcan_pwas.sh --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml
#   sbatch 6_spredixcan_pwas.sh --config config/config_crc_protein_gtex.yaml
#   bash   6_spredixcan_pwas.sh --config $CFG --cohort EUR     # one GWAS cohort only
#   bash   6_spredixcan_pwas.sh --config $CFG --throw          # real traceback on failure
#
# All settings come from the cohort YAML (PWAS$association); this script holds
# no paths of its own. Adapted from
# src/twas_example/asso_selectCT_addR2global.sh -- the tissue/cell-type
# arguments are gone (there is one protein model set per cohort) and the config
# is the same YAML the rest of the pipeline uses instead of asso.config.txt.
# conda activate spredixcan (or whatever env carries MetaXcan) before running.
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE=""
ONLY_COHORT=""
THROW_CLI=""
PYTHON_BIN="${PYTHON_BIN:-python}"

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --config) CONFIG_FILE="$2"; shift 2 ;;
        --cohort) ONLY_COHORT="$2"; shift 2 ;;
        # SPrediXcan swallows exceptions into "INFO - Unexpected error: ...".
        # --throw makes it re-raise, so the log carries the real traceback.
        --throw)  THROW_CLI="true";  shift ;;
        -h|--help)
            sed -n '15,30p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "unknown argument: $1" >&2; exit 1 ;;
    esac
done

if [[ -z "${CONFIG_FILE}" ]]; then
    mapfile -t hits < <(ls "${SCRIPT_DIR}"/../*/config/config_crc_protein_*.yaml 2>/dev/null || true)
    if [[ "${#hits[@]}" -ne 1 ]]; then
        echo "ERROR: pass the cohort config with --config PATH" >&2
        exit 1
    fi
    CONFIG_FILE="${hits[0]}"
fi
if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "ERROR: config not found: ${CONFIG_FILE}" >&2
    exit 1
fi

# ------------------------------------------------------------------------------
# Read the PWAS/association settings out of the YAML as shell assignments.
# ------------------------------------------------------------------------------
CFG_SH="$("${PYTHON_BIN}" - "${CONFIG_FILE}" <<'PY'
import os
import shlex
import sys

import yaml

cfg = yaml.safe_load(open(sys.argv[1]))
P = cfg.get("LEGACY_PWAS_TF51", cfg).get("PWAS") or sys.exit("ERROR: the cohort config has no PWAS block")
A = P.get("association") or sys.exit("ERROR: the config has no PWAS.association block")
remap = cfg.get("PATH_REMAP") or {}


def rp(path):
    """Same prefix rewrite as resolve_path() in the python/R stages."""
    if not path or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def need(d, key, where):
    v = d.get(key)
    if v in (None, ""):
        sys.exit(f"ERROR: {where}.{key} is required in the config")
    return v


def emit(name, value):
    print(f"{name}={shlex.quote(str(value))}")


emit("SPREDIXCAN", rp(need(A, "spredixcan", "PWAS.association")))
emit("ASSO_PYTHON_BIN", A.get("python_bin") or "python")
emit("MODEL_DIR", rp(need(P, "output_dir", "PWAS")))
emit("MODEL_PREFIX", need(P, "model_prefix", "PWAS"))
emit("ASSO_OUTPUT_DIR", rp(need(A, "output_dir", "PWAS.association")))
emit("SNP_COLUMN", A.get("snp_column") or "RSID")
emit("EFFECT_ALLELE_COLUMN", A.get("effect_allele_column") or "A1")
emit("NON_EFFECT_ALLELE_COLUMN", A.get("non_effect_allele_column") or "A2")
emit("BETA_COLUMN", A.get("beta_column") or "BETA")
emit("PVALUE_COLUMN", A.get("pvalue_column") or "P")
emit("VERBOSITY", A.get("verbosity", 1))
emit("SKIP_EXISTING", "true" if A.get("skip_existing", True) else "false")
emit("THROW_CFG", "true" if A.get("throw", False) else "false")
emit("EXPECTED_GWAS_FILES", A.get("expected_gwas_files", 22))

gwas = A.get("gwas") or sys.exit("ERROR: PWAS.association.gwas must list >=1 GWAS cohort")
names, dirs, patterns = [], [], []
for g in gwas:
    names.append(need(g, "name", "PWAS.association.gwas[]"))
    dirs.append(rp(need(g, "dir", "PWAS.association.gwas[]")))
    patterns.append(need(g, "pattern", "PWAS.association.gwas[]"))
print("GWAS_NAMES=({})".format(" ".join(shlex.quote(x) for x in names)))
print("GWAS_DIRS=({})".format(" ".join(shlex.quote(x) for x in dirs)))
print("GWAS_PATTERNS=({})".format(" ".join(shlex.quote(x) for x in patterns)))
PY
)"
eval "${CFG_SH}"

THROW="${THROW_CLI:-${THROW_CFG}}"
EXTRA_ARGS=()
# An `[[ ... ]] && cmd` one-liner returns 1 when the test is false and, under
# set -e, would abort the script. Use an if-block.
if [[ "${THROW}" == "true" ]]; then
    EXTRA_ARGS+=(--throw)
fi

MODEL_DB="${MODEL_DIR}/${MODEL_PREFIX}.db"
COVARIANCE="${MODEL_DIR}/${MODEL_PREFIX}_cov.txt.gz"
LOG_DIR="${ASSO_OUTPUT_DIR}/logs"
mkdir -p "${ASSO_OUTPUT_DIR}" "${LOG_DIR}"

echo "=============================================================================="
echo "PWAS association (stage 6)"
echo "=============================================================================="
echo "Config        : ${CONFIG_FILE}"
echo "SPrediXcan    : ${SPREDIXCAN}"
echo "Model DB      : ${MODEL_DB}"
echo "Covariance    : ${COVARIANCE}"
echo "Output        : ${ASSO_OUTPUT_DIR}"
echo "GWAS cohorts  : ${GWAS_NAMES[*]}"
echo "SNP column    : ${SNP_COLUMN} (effect ${EFFECT_ALLELE_COLUMN} / other ${NON_EFFECT_ALLELE_COLUMN})"
echo "Throw on error: ${THROW}"
echo "=============================================================================="

[[ -f "${SPREDIXCAN}" ]] || { echo "ERROR: SPrediXcan.py not found: ${SPREDIXCAN}" >&2; exit 1; }
[[ -s "${MODEL_DB}" ]]   || { echo "ERROR: model DB missing, run 5_pwas_db.R first: ${MODEL_DB}" >&2; exit 1; }
[[ -s "${COVARIANCE}" ]] || { echo "ERROR: covariance missing, run 5_pwas_db.R first: ${COVARIANCE}" >&2; exit 1; }

# ------------------------------------------------------------------------------
# SPrediXcan's CSV does not expose arbitrary "extra" columns, so merge the two
# model-performance fields in afterwards, keyed on gene. Standard library only.
# ------------------------------------------------------------------------------
append_model_r2() {
    local model_db="$1"
    local twas_csv="$2"

    "${ASSO_PYTHON_BIN}" - "${model_db}" "${twas_csv}" <<'PY'
import csv
import os
import sqlite3
import sys
import tempfile

db_path, csv_path = sys.argv[1], sys.argv[2]

if not os.path.isfile(db_path):
    raise SystemExit(f"ERROR: model DB not found: {db_path}")
if not os.path.isfile(csv_path):
    raise SystemExit(f"ERROR: PWAS CSV not found: {csv_path}")

required = ("gene", "R2_global", "r_squared_global")

con = sqlite3.connect(db_path)
try:
    db_cols = [r[1] for r in con.execute("PRAGMA table_info(extra)").fetchall()]
    missing = [c for c in required if c not in db_cols]
    if missing:
        raise SystemExit(
            "ERROR: DB extra table is missing field(s): " + ", ".join(missing)
            + f"\nDB: {db_path}\nObserved: " + ", ".join(db_cols)
        )
    rows = con.execute("SELECT gene, R2_global, r_squared_global FROM extra").fetchall()
finally:
    con.close()

by_gene = {}
duplicates = set()
for gene, r2_global, r_sq_global in rows:
    gene = "" if gene is None else str(gene)
    if gene in by_gene:
        duplicates.add(gene)
    else:
        by_gene[gene] = (r2_global, r_sq_global)

if duplicates:
    raise SystemExit(
        "ERROR: duplicated gene values in DB extra table; refusing ambiguous merge. "
        "Examples: " + ", ".join(sorted(duplicates)[:20])
    )

with open(csv_path, "r", newline="") as fh:
    reader = csv.DictReader(fh)
    if reader.fieldnames is None:
        raise SystemExit(f"ERROR: PWAS CSV has no header: {csv_path}")
    if "gene" not in reader.fieldnames:
        raise SystemExit(
            f"ERROR: PWAS CSV lacks a 'gene' column: {csv_path}\n"
            f"Observed: {', '.join(reader.fieldnames)}"
        )
    out_rows = list(reader)
    fields = list(reader.fieldnames)

for col in ("R2_global", "r_squared_global"):
    if col not in fields:
        fields.append(col)

matched = unmatched = 0
for row in out_rows:
    vals = by_gene.get(str(row.get("gene", "")))
    if vals is None:
        row["R2_global"] = ""
        row["r_squared_global"] = ""
        unmatched += 1
    else:
        row["R2_global"] = "" if vals[0] is None else vals[0]
        row["r_squared_global"] = "" if vals[1] is None else vals[1]
        matched += 1

directory = os.path.dirname(os.path.abspath(csv_path))
fd, tmp_path = tempfile.mkstemp(
    prefix=os.path.basename(csv_path) + ".", suffix=".tmp", dir=directory, text=True
)
os.close(fd)
try:
    with open(tmp_path, "w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(out_rows)
    os.replace(tmp_path, csv_path)
except Exception:
    try:
        os.remove(tmp_path)
    except OSError:
        pass
    raise

print(f"Appended DB performance fields: matched={matched}, unmatched={unmatched}")
PY
}

# ------------------------------------------------------------------------------
# Preflight: every requested GWAS cohort must exist and expose its chromosomes.
# ------------------------------------------------------------------------------
selected=()
for i in "${!GWAS_NAMES[@]}"; do
    if [[ -n "${ONLY_COHORT}" && "${GWAS_NAMES[$i]}" != "${ONLY_COHORT}" ]]; then
        continue
    fi
    selected+=("${i}")
done

if [[ "${#selected[@]}" -eq 0 ]]; then
    echo "ERROR: no GWAS cohort selected (--cohort ${ONLY_COHORT:-<none>}); configured: ${GWAS_NAMES[*]}" >&2
    exit 1
fi

for i in "${selected[@]}"; do
    gwas_dir="${GWAS_DIRS[$i]}"
    if [[ ! -d "${gwas_dir}" ]]; then
        echo "ERROR: GWAS directory not found for ${GWAS_NAMES[$i]}: ${gwas_dir}" >&2
        exit 1
    fi
    mapfile -t matched < <(
        find "${gwas_dir}" -maxdepth 1 -type f -printf '%f\n' \
        | grep -E "${GWAS_PATTERNS[$i]}" | sort -V || true
    )
    echo "${GWAS_NAMES[$i]} GWAS files matched: ${#matched[@]}"
    if [[ "${#matched[@]}" -ne "${EXPECTED_GWAS_FILES}" ]]; then
        echo "WARNING: expected ${EXPECTED_GWAS_FILES} files for ${GWAS_NAMES[$i]}, found ${#matched[@]}." >&2
    fi
done

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------
n_run=0; n_skip=0; n_failed=0

for i in "${selected[@]}"; do
    cohort="${GWAS_NAMES[$i]}"
    gwas_dir="${GWAS_DIRS[$i]}"
    gwas_pattern="${GWAS_PATTERNS[$i]}"

    output_file="${ASSO_OUTPUT_DIR}/${MODEL_PREFIX}.${cohort}.PWAS.csv"
    log_file="${LOG_DIR}/${MODEL_PREFIX}.${cohort}.SPrediXcan.log"

    if [[ "${SKIP_EXISTING}" == "true" && -s "${output_file}" ]]; then
        header="$(head -n 1 "${output_file}")"
        if [[ "${header}" != *"R2_global"* || "${header}" != *"r_squared_global"* ]]; then
            echo "ENRICH existing PWAS CSV with DB R2 fields: ${output_file}"
            if ! append_model_r2 "${MODEL_DB}" "${output_file}"; then
                echo "FAILED to enrich: ${output_file}" >&2
                n_failed=$((n_failed + 1)); continue
            fi
        fi
        echo "SKIP existing SPrediXcan run: ${output_file}"
        n_skip=$((n_skip + 1)); continue
    fi

    echo
    echo "=============================================================================="
    echo "Model        : ${MODEL_PREFIX}"
    echo "GWAS cohort  : ${cohort}"
    echo "GWAS folder  : ${gwas_dir}"
    echo "GWAS pattern : ${gwas_pattern}"
    echo "Output       : ${output_file}"
    echo "=============================================================================="

    if "${ASSO_PYTHON_BIN}" "${SPREDIXCAN}" \
        --model_db_path "${MODEL_DB}" \
        --covariance "${COVARIANCE}" \
        --gwas_folder "${gwas_dir}" \
        --gwas_file_pattern "${gwas_pattern}" \
        --snp_column "${SNP_COLUMN}" \
        --effect_allele_column "${EFFECT_ALLELE_COLUMN}" \
        --non_effect_allele_column "${NON_EFFECT_ALLELE_COLUMN}" \
        --beta_column "${BETA_COLUMN}" \
        --pvalue_column "${PVALUE_COLUMN}" \
        --output_file "${output_file}" \
        --verbosity "${VERBOSITY}" \
        "${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"}" \
        > "${log_file}" 2>&1
    then
        echo "SPrediXcan completed: ${output_file}"
        if append_model_r2 "${MODEL_DB}" "${output_file}"; then
            echo "DONE with R2 metadata: ${output_file}"
            n_run=$((n_run + 1))
        else
            echo "FAILED to append R2 metadata: ${output_file}" >&2
            n_failed=$((n_failed + 1))
        fi
    else
        echo "FAILED: ${MODEL_PREFIX} x ${cohort} (log: ${log_file})" >&2
        n_failed=$((n_failed + 1))
    fi
done

echo
echo "=============================================================================="
echo "Completed runs : ${n_run}"
echo "Skipped        : ${n_skip}"
echo "Failed runs    : ${n_failed}"
echo "Output dir     : ${ASSO_OUTPUT_DIR}"
echo "=============================================================================="

[[ "${n_failed}" -eq 0 ]]
