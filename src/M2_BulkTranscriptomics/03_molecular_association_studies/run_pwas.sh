#!/usr/bin/env bash
# GTEx and VUMC use PWAS.trainer = 3_xwas_models_covar.R (default stages 2-3).
# Stage 4 requires explicit --from 4 or --to 4. Other configs retain the residual trainer.
# Run the PWAS workflow in order on the outputs of 02_quantitative_trait_loci:
#   1 genotype -> .traw   2 per-chromosome models   3 model DB   4 S-PrediXcan   [5 cross-cohort meta, separate]
#
#   bash run_pwas.sh config/pwas.yaml                    # stages 1-4 (stage 2 for every CHROMS entry)
#   bash run_pwas.sh config/pwas.yaml --dry-run          # check every input, compute nothing
#   bash run_pwas.sh config/pwas.yaml --from 3           # resume at a stage (1|2|3|4)
#   bash run_pwas.sh config/pwas.yaml --to 3             # stop after a stage (e.g. build the DB, no GWAS yet)
#   bash run_pwas.sh config/pwas.yaml --chrom 22         # stage 2 for one chromosome (SLURM array: --chrom $SLURM_ARRAY_TASK_ID)
# Stage 5 (not run here) needs two configs: Rscript 5_pwas_cross_cohort_meta.R --config A.yaml --config B.yaml --output-dir DIR
# Needs: Rscript with the packages from `Rscript setup_renv.R` (renv.lock), plink2 on PATH, python with PyYAML;
# stage 4 also needs MetaXcan (PWAS.association.spredixcan, python_bin). Run from this folder.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

CFG="${1:?usage: bash run_pwas.sh config/pwas.yaml [--dry-run] [--from STAGE] [--to STAGE] [--chrom C]}"; shift
FROM=1; TO=4; DRY=""; ONE=""; TO_SET=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run) DRY=1; shift ;;
    --from) FROM="$2"; shift 2 ;;
    --to)   TO="$2"; TO_SET=1; shift 2 ;;
    --chrom) ONE="$2"; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ -f "$CFG" ]] || { echo "config not found: $CFG (copy config/pwas.example.yaml)"; exit 1; }
# The config readers (here and in stages 1 and 4) need a Python with PyYAML. Use PYTHON_BIN if set, else the
# first of: 02's .venv, python3, python that can import yaml.
if [[ -z "${PYTHON_BIN:-}" ]]; then
  for cand in ../02_quantitative_trait_loci/.venv/bin/python python3 python; do
    if command -v "$cand" >/dev/null 2>&1 && "$cand" -c "import yaml" 2>/dev/null; then PYTHON_BIN="$cand"; break; fi
  done
fi
[[ -n "${PYTHON_BIN:-}" ]] || { echo "ERROR: no Python with PyYAML found. Set PYTHON_BIN=/path/to/python (02's .venv has it: ../02_quantitative_trait_loci/.venv/bin/python)"; exit 1; }
export PYTHON_BIN
order=(1 2 3 4)
idx() { for i in "${!order[@]}"; do [[ "${order[$i]}" == "$1" ]] && { echo "$i"; return; }; done; echo "bad stage: $1" >&2; exit 1; }
run_stage() { local s="$1"; [[ $(idx "$s") -ge $(idx "$FROM") && $(idx "$s") -le $(idx "$TO") ]]; }

# values from the YAML: chromosomes, the residual matrix 02 wrote, and the placeholder check
CFG_SH="$("$PYTHON_BIN" - "$CFG" <<'PY'
import sys, yaml, shlex
c = yaml.safe_load(open(sys.argv[1])); P = c["PWAS"]
ch = P.get("chromosomes") or c.get("CHROMS") or list(range(1, 23))
print("CHROMS=(%s)" % " ".join(str(x) for x in ch))
print("TRAINER=%s" % shlex.quote(P.get("trainer", "2_pwas_models.R")))
print("RESID=%s" % shlex.quote(str(P.get("residuals_file", ""))))
print("GTF=%s" % shlex.quote(str(P.get("gene_annot_file") or c.get("gene_annot_file") or "")))
print("SPREDIXCAN=%s" % shlex.quote(str((P.get("m2_association") or P.get("association") or {}).get("spredixcan", ""))))
PY
)" || { echo "ERROR: could not read $CFG with $PYTHON_BIN"; exit 1; }
eval "$CFG_SH"
# GTEx and VUMC reuse .traw files. A pilot cannot build a pooled database.
case "$TRAINER" in
  2_pwas_models.R) ;;
  3_xwas_models_covar.R)
    [[ $FROM != 1 ]] || FROM=2
    if [[ -z $TO_SET ]]; then
      if [[ -n $ONE ]]; then TO=2
      elif [[ $FROM == 4 ]]; then TO=4
      else TO=3; fi
    fi
    if [[ -n $ONE && ( $FROM != 2 || $TO != 2 ) ]]; then
      echo "Use --chrom for training only (--to 2)" >&2; exit 2
    fi
    if [[ -n $DRY && $FROM != 2 ]]; then
      echo "--dry-run checks trainer inputs only" >&2; exit 2
    fi ;;
  *) echo "Unsupported PWAS trainer: $TRAINER" >&2; exit 2 ;;
esac
if [[ ! $FROM =~ ^[1-4]$ || ! $TO =~ ^[1-4]$ || $FROM -gt $TO ]]; then
  echo "Invalid stage range: $FROM .. $TO" >&2; exit 2
fi
[[ -n "$ONE" ]] && CHROMS=("$ONE")

echo "python    : $PYTHON_BIN"; echo "config    : $CFG"; echo "chromosomes: ${CHROMS[*]}"; echo "stages    : $FROM .. $TO ${DRY:+(dry run)}"
if [[ $TRAINER == 2_pwas_models.R ]]; then
[[ -s "$RESID" ]] || { echo "ERROR: 02 residuals not found: $RESID"; echo "Run 02 stages 1-3 first (cd ../02_quantitative_trait_loci && bash hpc_run.sh example)."; exit 1; }
[[ "$GTF" != /path/to/* && -s "$GTF" ]] || { echo "ERROR: set gene_annot_file in $CFG to an existing GTF (now: ${GTF:-<unset>})"; exit 1; }
fi
if { run_stage 2 || run_stage 3; } && [[ ! -f renv/activate.R && -z "${PWAS_RENV_ACTIVATE:-}" ]]; then
  echo "NOTE: no renv environment here (renv/activate.R); the R packages must come from your own library. To create it: Rscript setup_renv.R"
fi
if run_stage 4 && [[ "$SPREDIXCAN" == /path/to/* ]]; then
  echo "ERROR: stage 4 needs PWAS.association.spredixcan and a gwas entry in $CFG; use --to 3 to stop at the model DB"; exit 1; fi

if run_stage 1; then
  echo "== 1 genotype -> .traw"
  [[ -n "$DRY" ]] || bash 1_genotype_to_traw.sh --config "$CFG" ${ONE:+--chrom "$ONE"}
fi
if run_stage 2; then
  for C in "${CHROMS[@]}"; do
    echo "== 2 models, chr$C"
    if [[ -n "$DRY" ]]; then
      if [[ "$TRAINER" == 2_pwas_models.R ]] && run_stage 1; then
        Rscript "$TRAINER" --config "$CFG" --chrom "$C" --dry-run || echo "  (check stage 1 inputs)"
      else
        Rscript "$TRAINER" --config "$CFG" --chrom "$C" --dry-run
      fi
    else
      Rscript "$TRAINER" --config "$CFG" --chrom "$C"
    fi
  done
fi
if run_stage 3; then
  echo "== 3 model DB"
  [[ -n "$DRY" ]] || Rscript 3_pwas_db.R --config "$CFG"
fi
if run_stage 4; then
  echo "== 4 S-PrediXcan"
  [[ -n "$DRY" ]] || bash 4_spredixcan_pwas.sh --config "$CFG"
fi
echo "done."
