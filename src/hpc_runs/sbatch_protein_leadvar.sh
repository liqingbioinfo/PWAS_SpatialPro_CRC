#!/usr/bin/env bash
# From src/ on ACCRE: sbatch hpc_runs/sbatch_protein_leadvar.sh
#SBATCH --job-name=crc_leadvar
#SBATCH --account=l2_bioinfo1
#SBATCH --array=1-2
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from src}"
case "$SLURM_ARRAY_TASK_ID" in
  1) cohort=vumc ;;
  2) cohort=gtex ;;
  *) exit 2 ;;
esac
D="$PWD/GWAS_leadvar_coloc_SMR"
CFG="$PWD/config/config_crc_protein_$cohort.yaml"
module load python/3.12.4 arrow/25.0.0 r/4.5.0
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
set -u
export PYTHONNOUSERSITE=1
export TENSORQTL_PYTHON="${TENSORQTL_PYTHON:-$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
unset LEADVAR_OUT_DIR BF_RES_DIR BF_OUT_DIR CS_OUT_DIR
"$PLINK2_BIN" --version
test -x "$SMR_BIN" || { echo "Missing SMR: $SMR_BIN" >&2; exit 1; }
Rscript -e 'for(p in c("yaml","data.table","arrow","R.utils","coloc")) print(packageVersion(p))'
"$TENSORQTL_PYTHON" - "$CFG" <<'PY'
import sys, yaml, tensorqtl, pgenlib, pyarrow
from pathlib import Path
import re
cfg = yaml.safe_load(Path(sys.argv[1]).read_text())
q = cfg["Protein_QTLs"]
out = Path(q["lm_outdir"])
print("Output:", out)
if out.exists() and any(out.iterdir()):
    sys.exit(f"Existing results in {out}. Choose an empty output location before resubmission.")
required = [q["tensorqtl_bed_file"]]
required += [q["tensorqtl_gwasloci_regions"] + ext for ext in (".pgen", ".psam", ".pvar")]
for g in cfg["GWAS_SS"]:
    required.append(g["lead_variants"])
    matches = [p for p in Path(g["dir"]).glob("*") if re.search(g["pattern"], p.name)]
    if len(matches) != 22:
        sys.exit(f"Expected 22 GWAS files in {g['dir']}, found {len(matches)}")
    required.extend(matches)
missing = [str(p) for p in required if not Path(p).is_file() or not Path(p).stat().st_size]
if missing:
    sys.exit("Missing or empty inputs:\n" + "\n".join(missing))
PY
args=(--config "$CFG" --analysis Protein)
Rscript "$D/01_LeadVariants_Profile_lm_complete.R" "${args[@]}" --dry-run
Rscript "$D/01_LeadVariants_Profile_lm_complete.R" "${args[@]}"
Rscript "$D/01b_LeadVariants_BF_significant.R" "${args[@]}"
if Rscript - "$CFG" <<'RS'
q <- yaml::read_yaml(commandArgs(TRUE)[1])$Protein_QTLs
n <- sum(vapply(c(q$lm_cis,q$lm_trans), function(f) nrow(data.table::fread(f)), integer(1)))
message(n, " Bonferroni-significant pairs")
if (!n) quit(status=20)
RS
then
    bash "$D/run_bf_qtls.sh" "${args[@]}"
    Rscript "$D/coloc.R" "${args[@]}"
    bash "$D/GWAS_leadvar_run_SMR_HEIDI.sh" "${args[@]}"
    Rscript "$D/01d_LeadVariants_BF_significant_coloc_smrheidi.R" "${args[@]}"
else
    status=$?
    [[ $status == 20 ]] || exit "$status"
    echo "No selected pairs. Regional follow-up skipped."
fi

