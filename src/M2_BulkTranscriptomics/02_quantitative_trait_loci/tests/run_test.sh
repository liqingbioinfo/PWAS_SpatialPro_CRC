#!/usr/bin/env bash
# End-to-end test of stages 1-6 on synthetic data (PCA hidden factors; no peertool needed).
#   bash tests/run_test.sh [work_dir]          needs: .venv from setup_env.sh (else python3) with pandas, numpy, scipy, pyyaml,
#                                              tensorqtl (+ torch, Pgenlib); plink2 on PATH
# Checks: both position routes (GTF TSS, positions file) run end to end; the cis permutation pass finds
# the simulated cis-QTLs and their top variant is the simulated causal variant for most of them.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="${1:-$(mktemp -d)}"
if [ -n "${PYTHON:-}" ]; then PY="$PYTHON"
elif [ -x "$HERE/.venv/bin/python" ]; then PY="$HERE/.venv/bin/python"   # environment from setup_env.sh
else PY=python3; fi
command -v plink2 >/dev/null || { echo "plink2 not on PATH (module load plink2, or add it to PATH)"; exit 1; }
"$PY" "$HERE/tests/make_synthetic_data.py" "$WORK"
for c in 21 22; do
  plink2 --vcf "$WORK/genotypes/chr$c.vcf" --make-pgen --out "$WORK/genotypes/chr$c" > /dev/null
done
for route in gtf positions; do
  cfg="$WORK/config_$route.yaml"
  echo "================ route: $route ================"
  "$PY" "$HERE/1_prepare_phenotype.py" --config "$cfg"
  "$PY" "$HERE/2_hidden_factors.py"    --config "$cfg"
  "$PY" "$HERE/3_residualize.py"       --config "$cfg"
  "$PY" "$HERE/4_filter_impute.py"     --config "$cfg"
  "$PY" "$HERE/5_phenotype_bed.py"     --config "$cfg"
  "$PY" "$HERE/6_qtl_map.py"           --config "$cfg" --mode all
done
# per-chromosome jobs (as HPC array tasks) + one FDR calibration must equal the whole-genome run
cfg="$WORK/config_gtf.yaml"; d="$WORK/results_gtf/6_qtl"
cp "$d/toy.cis_qtl.txt.gz" "$WORK/whole_genome.cis_qtl.txt.gz"
for c in 21 22; do "$PY" "$HERE/6_qtl_map.py" --config "$cfg" --mode cis_permutation --chrom $c; done
"$PY" "$HERE/6_qtl_map.py" --config "$cfg" --mode cis_fdr
"$PY" - "$WORK" <<'EOF'
import sys, pandas as pd
w = sys.argv[1]
truth = pd.read_csv(f"{w}/truth.tsv", sep="\t").set_index("feature_id")
for route in ("gtf", "positions"):
    r = pd.read_csv(f"{w}/results_{route}/6_qtl/toy.cis_qtl.txt.gz", sep="\t", index_col=0)
    q = "qval" if "qval" in r.columns else "pval_beta_bh"
    sig = set(r.index[r[q] <= 0.05])
    t = truth.index
    hit = len(sig & set(t))
    lead = sum(r.loc[f, "variant_id"] == truth.loc[f, "causal_variant"] for f in t if f in r.index)
    false = len(sig - set(t))
    print(f"{route}: {hit}/{len(t)} simulated cis-QTLs significant; lead = causal variant for {lead}; "
          f"{false} significant null features")
    assert hit >= 0.8 * len(t), "too few simulated cis-QTLs detected"
    assert lead >= 0.7 * len(t), "lead variants do not match the simulated causal variants"
    assert false <= 0.1 * len(sig) + 2, "too many null features significant"
w1 = pd.read_csv(f"{w}/whole_genome.cis_qtl.txt.gz", sep="\t", index_col=0)
w2 = pd.read_csv(f"{w}/results_gtf/6_qtl/toy.cis_qtl.txt.gz", sep="\t", index_col=0).loc[w1.index]
q = "qval" if "qval" in w1.columns else "pval_beta_bh"
assert (w1["variant_id"] == w2["variant_id"]).all() and ((w1[q] - w2[q]).abs() <= 1e-8 + 1e-6 * w1[q].abs()).all(), \
    "per-chromosome + cis_fdr differs from the whole-genome run"
print("per-chromosome + cis_fdr: identical to the whole-genome run")
print("PASS")
EOF
