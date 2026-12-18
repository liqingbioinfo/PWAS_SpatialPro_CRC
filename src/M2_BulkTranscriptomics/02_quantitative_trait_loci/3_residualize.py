#!/usr/bin/env python3
"""
3_residualize.py -- stage 3: per-feature OLS residuals on known covariates + hidden factors.

y_feature = intercept + covariates + hidden factors + residual, fitted on the samples where the
feature is observed. Residuals are NA exactly where the input was NA -- nothing is imputed here.

  RESIDUALS.input            full (default) | complete
                             full: the gapped matrix; each feature is fitted on its own observed
                             samples, so stage 4 can still rescue features with a few gaps.
                             complete: the matrix the factors were estimated on (no gaps).
  RESIDUALS.min_residual_df  skip a feature unless n_observed - rank(design) exceeds this (default 30)
  RESIDUALS.inverse_normal   also write a rank-INT of the residuals (default false)

Why residualize here instead of giving tensorQTL the covariates? Either is valid when the phenotype has
no missing values. Residualizing first lets each feature use its own observed samples, and the same
residual matrix can feed other analyses (TWAS/PWAS model training). Do not do both: stage 6 passes no
covariates for a residual phenotype.

Output (OUTPUT.dir/3_residuals/): <COHORT>.residuals.csv (features x samples) [and .residuals.int.csv]
Usage:  python 3_residualize.py --config config/my_qtl.yaml

Provenance: generalized in 2026-12 by Qing (Leah) Li from 3_residualize_protein.py.
"""
import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qtl_common import banner, die, ensure_dir, get, int_rows_nan_safe, load_config, paths, require_fresh


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--section", choices=("PQTL", "PWAS_PREP"), default="PQTL")
    a = ap.parse_args()
    cfg = load_config(a.config, a.section)
    P = paths(cfg)
    banner("stage 3 · residualize", a.config, cfg)

    which = get(cfg, "RESIDUALS.input", "full")
    if which not in ("full", "complete"):
        die("RESIDUALS.input must be full or complete")
    min_df = int(get(cfg, "RESIDUALS.min_residual_df", 30))
    require_fresh(P[which], [], "1_prepare_phenotype.py")
    require_fresh(P["design"], [P["complete"], P["covariates"]], "2_hidden_factors.py")

    expr = pd.read_csv(P[which], index_col=0)                     # features x samples
    expr.columns = expr.columns.astype(str)
    design = pd.read_csv(P["design"], sep="\t", index_col=0).T    # samples x terms
    design.index = design.index.astype(str)
    samples = [s for s in expr.columns if s in set(design.index)]
    if len(samples) != expr.shape[1]:
        print(f"  {expr.shape[1] - len(samples)} phenotype sample(s) have no design row and are dropped")
    expr, design = expr[samples], design.loc[samples].astype(float)
    X = np.column_stack([np.ones(len(samples)), design.to_numpy()])
    rank = np.linalg.matrix_rank(X)
    print(f"  input  : {which} matrix, {expr.shape[0]} features x {len(samples)} samples, "
          f"{int(expr.isna().sum().sum())} missing")
    print(f"  design : intercept + {design.shape[1]} terms, rank {rank}")

    vals = expr.to_numpy(float)
    out = np.full_like(vals, np.nan)
    pattern_cache = {}
    n_fit = n_skip = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for i in range(vals.shape[0]):
            ok = ~np.isnan(vals[i])
            if ok.sum() - rank <= min_df:
                n_skip += 1
                continue
            key = ok.tobytes()
            if key not in pattern_cache:                          # features sharing a missingness
                if len(pattern_cache) > 2000:                     # pattern share one pseudo-inverse
                    pattern_cache.clear()                         # (p x n, small); bounded memory
                pattern_cache[key] = np.linalg.pinv(X[ok])
            y = vals[i, ok]
            out[i, ok] = y - X[ok] @ (pattern_cache[key] @ y)
            n_fit += 1
    resid = pd.DataFrame(out, index=expr.index, columns=samples)
    print(f"  fitted : {n_fit} features; skipped {n_skip} (residual df <= {min_df})")

    ensure_dir(P["residuals"])
    resid.to_csv(P["residuals"])
    print(f"  wrote  : {P['residuals']}")
    if get(cfg, "RESIDUALS.inverse_normal", False):
        int_rows_nan_safe(resid).to_csv(P["residuals_int"])
        print(f"  wrote  : {P['residuals_int']}  (rank-INT per feature; use it in stage 4 via "
              "FILTER_IMPUTE.use_int_residuals: true)")


if __name__ == "__main__":
    main()
