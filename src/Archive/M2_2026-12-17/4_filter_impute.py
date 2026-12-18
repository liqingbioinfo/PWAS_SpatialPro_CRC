#!/usr/bin/env python3
"""
4_filter_impute.py -- stage 4: decide which residualized features enter QTL mapping, and fill their gaps.

tensorQTL needs a rectangular matrix without NA. Complete-case features always pass. A feature with a
few gaps (missing fraction <= FILTER_IMPUTE.max_missing and >= min_observed samples observed) is kept
and its gaps are filled; all others are dropped. max_missing: 0 means complete-case only.

  method: median | mean | knn   (knn needs scikit-learn)

What imputation does to the statistics: the input is a residual (centred near 0), so a median fill says
"this sample deviates by the typical amount". It attenuates true effects (conservative for effect size)
but tensorQTL counts imputed samples as observed, so the residual df is overstated by the number of
imputed cells. Keep max_missing small (0.05-0.10) and report it. Where missingness is large and not
random (e.g. mass-spectrometry left-censoring), impute at the abundance level before stage 2 instead.

Outputs (OUTPUT.dir/4_filter_impute/): <COHORT>.residuals.filtered.csv and .missingness_report.tsv
Usage:  python 4_filter_impute.py --config config/my_qtl.yaml [--report-only]

Provenance: generalized in 2026-12 by Qing (Leah) Li from 8a_impute_residuals_for_bed.py.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qtl_common import banner, die, ensure_dir, get, load_config, paths, require_fresh


def impute(values, method, k):
    if method in ("median", "mean"):
        centre = np.nanmedian(values, axis=1) if method == "median" else np.nanmean(values, axis=1)
        out = values.copy()
        r, c = np.where(np.isnan(out))
        out[r, c] = centre[r]
        return out
    if method == "knn":
        try:
            from sklearn.impute import KNNImputer
        except ImportError:
            die("method knn needs scikit-learn; use median or install it")
        return KNNImputer(n_neighbors=k).fit_transform(values.T).T     # samples as rows
    die("FILTER_IMPUTE.method must be median, mean or knn")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--report-only", action="store_true", help="print the retention table, write nothing")
    a = ap.parse_args()
    cfg = load_config(a.config)
    P = paths(cfg)
    banner("stage 4 · filter and impute", a.config, cfg)

    src = P["residuals_int"] if get(cfg, "FILTER_IMPUTE.use_int_residuals", False) else P["residuals"]
    require_fresh(src, [P["design"], P["full"], P["complete"]], "3_residualize.py")
    max_missing = float(get(cfg, "FILTER_IMPUTE.max_missing", 0.10))
    min_observed = int(get(cfg, "FILTER_IMPUTE.min_observed", 0))
    method = get(cfg, "FILTER_IMPUTE.method", "median")

    df = pd.read_csv(src, index_col=0)
    n_samples = df.shape[1]
    n_missing = df.isna().sum(axis=1).to_numpy()
    fitted = n_missing < n_samples                                 # stage 3 leaves skipped features all-NA
    print(f"  input  : {src}\n  {df.shape[0]} features ({int((~fitted).sum())} not fitted in stage 3) "
          f"x {n_samples} samples; complete-case {int((n_missing == 0).sum())}")
    rows = []
    for thr in (0.0, 0.02, 0.05, 0.10, 0.20, 0.30):
        kept = int(((n_missing <= thr * n_samples) & fitted).sum())
        rows.append((f"{thr:.0%}", int(np.floor(thr * n_samples)), kept))
    print(pd.DataFrame(rows, columns=["max_missing", "max_missing_samples", "features_kept"]).to_string(index=False))
    if a.report_only:
        return

    keep = fitted & (n_missing <= max_missing * n_samples) & ((n_samples - n_missing) >= min_observed)
    if not keep.any():
        die("no feature passes the thresholds")
    vals = df.to_numpy(float)[keep]
    n_imp = int(np.isnan(vals).sum())
    filled = impute(vals, method, int(get(cfg, "FILTER_IMPUTE.n_neighbors", 10))) if n_imp else vals
    out = pd.DataFrame(filled, index=df.index[keep], columns=df.columns)
    ensure_dir(P["filtered"])
    out.to_csv(P["filtered"])
    pd.DataFrame({"feature_id": df.index, "n_missing": n_missing,
                  "missing_fraction": np.round(n_missing / n_samples, 4), "kept": keep}
                 ).to_csv(P["filter_report"], sep="\t", index=False)
    print(f"  kept   : {int(keep.sum())} features (max_missing {max_missing:.0%}, min_observed {min_observed}); "
          f"{n_imp} cells imputed ({100 * n_imp / max(vals.size, 1):.2f}%, {method})")
    print(f"  wrote  : {P['filtered']}\n           {P['filter_report']}")


if __name__ == "__main__":
    main()
