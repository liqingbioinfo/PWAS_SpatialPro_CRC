#!/usr/bin/env python3
"""
8a_impute_residuals_for_bed.py -- recover proteins that stage 8 drops for missing values.

Stage 8 (8b_qtl_phenotype_bed.py) writes the tensorQTL phenotype BED and its
na_policy is drop_features: one NA anywhere in a protein's row and the whole
protein is discarded, because tensorQTL needs a rectangular matrix. For VUMC
that removes 3,788 of 9,123 proteins, 1,083 of them for five or fewer missing
donors out of 323.

This script sits BETWEEN stage 3 and stage 8 and changes nothing in either:
it reads the stage-3 residual matrix, keeps every protein observed in at least
(1 - max_missing) of donors, fills that protein's remaining gaps, and writes a
new matrix. Point QTL$tensorqtl_input_file at the output and run stage 8
normally.

    3_residualize_protein.py  ->  THIS  ->  8b_qtl_phenotype_bed.py  ->  9_qtl_map.py

What imputation does to the statistics
--------------------------------------
The input is already a residual, so a protein's median is close to zero and
median imputation writes "this donor deviates from the covariate-adjusted mean
by the typical amount". That is conservative for effect size -- it pulls the
imputed donors toward the centre and ATTENUATES any true QTL -- but it is not
conservative for the p-value: tensorQTL counts every imputed donor as a real
observation, so the residual degrees of freedom are overstated by the number
of imputed cells. Keep max_missing small (0.05-0.10) so that inflation stays
negligible, and report the threshold and the method in the Methods.

If a large fraction of a cohort is missing, imputing at the ABUNDANCE level
before PEER and residualisation (stage 2/3) is the better design, because the
factor model then sees complete data; mass-spectrometry missingness is largely
left-censored, which a median fill does not represent. This script is the
cheap, reversible option, not the statistically ideal one.

Usage
    python 8a_impute_residuals_for_bed.py --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc2.yaml --report-only
    python 8a_impute_residuals_for_bed.py --config <cfg> --max-missing 0.10
    python 8a_impute_residuals_for_bed.py --config <cfg> --max-missing 0.10 --method knn
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import yaml


def die(msg):
    sys.exit("ERROR: " + msg)


def resolve_path(path, remap):
    if not path or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def retention_table(n_missing, n_donors):
    rows = []
    complete = int((n_missing == 0).sum())
    for thr in (0.0, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50):
        kept = int((n_missing <= thr * n_donors).sum())
        rows.append({"max_missing": f"{thr:.0%}",
                     "max_missing_donors": int(np.floor(thr * n_donors)),
                     "proteins_kept": kept,
                     "gain_vs_complete_case": kept - complete})
    return pd.DataFrame(rows)


def impute(values, method, n_neighbors):
    """values: proteins x donors float array with NaN. Returns a filled copy."""
    if method in ("median", "mean"):
        centre = (np.nanmedian(values, axis=1) if method == "median"
                  else np.nanmean(values, axis=1))
        filled = values.copy()
        idx = np.where(np.isnan(filled))
        filled[idx] = np.take(centre, idx[0])
        return filled

    if method == "knn":
        try:
            from sklearn.impute import KNNImputer
        except ImportError:
            die("--method knn needs scikit-learn in this interpreter; "
                "use --method median or install scikit-learn")
        # KNNImputer works over rows = samples, so donors must be the rows.
        return KNNImputer(n_neighbors=n_neighbors).fit_transform(values.T).T

    die("unknown --method: " + method)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--max-missing", type=float, default=0.10,
                    help="keep a protein if its missing fraction is <= this (default 0.10)")
    ap.add_argument("--min-observed", type=int, default=100,
                    help="and if at least this many donors are observed (default 100)")
    ap.add_argument("--method", default="median", choices=("median", "mean", "knn"))
    ap.add_argument("--n-neighbors", type=int, default=10, help="--method knn only")
    ap.add_argument("--out", default=None, help="output matrix (default: derived from the input)")
    ap.add_argument("--report-only", action="store_true",
                    help="print the retention table and stop; write nothing")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        die("invalid YAML: expected a top-level mapping in " + args.config)

    remap = cfg.get("PATH_REMAP") or {}
    qtl = cfg.get("QTL") or {}
    src = resolve_path(qtl.get("tensorqtl_input_file")
                       or (cfg.get("PEER") or {}).get("residuals_file"), remap)
    if not src:
        die("set QTL$tensorqtl_input_file (or PEER$residuals_file) in " + args.config)
    if not os.path.exists(src):
        die("residual matrix not found: " + src)

    df = pd.read_csv(src)
    id_col = df.columns[0]
    values = df.drop(columns=[id_col]).apply(pd.to_numeric, errors="coerce")
    n_donors = values.shape[1]
    n_missing = values.isna().sum(axis=1).values

    print("config        : " + os.path.abspath(args.config))
    print("input matrix  : " + src)
    print(f"proteins      : {len(df)}")
    print(f"donors        : {n_donors}")
    print(f"complete case : {int((n_missing == 0).sum())}   <- what stage 8 keeps today")
    print("\nretention by threshold")
    print(retention_table(n_missing, n_donors).to_string(index=False))

    if args.report_only:
        print("\n--report-only: nothing written.")
        return

    keep = (n_missing <= args.max_missing * n_donors) & \
           ((n_donors - n_missing) >= args.min_observed)
    n_keep = int(keep.sum())
    if n_keep == 0:
        die("no protein satisfies the thresholds")

    kept_vals = values.values[keep].astype(float)
    n_cells = kept_vals.size
    n_imputed = int(np.isnan(kept_vals).sum())
    filled = impute(kept_vals, args.method, args.n_neighbors)
    if np.isnan(filled).any():
        die("imputation left NaNs; a protein may be missing in every donor")

    out = args.out
    if out is None:
        stem = src[:-4] if src.endswith(".csv") else src
        out = f"{stem}.maxmiss{int(round(args.max_missing * 100)):02d}.{args.method}.csv"

    res = pd.DataFrame(filled, columns=values.columns)
    res.insert(0, id_col, df.loc[keep, id_col].values)
    res.to_csv(out, index=False)

    report = pd.DataFrame({
        id_col: df[id_col].values,
        "n_missing": n_missing,
        "missing_fraction": np.round(n_missing / n_donors, 4),
        "kept": keep,
    })
    report_path = out[:-4] + ".missingness_report.tsv"
    report.to_csv(report_path, sep="\t", index=False)

    print(f"\nmax_missing   : {args.max_missing:.0%} "
          f"({int(np.floor(args.max_missing * n_donors))} donors)")
    print(f"min_observed  : {args.min_observed}")
    print(f"method        : {args.method}"
          + (f" (k={args.n_neighbors})" if args.method == "knn" else ""))
    print(f"proteins kept : {n_keep}  (+{n_keep - int((n_missing == 0).sum())} "
          "versus complete case)")
    print(f"cells imputed : {n_imputed} of {n_cells} "
          f"({100.0 * n_imputed / n_cells:.2f}%)")
    print("matrix        : " + out)
    print("report        : " + report_path)
    print("\nNext: in the cohort YAML set")
    print("    QTL:")
    print("        tensorqtl_input_file: " + out)
    print("        bed_file: <a NEW .bed.gz name, so the complete-case BED is kept>")
    print("then rebuild the BED:")
    print("    python 8b_qtl_phenotype_bed.py --config " + os.path.abspath(args.config))


if __name__ == "__main__":
    main()
