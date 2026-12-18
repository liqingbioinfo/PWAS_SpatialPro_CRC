#!/usr/bin/env python3
"""
3_residualize_protein.py -- per-protein OLS residuals on covariates + PEER factors.

Stage 3 of the N323 protein pipeline:

  1. 1_preprocess_protein.R median-norm -> log2, plus a complete-case copy
                            (complete_strategy: complete_proteins)
     1b_prepare_gtex.py     GTEx variant: reshape/subset an already-normalised
                            matrix, same two outputs
  2. 2_peer_factors.py      PEER factors estimated on the COMPLETE subset
                            (5,335 proteins), because peertool cannot accept NA
  3. this script            residuals for the complete-case matrix - the same
                            file PEER was fitted on, so no gaps and no skipping.
                            Point residualize_input_file at a gapped matrix
                            instead and each feature is fitted on its own
                            observed samples, NA where the input was NA.

Nothing is imputed. A protein's residual is NA exactly where its input was NA,
so the gaps stay visible to everything downstream instead of becoming zeros.

Why not take peertool's residuals.csv? Because that matrix only covers the
complete subset the factors were fitted on, and in the 2025 run the gaps came
back as structural zeros that read as real median-valued observations.

Design matrix per protein: intercept + known covariates + PEER factors.
PEER factors are taken from the PEER X matrix; the covariate block that
peertool stacks on top of the factors is dropped from X and re-read from the
covariates file, so covariates are never entered twice.

Usage
  python 3_residualize_protein.py --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml
                                [--min-residual-df 30] [--no-int]
"""

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import yaml


def int_rows_nan_safe(df):
    """Rank-based INT per row, across observed samples only; NA stays NA.

    Deliberately not scipy.stats.rankdata: that has no NaN handling here --
    current scipy propagates NaN across the whole row, older scipy ranked NaN
    last and turned missing cells into extreme values.
    """
    from scipy.stats import norm
    # to_numpy() may hand back a READ-ONLY view under pandas copy-on-write
    # (fine on some versions, "ValueError: assignment destination is read-only"
    # on others), so take an explicit writable copy and rebuild the frame.
    vals = df.to_numpy(dtype=float, copy=True)
    for i in range(vals.shape[0]):
        row = vals[i]
        ok = ~np.isnan(row)
        n = int(ok.sum())
        if n == 0:
            continue
        ranks = pd.Series(row[ok]).rank(method="average").to_numpy()
        row[ok] = norm.ppf(ranks / (n + 1))
    return pd.DataFrame(vals, index=df.index, columns=df.columns)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--min-residual-df", type=int, default=30,
                    help="skip a protein unless n_observed - n_parameters exceeds this")
    ap.add_argument("--no-int", action="store_true",
                    help="skip the inverse-normal transform of the residuals")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        sys.exit("ERROR: invalid YAML: expected a top-level mapping in " + args.config)
    pp = cfg.get("PREPROCESS") or {}
    peer_cfg = cfg.get("PEER") or {}

    # residualize_input_file lets a cohort whose stage-1 output is not a log2
    # matrix (GTEx is already inverse-normal) name its own input.
    expr_file = peer_cfg.get("residualize_input_file")
    # stage 2 writes this file; the key may sit under PEER or under QTL.
    qtl_cfg = cfg.get("QTL") or {}
    tq_cov = (peer_cfg.get("tensorqtl_covariates_file")
              or qtl_cfg.get("tensorqtl_covariates_file"))
    cov_file = tq_cov
    out_file = peer_cfg.get("residuals_file")
    out_int = peer_cfg.get("residuals_int_file")

    # Preferred design source: the ready-made covariates + PEER factors matrix
    # that stage 2 writes for tensorQTL. It already stacks the known covariates
    # on top of the factors, so the covariates file is not read again -- doing
    # so would enter them twice and make the design rank deficient.
    design_file = peer_cfg.get("design_file") or tq_cov
    use_design = design_file is not None and os.path.exists(design_file)

    factors_file = peer_cfg.get("factors_file")
    if factors_file is None:
        out_dir = peer_cfg.get("output_dir")
        prefix = peer_cfg.get("prefix", "PEER")
        if out_dir is not None:
            factors_file = os.path.join(out_dir, f"{prefix}.X.csv")

    def missing_key(label, block_name, block):
        """Config drift is the most common failure here, so say exactly which
        file was read and what it did contain."""
        keys = ", ".join(sorted(block)) if block else "(block absent)"
        sys.exit(f"ERROR: config has no {label}\n"
                 f"       config read : {os.path.abspath(args.config)}\n"
                 f"       {block_name} keys found: {keys}\n"
                 f"       If this is not the config you expected, check $CFG - a stale\n"
                 f"       copy on the cluster is the usual cause.")

    print("config        : " + os.path.abspath(args.config))
    print("expression    : " + expr_file)

    def read_table(path):
        sep = "\t" if path.endswith((".txt", ".tsv")) else ","
        return pd.read_csv(path, sep=sep, index_col=0)

    # ---- load both, then settle orientation by sample-ID overlap -----------
    # The INT matrix is written transposed (samples as rows) while the log2
    # matrix is proteins as rows, and stage 2 writes the design as terms x
    # samples. Rather than assume, pick whichever pairing actually matches.
    expr_raw = read_table(expr_file)
    if use_design:
        print("design        : " + design_file + "  (covariates + PEER factors, as written for tensorQTL)")
        d_raw = read_table(design_file)
    else:
        if cov_file is None:
            missing_key("PEER$tensorqtl_covariates_file (or QTL$tensorqtl_covariates_file)",
                        "PEER", peer_cfg)
        print("covariates    : " + cov_file)
        print("PEER factors  : " + factors_file)
        Xr = read_table(factors_file)
        fcols = [c for c in Xr.columns if str(c).upper().startswith("PEER")]
        if not fcols:
            Xr = Xr.T
            fcols = [c for c in Xr.columns if str(c).upper().startswith("PEER")]
        if not fcols:
            sys.exit("ERROR: no PEER* rows/columns in " + factors_file)
        cov = pd.read_csv(cov_file)
        id_col = peer_cfg.get("covariate_id_column", "ProteinSampleIDs")
        if id_col not in cov.columns:
            sys.exit(f"ERROR: covariates file has no '{id_col}' column")
        cov = cov.set_index(id_col)
        wanted = peer_cfg.get("covariate_columns")
        cov = cov[wanted] if wanted else cov.select_dtypes(include=[np.number])
        d_raw = pd.concat([cov, Xr[fcols]], axis=1, join="inner").T

    best, pick = -1, None
    for dn, ds in (("index", set(map(str, d_raw.index))),
                   ("columns", set(map(str, d_raw.columns)))):
        for en, es in (("index", set(map(str, expr_raw.index))),
                       ("columns", set(map(str, expr_raw.columns)))):
            if len(ds & es) > best:
                best, pick = len(ds & es), (dn, en)
    if best == 0:
        sys.exit("ERROR: no sample ID is shared between the expression matrix and the "
                 "design matrix in any orientation.\n"
                 f"       expression index e.g. {list(expr_raw.index[:2])}\n"
                 f"       expression columns e.g. {list(expr_raw.columns[:2])}\n"
                 f"       design index e.g. {list(d_raw.index[:2])}")
    d_side, e_side = pick
    design = d_raw if d_side == "index" else d_raw.T          # -> samples x terms
    expr = expr_raw.T if e_side == "index" else expr_raw      # -> features x samples
    print(f"orientation   : {best} shared sample IDs "
          f"(design {d_side} / expression {e_side}"
          + (", expression transposed" if e_side == "index" else "") + ")")

    if expr.index.duplicated().any():
        sys.exit("ERROR: duplicated feature IDs in the expression matrix")
    n_na_in = int(expr.isna().sum().sum())
    print(f"expression    : {expr.shape[0]} features x {expr.shape[1]} samples, "
          f"{n_na_in} missing ({100 * n_na_in / expr.size:.2f}%)")

    # ---- common samples, one fixed order ----------------------------------
    samples = [s for s in expr.columns if s in set(design.index)]
    if not samples:
        sys.exit("ERROR: no samples shared by expression and design")
    print(f"samples       : {len(samples)} shared "
          f"(expression {expr.shape[1]}, design {design.shape[0]})")
    expr = expr[samples]
    design = design.loc[samples]
    design = design.apply(pd.to_numeric, errors="coerce")
    if design.isna().any().any():
        bad = design.columns[design.isna().any()].tolist()
        sys.exit("ERROR: design has missing or non-numeric values in: "
                 + ", ".join(map(str, bad[:6])))
    X_full = sm.add_constant(design, has_constant="add")

    n_par = X_full.shape[1]
    rank = np.linalg.matrix_rank(X_full.to_numpy(float))
    n_peer = sum(1 for c in design.columns if str(c).upper().startswith("PEER"))
    print(f"design        : {n_par} parameters (intercept + {design.shape[1]} terms, "
          f"of which {n_peer} PEER factors), rank {rank}")
    if rank < n_par:
        print(f"  WARNING: design is rank deficient ({rank} < {n_par}); residuals are still "
              "well defined (the fitted subspace is unique) but coefficients are not "
              "identifiable.")
        # Name the offenders: columns that add nothing given those before them.
        A = X_full.to_numpy(float)
        keep, redundant, cur = [], [], 0
        for j, c in enumerate(X_full.columns):
            r2 = np.linalg.matrix_rank(A[:, keep + [j]])
            if r2 > cur:
                keep.append(j)
                cur = r2
            else:
                redundant.append(str(c))
        print(f"  {len(redundant)} redundant given the preceding columns: "
              + ", ".join(redundant))
        print("  Drop one level from each one-hot family via PEER$covariate_columns, "
              "or leave as is - the residuals do not change.")

    # ---- per-protein OLS on observed samples only --------------------------
    # A rank-deficient design is reported once above; statsmodels would
    # otherwise repeat SingularMatrixWarning for every one of the thousands of
    # fits. Residuals are unaffected, so silence the repeat.
    if rank < n_par:
        warnings.filterwarnings("ignore", message=".*rank-deficient.*")
        try:
            from statsmodels.tools.sm_exceptions import SingularMatrixWarning
            warnings.simplefilter("ignore", SingularMatrixWarning)
        except ImportError:
            pass

    resid = pd.DataFrame(np.nan, index=expr.index, columns=expr.columns, dtype=float)
    n_fit = n_skip = 0
    skipped, min_df = [], None
    for protein, y in expr.iterrows():
        valid = y.dropna().index
        df_resid = len(valid) - rank
        if df_resid <= args.min_residual_df:
            n_skip += 1
            if len(skipped) < 10:
                skipped.append(f"{protein} (n={len(valid)}, df={df_resid})")
            continue
        fit = sm.OLS(y.loc[valid].astype(float), X_full.loc[valid]).fit()
        resid.loc[protein, valid] = fit.resid.to_numpy()
        n_fit += 1
        min_df = df_resid if min_df is None else min(min_df, df_resid)

    print(f"fitted        : {n_fit} proteins; skipped {n_skip} "
          f"(residual df <= {args.min_residual_df})")
    if skipped:
        print("  e.g. " + "; ".join(skipped))
    if min_df is not None:
        print(f"  smallest residual df among fitted proteins: {min_df}")

    # The NA pattern must match the input exactly for the proteins we fitted;
    # skipped proteins are entirely NA.
    n_na_out = int(resid.isna().sum().sum())
    print(f"residuals     : {resid.shape[0]} x {resid.shape[1]}, {n_na_out} missing "
          f"({100 * n_na_out / resid.size:.2f}%)")

    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    resid.to_csv(out_file)
    print("  wrote " + out_file)

    if out_int and not args.no_int:
        rint = int_rows_nan_safe(resid)
        os.makedirs(os.path.dirname(out_int), exist_ok=True)
        rint.to_csv(out_int)
        print("  wrote " + out_int)
    elif out_int is None and not args.no_int:
        print("NOTE: no PEER$residuals_int_file - INT of the residuals not written")

    print("done.")


if __name__ == "__main__":
    main()
