#!/usr/bin/env python3
"""
2_peer_factors.py -- prepare inputs and run PEER for the VUMC colon protein cohort.

Thin driver: all PEER mechanics live in 2a_peer_func.peer(), a corrected local
copy of QTLS/process_peer_func.py (see 2a_peer_func.py for the list of fixes).
This file only resolves paths from the YAML config and builds the two frames.

Input is the COMPLETE-CASE matrix from stage 1
(PREPROCESS$peer_input_file). PEER cannot accept missing values -- Stegle et
al. 2012 state that missing data are not supported and must be dropped or
imputed -- and the full matrix still carries NAs, so it must not be used here.
No inverse normal transform is applied anywhere in this pipeline, in either
cohort: the matrix handed to peertool is on the scale stage 1 produced
(median-normalised log2 for VUMC, the eGTEx-normalised values for GTEx).

Deliberately does NOT call phenotype.inverse_normal_transform(): no INT is
wanted, and that function is not NaN-safe anyway (scipy rankdata propagates NaN
across the whole row on current scipy, and ranked NaN last on older versions).

Usage
  python 2_peer_factors.py --config ../01_VUMC_N300/config/config_crc_protein_vumc.yaml
                          [--iterations 1000] [--factors N] [--dry-run]
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import yaml

# 2a_peer_func.py cannot be reached with a plain `import`: a Python module
# name may not begin with a digit. Load it by path instead.
import importlib.util

_here = os.path.dirname(os.path.abspath(__file__))
_child = os.path.join(_here, "2a_peer_func.py")
_spec = importlib.util.spec_from_file_location("peer_func", _child)
if _spec is None or _spec.loader is None:
    sys.exit("ERROR: cannot load " + _child)
peer_func = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(peer_func)


def resolve_path(path, remap):
    """Rewrite a config path through PATH_REMAP, longest matching prefix first.

    A rule fires only if its replacement exists on this machine, so one config
    serves both the cluster and a local checkout. Mirrors 1_preprocess_protein.R.
    """
    if path is None or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--iterations", type=int, default=1000)
    ap.add_argument("--factors", type=int, default=None,
                    help="override the GTEx sample-size rule")
    ap.add_argument("--peertool", default="peertool")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        sys.exit("ERROR: invalid YAML: expected a top-level mapping in " + args.config)
    remap = cfg.get("PATH_REMAP") or {}
    pp = cfg.get("PREPROCESS") or {}
    peer_cfg = cfg.get("PEER") or {}

    # peer_input_file is the cohort-neutral key: the complete-case matrix on
    # whatever scale the cohort uses. output_complete_int_file is kept as a
    # fallback for configs written when the pipeline still applied an INT.
    expr_file = resolve_path(pp.get("peer_input_file")
                             or pp.get("output_complete_int_file"), remap)
    if expr_file is None:
        # Config/script drift is the usual cause, so name the file that was read
        # and the keys it did contain.
        keys = ", ".join(sorted(pp)) if pp else "(block absent)"
        sys.exit("ERROR: config has no PREPROCESS$peer_input_file.\n"
                 f"       config read : {os.path.abspath(args.config)}\n"
                 f"       PREPROCESS keys found: {keys}\n"
                 "       Set PREPROCESS$complete_strategy and run stage 1 first;\n"
                 "       the full matrix still contains missing values and PEER rejects them.")
    cov_file = resolve_path(peer_cfg.get("covariates_file")
                            or pp.get("covariates_file") or cfg.get("COVARIATES"), remap)
    out_dir = resolve_path(peer_cfg.get("output_dir"), remap)
    if cov_file is None:
        sys.exit("ERROR: config has no covariates file")
    if out_dir is None:
        sys.exit("ERROR: config has no PEER$output_dir")
    for f in (expr_file, cov_file):
        if not os.path.exists(f):
            sys.exit("ERROR: missing input: " + f)

    print("config        : " + args.config)
    print("cohort        : " + str(cfg.get("COHORT")))
    print("expression    : " + expr_file)
    print("covariates    : " + cov_file)
    print("output_dir    : " + out_dir)

    # Expression -> samples x features, the orientation peertool wants.
    # Detected from sample-ID overlap with the covariates rather than declared:
    # stage 1 writes the complete matrix features-as-rows, while some earlier
    # outputs were samples-as-rows, and a wrong guess here would silently treat
    # samples as features.
    expr = pd.read_csv(expr_file, index_col=0)
    _cov_ids = set(pd.read_csv(cov_file, nrows=None,
                               usecols=[peer_cfg.get("covariate_id_column", "ProteinSampleIDs")]
                               ).iloc[:, 0].astype(str))
    _idx, _col = len(set(map(str, expr.index)) & _cov_ids), len(set(map(str, expr.columns)) & _cov_ids)
    if _col > _idx:
        expr = expr.T
    print(f"orientation   : {max(_idx, _col)} sample IDs matched "
          f"({'features as rows, transposed' if _col > _idx else 'samples already as rows'})")
    if max(_idx, _col) == 0:
        sys.exit("ERROR: no sample ID in " + os.path.basename(expr_file) +
                 " matches the covariates file in either orientation")
    print(f"expression    : {expr.shape[0]} samples x {expr.shape[1]} proteins")

    # Covariates -> numeric only, reindexed onto the expression sample order.
    cov_all = pd.read_csv(cov_file)
    id_col = peer_cfg.get("covariate_id_column", "ProteinSampleIDs")
    if id_col not in cov_all.columns:
        sys.exit(f"ERROR: covariates file has no '{id_col}' column")
    cov_all = cov_all.set_index(id_col)

    absent = [s for s in expr.index if s not in cov_all.index]
    if absent:
        sys.exit(f"ERROR: {len(absent)} expression samples have no covariates, e.g. "
                 + ", ".join(map(str, absent[:3])))
    cov = cov_all.loc[expr.index]
    wanted = peer_cfg.get("covariate_columns")
    cov = cov[wanted] if wanted else cov.select_dtypes(include=[np.number])
    unused = [c for c in cov_all.columns if c not in cov.columns]
    if unused:
        print("  covariate columns not used: " + ", ".join(map(str, unused)))
    const = [c for c in cov.columns if cov[c].nunique() == 1]
    if const:
        print("  WARNING: constant covariate column(s): " + ", ".join(const))
    print(f"covariates    : {cov.shape[0]} samples x {cov.shape[1]} columns "
          f"({', '.join(map(str, cov.columns))})")

    written = peer_func.peer(
        phenotype_df=expr,
        covariate_df=cov,
        output_dir=out_dir,
        n_iterations=args.iterations,
        prefix=peer_cfg.get("prefix", "PEER"),
        n_peer_factors=args.factors,
        peertool=args.peertool,
        dry_run=args.dry_run,
    )

    # tensorQTL wants (covariates + factors) x samples, tab separated.
    tq = resolve_path(peer_cfg.get("tensorqtl_covariates_file")
                      or (cfg.get("QTL") or {}).get("tensorqtl_covariates_file"), remap)
    if tq and "X.csv" in written:
        X = pd.read_csv(written["X.csv"], index_col=0)
        if X.shape[0] == expr.shape[0]:
            X = X.T          # stored samples x factors; tensorQTL wants the transpose
        os.makedirs(os.path.dirname(tq), exist_ok=True)
        X.to_csv(tq, sep="\t")
        print("  wrote tensorQTL covariates: " + tq + f"  ({X.shape[0]} x {X.shape[1]})")

    print("done.")


if __name__ == "__main__":
    main()
