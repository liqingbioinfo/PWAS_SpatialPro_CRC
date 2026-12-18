#!/usr/bin/env python3
"""
2_hidden_factors.py -- stage 2: hidden factors (PEER or PCA) on the complete-case phenotype matrix.

Hidden factors capture unmeasured technical and biological variation (batch, cell composition,
sample quality). Removing them increases cis-QTL discovery; they are estimated on the complete-case
matrix because neither PEER nor PCA accepts missing values.

  method: peer  PEER (Stegle et al. 2012) through peertool; known covariates are passed in and the
                hidden factors are learned on top of them (see peer_func.py).
  method: pca   principal components of the feature-standardized matrix. As effective as PEER for
                QTL discovery and much faster and easier to install (Zhou et al., Genome Biology 2022).
  n_factors     an integer, or empty for the default: the sample-size rule (15 / 30 / 45 / 60 for
                < 150 / < 250 / < 350 / >= 350 samples) for PEER; the Buja-Eyuboglu permutation rule
                for PCA (keep PCs explaining more variance than the 95th percentile under permutation).

Output (OUTPUT.dir/2_hidden_factors/): <COHORT>.covariates_and_factors.txt -- terms x samples,
tab-separated: the known covariates followed by the hidden factors. It is the design for stage 3 and,
for a non-residual phenotype, the covariates file for tensorQTL.
Usage:  python 2_hidden_factors.py --config config/my_qtl.yaml [--method pca] [--factors 15] [--dry-run]

Provenance: generalized in 2026-12 by Qing (Leah) Li from 2_peer_factors.py (colon protein pipeline);
PCA option added.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qtl_common import banner, die, ensure_dir, get, load_config, n_hidden_factors, paths, require_fresh


def standardize_rows(x):
    mu = x.mean(axis=1, keepdims=True)
    sd = x.std(axis=1, ddof=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (x - mu) / sd


def buja_eyuboglu(z, n_perm=20, alpha=0.05, seed=1):
    """Number of PCs whose variance proportion exceeds the (1 - alpha) quantile under permutation.
    z: features x samples, row-standardized."""
    rng = np.random.default_rng(seed)
    s = np.linalg.svd(z, compute_uv=False)
    obs = s ** 2 / np.sum(s ** 2)
    kmax = min(len(obs), 50)
    null = np.empty((n_perm, kmax))
    for b in range(n_perm):
        zp = np.array([rng.permutation(r) for r in z])
        sp = np.linalg.svd(zp, compute_uv=False)
        null[b] = (sp ** 2 / np.sum(sp ** 2))[:kmax]
    thr = np.quantile(null, 1 - alpha, axis=0)
    k = 0
    while k < kmax and obs[k] > thr[k]:
        k += 1
    return max(k, 1)


def run_pca(expr_fs, n_factors):
    """expr_fs: features x samples (complete). Returns samples x K data frame of PCs."""
    z = standardize_rows(expr_fs.to_numpy(float))
    if n_factors is None:
        n_factors = buja_eyuboglu(z)
        print(f"  Buja-Eyuboglu rule: {n_factors} PC(s)")
    u, s, vt = np.linalg.svd(z, full_matrices=False)
    k = min(n_factors, len(s))
    var = s ** 2 / np.sum(s ** 2)
    print(f"  variance explained by PC1..PC{k}: {100 * var[:k].sum():.1f}% "
          f"(PC1 {100 * var[0]:.1f}%)")
    return pd.DataFrame(vt[:k].T, index=expr_fs.columns, columns=[f"PC_pheno{i + 1}" for i in range(k)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--section", choices=("PQTL", "PWAS_PREP"), default="PQTL")
    ap.add_argument("--method", choices=("peer", "pca"), default=None)
    ap.add_argument("--factors", type=int, default=None)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    cfg = load_config(a.config, a.section)
    P = paths(cfg)
    banner("stage 2 · hidden factors", a.config, cfg)

    method = a.method or get(cfg, "HIDDEN_FACTORS.method", "pca")
    n_factors = a.factors if a.factors is not None else get(cfg, "HIDDEN_FACTORS.n_factors")
    for f in (P["complete"], P["covariates"]):
        require_fresh(f, [], "1_prepare_phenotype.py")
    expr = pd.read_csv(P["complete"], index_col=0)                # features x samples
    cov = pd.read_csv(P["covariates"], index_col=0)               # samples x covariates
    cov.index = cov.index.astype(str)
    expr.columns = expr.columns.astype(str)
    if list(cov.index) != list(expr.columns):
        die("sample order differs between the phenotype and covariates written by stage 1")
    non_num = [c for c in cov.columns if not pd.api.types.is_numeric_dtype(cov[c])]
    if non_num:
        die("covariates must be numeric (one-hot encode categorical ones): " + ", ".join(non_num))
    print(f"  input  : {expr.shape[0]} complete features x {expr.shape[1]} samples; "
          f"{cov.shape[1]} known covariates; method {method}")
    if a.dry_run:
        print("dry run: stopping.")
        return

    if method == "pca":
        factors = run_pca(expr, n_factors)
    else:
        import peer_func
        written = peer_func.peer(
            phenotype_df=expr.T, covariate_df=cov, output_dir=P["factor_dir"],
            n_iterations=int(get(cfg, "HIDDEN_FACTORS.iterations", 1000)),
            prefix=str(cfg["COHORT"]), n_peer_factors=n_factors,
            peertool=get(cfg, "HIDDEN_FACTORS.peertool", "peertool"))
        if "X.csv" not in written:
            die("peertool produced no labelled X matrix; see the messages above")
        X = pd.read_csv(written["X.csv"], index_col=0)
        if X.shape[0] != expr.shape[1]:
            X = X.T                                               # -> samples x terms
        X.index = X.index.astype(str)
        factors = X[[c for c in X.columns if str(c).startswith("PEER")]]
        print(f"  PEER   : {factors.shape[1]} factors")

    design = pd.concat([cov, factors.loc[cov.index]], axis=1)
    rank = np.linalg.matrix_rank(np.column_stack([np.ones(len(design)), design.to_numpy(float)]))
    if rank < design.shape[1] + 1:
        print(f"  WARNING: covariates + factors + intercept are rank deficient ({rank} < {design.shape[1] + 1})")
    if design.shape[1] >= expr.shape[1] - 10:
        print(f"  WARNING: {design.shape[1]} terms for {expr.shape[1]} samples leaves few residual df")
    ensure_dir(P["design"])
    design.T.to_csv(P["design"], sep="\t", index_label="id")
    print(f"  wrote  : {P['design']}  ({design.shape[1]} terms x {design.shape[0]} samples)")


if __name__ == "__main__":
    main()
