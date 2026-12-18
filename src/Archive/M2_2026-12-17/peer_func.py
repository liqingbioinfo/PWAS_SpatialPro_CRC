#!/usr/bin/env python3
"""
peer_func.py -- PEER (peertool) wrapper used by 2_hidden_factors.py.

Renamed from 2a_peer_func.py in 2026-12 so it can be imported normally (a module name may not start
with a digit). Started as a copy of process_peer_func.py from Qing Li's shared QTL framework;
corrections made relative to that copy:

  1. The shared `peer()` references an undefined `phenotype_NxG` in four
     places while its parameter is `phenotype_df`, so it raises NameError on
     the first write and cannot run at all. Renamed throughout.
  2. `prefix = "PEER",` has a trailing comma, making prefix the tuple
     ("PEER",) and output names like "('PEER',).PEER_residuals.csv".
     Promoted to a real parameter.
  3. The shared version writes `covariate_df` with index=False, header=False
     while its docstring asks for an 'ID' column, so peertool would read
     sample-ID strings as the first covariate. This version requires
     covariates to be numeric and raises if they are not.
  4. peertool rejects missing values (Stegle et al. 2012: missing data are
     not supported and must be dropped or imputed). Both inputs are checked.
  5. Output labelling is driven by the shape peertool actually produced
     rather than assumed. The shared file's docstring and code disagree on
     the orientation of residuals.csv and W.csv -- the table says
     residuals is N x G while the code labels it G x N -- so guessing is
     unsafe; anything that matches neither expectation is left unlabelled
     with a warning instead of being silently mislabelled.
  6. Alpha.csv is documented but never read there; it is labelled here.

peertool output contract (written headerless):
  X.csv          per-sample covariate + factor values  -> tensorQTL covariates
  W.csv          per-feature loadings                  -> diagnostics
  residuals.csv  phenotype after removing covariates + factors
  Alpha.csv      ARD precision per factor              -> diagnostics
"""

import os
import subprocess

import numpy as np
import pandas as pd


def default_n_factors(n_samples):
    """Default number of hidden factors by sample size (15 / 30 / 45 / 60)."""
    if n_samples < 150:
        return 15
    if n_samples < 250:
        return 30
    if n_samples < 350:
        return 45
    return 60


def peer(phenotype_df, covariate_df, output_dir, n_iterations=1000,
         prefix="PEER", n_peer_factors=None, peertool="peertool",
         dry_run=False):
    """Run peertool and return a dict of the labelled output paths.

    Parameters
    ----------
    phenotype_df : pd.DataFrame
        Samples x Features (N x G). Index = sample IDs, columns = feature IDs.
        Must be complete -- no NaN.
    covariate_df : pd.DataFrame
        Samples x Covariates (N x C), numeric only, no ID column, indexed by
        sample ID in the SAME ORDER as phenotype_df.
    output_dir : str
    n_iterations : int
    prefix : str
        Basename prefix for the labelled outputs.
    n_peer_factors : int, optional
        Overrides the sample-size rule.
    dry_run : bool
        Write peertool's input files and print the command, but do not run it.
    """
    os.makedirs(output_dir, exist_ok=True)

    # ---- validate ----------------------------------------------------------
    if list(phenotype_df.index) != list(covariate_df.index):
        raise ValueError(
            "phenotype_df and covariate_df must share the same sample index in "
            "the same order; reindex the covariates onto phenotype_df.index first"
        )
    n_na = int(phenotype_df.isna().sum().sum())
    if n_na:
        raise ValueError(
            f"phenotype_df holds {n_na} missing values; PEER does not accept them. "
            "Use the complete-case matrix written by 1_prepare_phenotype.py."
        )
    if covariate_df.isna().any().any():
        raise ValueError("covariate_df holds missing values; PEER does not accept them")
    non_numeric = [c for c in covariate_df.columns
                   if not pd.api.types.is_numeric_dtype(covariate_df[c])]
    if non_numeric:
        raise ValueError(
            "covariate_df must be numeric only -- drop the sample-ID column. "
            "Non-numeric: " + ", ".join(map(str, non_numeric))
        )

    n_samples, n_features = phenotype_df.shape
    if n_peer_factors is None:
        n_peer_factors = default_n_factors(n_samples)
        print(f"Sample size: {n_samples}. Sample-size rule: {n_peer_factors} PEER factors.")
    else:
        print(f"Sample size: {n_samples}. Using {n_peer_factors} PEER factors (override).")

    # Rank check: full one-hot families plus an intercept are easy to
    # over-specify. ARD tolerates it, but the factor solution gets harder to read.
    rank = np.linalg.matrix_rank(
        np.column_stack([np.ones(n_samples), covariate_df.to_numpy(float)])
    )
    if rank < covariate_df.shape[1] + 1:
        print(f"WARNING: covariates + intercept are rank deficient "
              f"({rank} < {covariate_df.shape[1] + 1}); check the one-hot groups "
              "for a redundant level")

    # ---- peertool inputs: headerless, no row names -------------------------
    phenotype_file = os.path.join(output_dir, f"{prefix}.peertool.input.profile.csv")
    covariate_file = os.path.join(output_dir, f"{prefix}.peertool.covariates.csv")
    phenotype_df.to_csv(phenotype_file, index=False, header=False)
    covariate_df.to_csv(covariate_file, index=False, header=False)
    print(f"Wrote peertool inputs:\n  {phenotype_file}  ({n_samples} x {n_features})\n"
          f"  {covariate_file}  ({n_samples} x {covariate_df.shape[1]})")

    peer_output = os.path.join(output_dir, "PEER_outputs")
    cmd = [peertool,
           "-f", phenotype_file,
           "-c", covariate_file,
           "-n", str(n_peer_factors),
           "-i", str(n_iterations),
           "-o", peer_output]
    print("Running:\n" + " ".join(cmd))
    if dry_run:
        print("dry run - peertool not executed.")
        return {}
    subprocess.run(cmd, check=True)

    # ---- label the headerless output ---------------------------------------
    features = phenotype_df.columns.tolist()
    samples = phenotype_df.index.tolist()
    covariates = covariate_df.columns.tolist()
    factors = [f"PEER{i + 1}" for i in range(n_peer_factors)]
    rows = covariates + factors          # peertool stacks covariates first

    # Accepted labellings per file, tried in order against the actual shape.
    expected = {
        "X.csv":         [(samples, rows, "SampleID"), (rows, samples, "COV_factor")],
        "W.csv":         [(features, rows, "Feature"), (rows, features, "COV_factor")],
        "residuals.csv": [(samples, features, "SampleID"), (features, samples, "Feature")],
        "Alpha.csv":     [(factors, ["ARD_precision"], "factor"),
                          (["ARD_precision"], factors, "stat")],
    }

    written = {}
    for name, options in expected.items():
        src = os.path.join(peer_output, name)
        if not os.path.exists(src):
            print(f"  WARNING: {name} not produced by peertool - skipped")
            continue
        df = pd.read_csv(src, header=None)
        match = next((o for o in options if df.shape == (len(o[0]), len(o[1]))), None)
        if match is None:
            print(f"  WARNING: {name} is {df.shape}, which matches none of the "
                  f"expected shapes {[(len(a), len(b)) for a, b, _ in options]} "
                  "- left unlabelled")
            continue
        index, columns, index_name = match
        df.index, df.columns = index, columns
        df.index.name = index_name
        dst = os.path.join(output_dir, f"{prefix}.{name.replace('.csv', '')}.csv")
        df.to_csv(dst)
        written[name] = dst
        print(f"  wrote {dst}  ({df.shape[0]} x {df.shape[1]})")

    print("PEER finished.")
    return written
