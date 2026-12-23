#!/usr/bin/env python3
"""
1_prepare_phenotype.py -- stage 1: a molecular phenotype matrix -> analysis-ready matrices.

Works for any modality whose input is a features x samples table: gene expression (TPM / normalized
counts), protein abundance, splicing ratios (PSI, LeafCutter), APA (DaPars2 PDUI), methylation (beta /
M values). Modality-specific normalization is chosen in the config, not hard-coded.

Steps
  1. read the matrix; drop annotation columns; numeric values only
  2. sample labels -> genotype IDs: keep the first N fields of the label and/or apply a mapping file
     (every later stage then speaks genotype IDs, which is what tensorQTL matches on)
  3. cohort = phenotype samples AND covariates AND (optional) subject list AND (optional) genotype .psam
  4. feature filter: observed in >= min_observed_fraction of the cohort
  5. normalization: none | log2_median | int | log2_median_int   (see README, "Normalization by modality")
  6. optional donor KNN before PEER (archive observed values separately)
  7. write full and complete matrices (identical when KNN is enabled)
            plus the cohort covariates table, in the same sample order

Outputs (OUTPUT.dir/1_phenotype/): <COHORT>.phenotype.full.csv, .phenotype.complete.csv, .covariates.csv
Usage:  python 1_prepare_phenotype.py --config config/my_qtl.yaml [--dry-run]

Provenance: generalized in 2026-12 by Qing (Leah) Li from an earlier colon-protein pipeline. Cohort-specific
steps (e.g. selecting one ancestry) belong upstream: hand stage 1 a subject list and a covariates table.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qtl_common import (banner, die, ensure_dir, get, input_path, int_rows_nan_safe, load_config, sep_for,
                        paths, resolve_path)


def trim_ids(labels, keep_fields, sep):
    if not keep_fields:
        return list(map(str, labels))
    out = [sep.join(str(x).split(sep)[: int(keep_fields)]) for x in labels]
    if len(set(out)) != len(out):
        dup = pd.Series(out)[pd.Series(out).duplicated()].unique()[:5]
        die(f"trimming sample labels to {keep_fields} field(s) creates duplicates: {', '.join(dup)}")
    return out


def genotype_samples(cfg):
    """Sample IDs in the genotype .psam of the first chromosome, if the genotype is configured."""
    tmpl = resolve_path(get(cfg, "MAPPING.genotype_perchr"), cfg)
    if not tmpl:
        return None
    chrom = (get(cfg, "CHROMS") or [1])[0]
    prefix = tmpl.replace("{chrom}", str(chrom))
    for ext in (".pvar", ".pgen", ".psam"):
        if prefix.endswith(ext):
            prefix = prefix[: -len(ext)]
    psam = prefix + ".psam"
    if not os.path.exists(psam):
        print(f"  genotype .psam not found ({psam}); genotype overlap not checked here")
        return None
    ps = pd.read_csv(psam, sep="\t", dtype=str)
    col = "IID" if "IID" in ps.columns else ("#IID" if "#IID" in ps.columns else ps.columns[0])
    return set(ps[col])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--section", choices=("PQTL", "PWAS_PREP"), default="PQTL")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    cfg = load_config(a.config, a.section)
    P = paths(cfg)
    banner("stage 1 · prepare phenotype", a.config, cfg)

    in_file = input_path(cfg, "PHENOTYPE.input_file")
    cov_file = input_path(cfg, "COVARIATES.file")
    id_col = get(cfg, "PHENOTYPE.feature_id_column", required=True)
    drop_cols = list(get(cfg, "PHENOTYPE.drop_columns", []))
    norm = get(cfg, "PHENOTYPE.normalization", "none")
    if norm not in ("none", "log2_median", "int", "log2_median_int"):
        die("PHENOTYPE.normalization must be none, log2_median, int or log2_median_int")
    print(f"  input  : {in_file}\n  normalization: {norm}")
    if a.dry_run:
        print("dry run: inputs resolve; stopping.")
        return

    # 1. read
    sep = sep_for(in_file, get(cfg, "PHENOTYPE.delimiter"))
    df = pd.read_csv(in_file, sep=sep, low_memory=False)
    if id_col not in df.columns:
        die(f"input has no '{id_col}' column (PHENOTYPE.feature_id_column); first columns: {list(df.columns[:6])}"
            + ("; one column only: set PHENOTYPE.delimiter (tab | comma)" if df.shape[1] == 1 else ""))
    sample_cols = [c for c in df.columns if c != id_col and c not in drop_cols]
    mat = df[sample_cols].apply(pd.to_numeric, errors="coerce")
    mat.index = df[id_col].astype(str)
    mat.index.name = "feature_id"
    if mat.index.duplicated().any():
        die("duplicated feature IDs: " + ", ".join(mat.index[mat.index.duplicated()][:5]))
    print(f"  read   : {mat.shape[0]} features x {mat.shape[1]} samples")

    # 2. sample labels -> genotype IDs
    mat.columns = trim_ids(mat.columns, get(cfg, "PHENOTYPE.sample_id.keep_fields"),
                           get(cfg, "PHENOTYPE.sample_id.separator", "-"))
    map_file = resolve_path(get(cfg, "PHENOTYPE.sample_id.map_file"), cfg)
    if map_file:
        m = pd.read_csv(map_file, dtype=str)
        f, t = get(cfg, "PHENOTYPE.sample_id.map_from_column", required=True), \
            get(cfg, "PHENOTYPE.sample_id.map_to_column", required=True)
        mapping = dict(zip(m[f], m[t]))
        unmapped = [c for c in mat.columns if c not in mapping]
        if unmapped:
            print(f"  {len(unmapped)} sample(s) not in the sample map, dropped (e.g. {unmapped[:3]})")
        mat = mat[[c for c in mat.columns if c in mapping]].rename(columns=mapping)
        if mat.columns.duplicated().any():
            die("the sample map sends two phenotype samples to one genotype ID")
    print(f"  sample IDs: e.g. {list(mat.columns[:3])}")

    # 3. cohort
    cov = pd.read_csv(cov_file, dtype={get(cfg, "COVARIATES.id_column", "sample_id"): str})
    cid = get(cfg, "COVARIATES.id_column", "sample_id")
    if cid not in cov.columns:
        die(f"covariates file has no '{cid}' column (COVARIATES.id_column)")
    cov = cov.set_index(cid)
    ccols = get(cfg, "COVARIATES.columns") or list(cov.select_dtypes(include=[np.number]).columns)
    miss = [c for c in ccols if c not in cov.columns]
    if miss:
        die("covariates missing: " + ", ".join(miss))
    cov = cov[ccols]
    text = [c for c in cov.columns if not pd.api.types.is_numeric_dtype(cov[c])]
    if text:                                             # one-hot, first level (alphabetical) = reference
        cov = pd.get_dummies(cov, columns=text, drop_first=True, dtype=float)
        print(f"  one-hot encoded text covariate(s) {', '.join(text)} -> {', '.join(c for c in cov.columns if c not in ccols)}")
    keep = set(mat.columns) & set(cov.index[cov.notna().all(axis=1)])
    print(f"  with complete covariates: {len(keep)} of {mat.shape[1]}")
    subj_file = resolve_path(get(cfg, "PHENOTYPE.subject_list_file"), cfg)
    if subj_file:
        subj = {ln.strip() for ln in open(subj_file) if ln.strip()}
        keep &= subj
        print(f"  in subject list ({len(subj)}): {len(keep)}")
    geno = genotype_samples(cfg)
    if geno is not None:
        keep &= geno
        print(f"  with genotypes: {len(keep)}")
    samples = [c for c in mat.columns if c in keep]
    if not samples:
        die("no sample passes the cohort filters")
    mat, cov = mat[samples], cov.loc[samples]
    for c in cov.columns:
        if cov[c].nunique() == 1:
            print(f"  WARNING: covariate {c} is constant in the cohort; drop it from COVARIATES.columns")

    # 4. feature filter
    frac = float(get(cfg, "PHENOTYPE.min_observed_fraction", 0.0))
    obs = mat.notna().mean(axis=1)
    n0 = mat.shape[0]
    mat = mat.loc[obs >= frac]
    print(f"  features observed in >= {frac:.0%} of samples: {mat.shape[0]} of {n0}")

    # 5. normalization
    if norm.startswith("log2_median"):
        pc = float(get(cfg, "PHENOTYPE.log2_pseudocount", 0.0))
        if (mat.min().min() + pc) <= 0:
            die("log2 needs positive values; set PHENOTYPE.log2_pseudocount or use normalization: none")
        lg = np.log2(mat + pc)
        med = lg.median(axis=0)                          # per-sample median, over observed features
        mat = lg - med + med.median()                    # median-centre samples, keep the overall level
        print("  log2 + per-sample median centring applied")
    if norm.endswith("int"):
        mat = int_rows_nan_safe(mat)
        print("  rank-based inverse normal transform per feature (NA kept)")

    # Optional abundance imputation after donor QC and filtering, before PEER.
    expected = get(cfg, "PHENOTYPE.expected_samples")
    if expected is not None and (len(samples) != expected or not cov.index.is_unique):
        die(f"expected {expected} unique donors with complete covariates")
    mode = get(cfg, "PHENOTYPE.pre_peer_imputation", "none")
    if mode == "knn":
        from sklearn.impute import KNNImputer
        k = int(get(cfg, "PHENOTYPE.n_neighbors", 10))
        if mat.empty or mat.isna().all().any() or (mat.count(axis=1) < k).any() or k < 1:
            die("KNN requires nonempty donors and at least k observations per protein")
        if get(cfg, "FILTER_IMPUTE.max_missing") != 0:
            die("set FILTER_IMPUTE.max_missing to 0 to disable residual imputation")
        raw = mat.to_numpy(dtype=float, copy=True)
        missing = np.isnan(raw)
        filled = KNNImputer(n_neighbors=k, weights="uniform").fit_transform(raw.T).T
        if filled.shape != raw.shape or not np.isfinite(filled).all() or not np.array_equal(
                filled[~missing], raw[~missing]):
            die("KNN failed to preserve shape, observed values or finite output")
        ensure_dir(P["full"])
        mat.to_csv(P["full"].replace(".full.csv", ".observed.csv"))
        mat = pd.DataFrame(filled, index=mat.index, columns=mat.columns)
        print(f"  pre-PEER donor KNN: k={k}, filled {missing.sum()} values")
    elif mode != "none":
        die("PHENOTYPE.pre_peer_imputation must be none or knn")

    # 6. write
    n_na = int(mat.isna().sum().sum())
    complete = mat.loc[mat.notna().all(axis=1)]
    for obj, key in ((mat, "full"), (complete, "complete")):
        ensure_dir(P[key])
        obj.to_csv(P[key])
    ensure_dir(P["covariates"])
    cov.index.name = "sample_id"
    cov.to_csv(P["covariates"])
    print(f"  full     : {mat.shape[0]} x {mat.shape[1]}, {n_na} missing "
          f"({100 * n_na / max(mat.size, 1):.2f}%) -> {P['full']}")
    print(f"  complete : {complete.shape[0]} features ({100 * complete.shape[0] / max(mat.shape[0], 1):.1f}%) "
          f"-> {P['complete']}")
    print(f"  covariates: {cov.shape[0]} samples x {cov.shape[1]} ({', '.join(cov.columns)}) -> {P['covariates']}")
    if complete.empty:
        die("no feature is complete across all samples; PEER/PCA needs at least some")


if __name__ == "__main__":
    main()
