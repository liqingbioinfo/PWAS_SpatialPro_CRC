"""Read-only checks for the GTEx N107 M2 run. No genotype loading or model fitting."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC / "M2_BulkTranscriptomics/02_quantitative_trait_loci"))
from qtl_common import load_config, paths, resolve_path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def same_matrix(actual, expected, label, tol=1e-9):
    require(actual.index.equals(expected.index) and actual.columns.equals(expected.columns),
            f"{label}: feature or donor IDs differ")
    require(np.allclose(actual, expected, rtol=tol, atol=1e-12, equal_nan=True),
            f"{label}: values or missingness differ")


def check_branch(config, section, cohort, observed):
    cfg = load_config(config, section)
    files = paths(cfg)
    pwas = section == "PWAS_PREP"
    if pwas:
        model = cohort["PWAS"]
        require(model["trainer"] == "3_xwas_models_covar.R", "Unexpected trainer")
        for field, key in (("phenotype_file", "full"), ("design_file", "design")):
            f = Path(resolve_path(model[field], cohort))
            require(f == Path(files[key]), f"PWAS.{field} does not match PWAS_PREP")
            print(f"PWAS.{field} = {f}")
        require(cfg["PHENOTYPE"]["pre_peer_imputation"] == "none", "PWAS must retain gaps")
    else:
        require(cfg["QTL"]["joint_adjustment"] and cfg["PHENOTYPE"]["pre_peer_imputation"] == "knn",
                "Expected KNN abundances with joint adjustment")

    full = pd.read_csv(files["full"], index_col=0)
    complete = pd.read_csv(files["complete"], index_col=0)
    same_matrix(full if pwas else full.where(observed.notna()), observed, f"{section} observed")
    if not pwas:
        require(np.isfinite(full.to_numpy()).all(), "Incomplete pQTL matrix")
    same_matrix(complete, full.dropna(), f"{section} PEER input")
    print(f"{section}: {len(full)} proteins, {len(complete)} complete, {full.isna().sum().sum()} gaps")

    design = pd.read_csv(files["design"], sep="\t", index_col=0)
    cov = pd.read_csv(files["covariates"], index_col=0)
    known = cfg["COVARIATES"]["columns"]
    require(design.columns.equals(full.columns) and design.index.is_unique,
            f"{section}: duplicate terms or mismatched donor order")
    require(set(design.index) == set(known + [f"PEER{i}" for i in range(1, 16)]),
            f"{section}: expected 7 covariates and PEER1–PEER15")
    same_matrix(design.loc[known].T, cov, f"{section} covariates")
    x = np.column_stack([np.ones(full.shape[1]), design.T])
    require(np.isfinite(x).all() and np.linalg.matrix_rank(x) == 23, f"{section}: invalid design")
    require(Path(files["design"]).stat().st_mtime >= Path(files["full"]).stat().st_mtime,
            f"{section}: design predates phenotype. Check run provenance.")
    print(f"{section}: 22 terms, rank 23 with intercept")
    if pwas:
        return

    bed = pd.read_csv(files["bed"], sep="\t", index_col=3).iloc[:, 3:]
    require(len(bed) == 6296 and bed.index.is_unique, "Expected 6,296 distinct BED phenotypes")
    same_matrix(bed, full.loc[bed.index], "pQTL BED", tol=1e-6)
    path = Path(files["qtl_dir"]) / (cfg["COHORT"] + ".cis_qtl.txt.gz")
    cis = pd.read_csv(path, sep="\t", index_col=0)
    require(cis.index.is_unique and set(cis.index) == set(bed.index), "BED/cis phenotype mismatch")
    col = "pval_beta_bh" if "pval_beta_bh" in cis else "qval"
    require(cis[col].between(0, 1).all(), f"Invalid {col}")
    if col == "pval_beta_bh":
        p = cis["pval_beta"].to_numpy()
        order = np.argsort(p)
        scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
        bh = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
        require(np.allclose(cis[col].to_numpy()[order], bh, rtol=1e-7, atol=1e-12),
                "BH values do not match pval_beta")
    fdr = cfg["QTL"]["cis"]["fdr"]
    hits = int((cis[col] <= fdr).sum())
    print(f"{path}\n{hits}/{len(cis)} phenotypes with {col} <= {fdr}")
    if (col, hits, fdr) != ("pval_beta_bh", 324, 0.05):
        print("Note: differs from the recorded ACCRE run (324 with pval_beta_bh <= 0.05).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("branch", choices=["all", "pqtl", "pwas"], nargs="?", default="all")
    parser.add_argument("--config", type=Path, default=SRC / "config/config_crc_protein_gtex.yaml")
    args = parser.parse_args()
    cohort = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    src = cohort["PREPROCESS"]["output_full_file"]
    raw = pd.read_csv(resolve_path(src, cohort), index_col=0)
    require(raw.shape == (7774, 107) and raw.index.is_unique and raw.columns.is_unique,
            "Expected 7,774 distinct proteins and 107 donors")
    observed = raw.loc[raw.count(axis=1) >= 54]
    require(len(observed) == 6505 and len(observed.dropna()) == 4129 and
            observed.isna().sum().sum() == 44707, "Unexpected GTEx N107 missingness")
    for label, section in (("pwas", "PWAS_PREP"), ("pqtl", "PQTL")):
        if args.branch in ("all", label):
            require(cohort[section]["PHENOTYPE"]["input_file"] == src, f"{section}: wrong source")
            check_branch(args.config, section, cohort, observed)
    print("PASS: selected GTEx preparation/output checks")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError) as exc:
        sys.exit(f"GTEx check failed: {exc}")

