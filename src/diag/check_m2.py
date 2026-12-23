"""Read-only GTEx and VUMC M2 checks. Use the cohort wrapper from src."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

SRC = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SRC / "M2_BulkTranscriptomics/02_quantitative_trait_loci"))
from qtl_common import load_config, paths, resolve_path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def matrix(path, **kwargs):
    df = pd.read_csv(path, **kwargs)
    require(df.index.is_unique and not df.index.hasnans and df.columns.is_unique,
            f"Missing or duplicated IDs in {path}")
    return df


def same(a, b, label, tol=1e-9):
    require(a.index.equals(b.index) and a.columns.equals(b.columns)
            and np.allclose(a, b, rtol=tol, atol=1e-12, equal_nan=True),
            f"{label}: mismatched IDs, order or values")


def design_rank(df):
    x = np.column_stack([np.ones(len(df)), df.to_numpy(dtype=float)])
    require(np.isfinite(x).all(), "Nonfinite covariate or factor")
    rank = np.linalg.matrix_rank(x)
    print(f"Adjustment design: {len(df)} donors, rank {rank}/{x.shape[1]} including intercept")
    if rank < x.shape[1]:
        print("WARNING: rank deficient. Inspect redundant factors or covariates.")


def check_cis(cfg, files, bed, *, gtex):
    path = Path(files["qtl_dir"]) / (cfg["COHORT"] + ".cis_qtl.txt.gz")
    cis = matrix(path, sep="\t", index_col=0)
    if gtex:
        require(set(cis.index) == set(bed.index), "BED/cis phenotype mismatch")
    else:
        require(len(cis) and set(cis.index) <= set(bed.index), "Unexpected cis phenotype IDs")
        if len(bed) != len(cis):
            print("WARNING: some BED phenotypes have no cis result. Check chromosome coverage and logs.")
    col = "pval_beta_bh" if "pval_beta_bh" in cis else "qval"
    require(cis[col].between(0, 1).all(), f"Invalid {col}")
    if col == "pval_beta_bh":
        p = cis["pval_beta"].to_numpy()
        order = np.argsort(p)
        scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
        bh = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
        require(np.allclose(cis[col].to_numpy()[order], bh, rtol=1e-7, atol=1e-12),
                "BH values do not match pval_beta")
    fdr = cfg["MAPPING"]["cis"]["fdr"]
    hits = int((cis[col] <= fdr).sum())
    print(f"{path}\n{hits}/{len(cis)} phenotypes with {col} <= {fdr}")


def check_branch(config, section, cohort, observed):
    cfg = load_config(config, section)
    files = paths(cfg)
    pwas = section == "PWAS_PREP"
    if pwas:
        model = cohort["PWAS"]
        require(model["trainer"] == "2_xwas_models_covar.R", "Unexpected trainer")
        for field, key in (("phenotype_file", "full"), ("design_file", "design")):
            f = Path(resolve_path(model[field], cohort))
            require(f == Path(files[key]), f"PWAS.{field} does not match PWAS_PREP")
            print(f"PWAS.{field} = {f}")
        require(cfg["PHENOTYPE"]["pre_peer_imputation"] == "none", "PWAS must retain gaps")
    else:
        require(cfg["MAPPING"]["joint_adjustment"] is False and
                cfg["PHENOTYPE"]["pre_peer_imputation"] == "knn",
                "Expected KNN before PEER and residual mapping without further adjustment")

    full = matrix(files["full"], index_col=0)
    complete = matrix(files["complete"], index_col=0)
    same(full if pwas else full.where(observed.notna()), observed, f"{section} observed")
    if not pwas:
        require(np.isfinite(full.to_numpy()).all(), "Incomplete pQTL matrix")
    same(complete, full.dropna(), f"{section} PEER input")
    print(f"{section}: {len(full)} proteins, {len(complete)} complete, {full.isna().sum().sum()} gaps")

    design = matrix(files["design"], sep="\t", index_col=0)
    cov = matrix(files["covariates"], index_col=0)
    known = cfg["COVARIATES"]["columns"]
    require(design.columns.equals(full.columns) and design.index.is_unique,
            f"{section}: duplicate terms or mismatched donor order")
    require(set(design.index) == set(known + [f"PEER{i}" for i in range(1, 16)]),
            f"{section}: expected 7 covariates and PEER1–PEER15")
    same(design.loc[known].T, cov, f"{section} covariates")
    x = np.column_stack([np.ones(full.shape[1]), design.T])
    require(np.isfinite(x).all() and np.linalg.matrix_rank(x) == 23, f"{section}: invalid design")
    if Path(files["design"]).stat().st_mtime < Path(files["full"]).stat().st_mtime:
        require(pwas and model.get("allow_older_design") is True,
                f"{section}: design predates phenotype. Check run provenance.")
        print(f"WARNING: {section}: design predates phenotype. Reusing existing PEER factors "
              "after input checks. Original PEER run provenance is unverified.", file=sys.stderr)
    print(f"{section}: 22 terms, rank 23 with intercept")
    if pwas:
        return

    bed = matrix(files["bed"], sep="\t", index_col=3).iloc[:, 3:]
    require(len(bed) == 6296 and bed.index.is_unique, "Expected 6,296 distinct BED phenotypes")
    residuals = matrix(files["residuals"], index_col=0)
    y = full.to_numpy(dtype=float).T
    expected = full.copy()
    expected.iloc[:, :] = (y - x @ np.linalg.lstsq(x, y, rcond=None)[0]).T
    same(residuals, expected, "stage 3 OLS residuals", tol=1e-6)
    filtered = matrix(files["filtered"], index_col=0)
    same(filtered, residuals.dropna(), "stage 4 filtered residuals")
    same(bed, filtered.loc[bed.index], "stage 5 residual BED", tol=1e-6)
    print("Verified stage 3 residuals -> stage 4 filtered residuals -> stage 5 BED")
    check_cis(cfg, files, bed, gtex=True)


def check_gtex(config, branch):
    cohort = yaml.safe_load(config.read_text(encoding="utf-8"))
    src = cohort["PREPROCESS"]["output_full_file"]
    raw = pd.read_csv(resolve_path(src, cohort), index_col=0)
    require(raw.shape == (7774, 107) and raw.index.is_unique and raw.columns.is_unique,
            "Expected 7,774 distinct proteins and 107 donors")
    observed = raw.loc[raw.count(axis=1) >= 54]
    require(len(observed) == 6505 and len(observed.dropna()) == 4129 and
            observed.isna().sum().sum() == 44707, "Unexpected GTEx N107 missingness")
    for label, section in (("pwas", "PWAS_PREP"), ("pqtl", "PQTL")):
        if branch in ("all", label):
            require(cohort[section]["PHENOTYPE"]["input_file"] == src, f"{section}: wrong source")
            check_branch(config, section, cohort, observed)


def vumc_pwas(cfg):
    p = cfg["PWAS"]

    def path(key):
        return resolve_path(key, cfg)

    require(p["trainer"] == "2_xwas_models_covar.R", "Unexpected trainer")
    expr = matrix(path(p["phenotype_file"]), index_col=0)
    stats = (len(expr), expr.shape[1], len(expr.dropna()), int(expr.isna().sum().sum()))
    print("PWAS proteins, donors, complete, missing:", stats)
    require(stats == (9123, 323, 5335, 158288), "Archive differs from the local VUMC reference")
    sm = p["sample_map"]
    ids = pd.read_csv(path(sm["file"]), dtype=str)[
        [sm["protein_id_column"], sm["genotype_id_column"]]].dropna()
    require(all(ids[col].is_unique for col in ids), "Nonunique sample map")
    rename = dict(ids.values)
    require(set(expr.columns) <= set(rename), "Unmapped protein sample")
    donors = expr.columns.map(rename)

    def adjusters(key, columns):
        frame = matrix(path(p[key]), index_col=0)
        frame.index = frame.index.astype(str).map(lambda s: rename.get(s, s))
        require(frame.index.is_unique and set(donors) <= set(frame.index),
                f"Check sample alignment in {key}")
        return frame.loc[donors, p.get(columns) or list(frame.columns)].astype(float)

    cov = adjusters("covariates_file", "covariate_columns")
    peer = adjusters("peer_file", "peer_columns")
    print(f"PWAS adjustments: {cov.shape[1]} covariates and {peer.shape[1]} supplied factors")
    require(peer.shape[1] > 0 and cov.shape[1] > 0, "Missing adjustment terms")
    design_rank(pd.concat([cov, peer], axis=1))
    fm = p["feature_mapping"]
    lookup = pd.read_csv(path(fm["file"]), sep="\t", dtype=str)
    keys = set(lookup[fm["feature_column"]])
    hits = sum(k in keys or k + fm.get("feature_suffix", "") in keys for k in expr.index)
    require(hits and fm["gene_id_column"] in lookup, "Check feature mapping columns and IDs")
    print(f"Protein identifiers found in lookup before GENCODE filtering: {hits}")
    for key in (cfg["gene_annot_file"], *[template.replace("{chrom}", str(c))
                for c in cfg["CHROMS"] for template in
                (p["genotype"]["traw_template"], p["snp_filter_rsid_file"])]):
        f = Path(path(key))
        require(f.is_file() and f.stat().st_size, f"Missing or empty: {f}")
    print("PWAS input paths verified. Output directory:", path(p["output_dir"]))


def vumc_pqtl(config):
    cfg = load_config(config)
    f = paths(cfg)
    raw = matrix(resolve_path(cfg["PHENOTYPE"]["input_file"], cfg), sep="\t", index_col=3).iloc[:, 3:]
    require(raw.shape == (8766, 323) and np.isfinite(raw.to_numpy()).all(), "Unexpected imputed BED")
    full = matrix(f["full"], index_col=0)
    same(full, raw, "Stage 1 abundance")
    same(matrix(f["complete"], index_col=0), full, "PEER input")
    cov = matrix(f["covariates"], index_col=0)
    design = matrix(f["design"], sep="\t", index_col=0)
    require(design.columns.equals(full.columns), "Design donor mismatch")
    same(design.loc[cfg["COVARIATES"]["columns"]].T, cov, "Known covariates")
    n = sum(design.index.str.startswith("PEER"))
    print(f"pQTL: {len(full)} complete features, {n} PEER factors")
    require(n > 0, "No PEER factors found")
    design_rank(design.T)
    filtered = matrix(f["filtered"], index_col=0)
    adjusted = matrix(f["residuals_int"], index_col=0)
    same(filtered, adjusted.loc[filtered.index], "Filtered INT residuals")
    bed = matrix(f["bed"], sep="\t", index_col=3).iloc[:, 3:]
    same(bed, filtered.loc[bed.index], "Mapping BED", 1e-6)
    exported = matrix(resolve_path(cfg["OUTPUT"]["bed_file"], cfg), sep="\t", index_col=3)
    same(exported.iloc[:, 3:], bed, "Exported BED", 1e-6)
    check_cis(cfg, f, bed, gtex=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", choices=("gtex", "vumc"), required=True)
    parser.add_argument("branch", nargs="?", choices=("pwas", "pqtl", "all"), default="all")
    parser.add_argument("--config", type=Path)
    args = parser.parse_args()
    config = args.config or SRC / "config" / f"config_crc_protein_{args.cohort}.yaml"
    if args.cohort == "gtex":
        check_gtex(config, args.branch)
        print("PASS: selected GTEx preparation/output checks")
        return
    failed = False
    for branch in ("pwas", "pqtl"):
        if args.branch in ("all", branch):
            try:
                if branch == "pwas":
                    vumc_pwas(yaml.safe_load(config.read_text(encoding="utf-8")))
                else:
                    vumc_pqtl(config)
                print(f"PASS: {branch}")
            except (ValueError, KeyError, OSError) as exc:
                failed = True
                print(f"FAIL: {branch}: {exc}", file=sys.stderr)
    sys.exit(int(failed))


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError) as exc:
        sys.exit(f"Check failed: {exc}")
