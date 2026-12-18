"""Read-only VUMC M2 checks. Run from src with run_vumc_m2.sh check [pwas|pqtl]."""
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


def pwas(cfg):
    p = cfg["PWAS"]

    def path(key):
        return resolve_path(key, cfg)

    require(p["trainer"] == "3_xwas_models_covar.R", "Unexpected trainer")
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


def pqtl(config):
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
    result = Path(f["qtl_dir"]) / (cfg["COHORT"] + ".cis_qtl.txt.gz")
    cis = matrix(result, sep="\t", index_col=0)
    require(len(cis) and set(cis.index) <= set(bed.index), "Unexpected cis phenotype IDs")
    col = "pval_beta_bh" if "pval_beta_bh" in cis else "qval"
    require(cis[col].between(0, 1).all(), "Invalid adjusted p-values")
    if col == "pval_beta_bh":
        p = cis["pval_beta"].to_numpy()
        order = p.argsort()
        scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
        bh = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
        require(np.allclose(cis[col].to_numpy()[order], bh, rtol=1e-7, atol=1e-12),
                "BH values differ from recalculation")
    cutoff = cfg["QTL"]["cis"]["fdr"]
    print(f"{len(bed)} BED rows, {len(cis)} tested, {(cis[col] <= cutoff).sum()} with {col} <= {cutoff}")
    if len(bed) != len(cis):
        print("WARNING: some BED phenotypes have no cis result. Check chromosome coverage and logs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("branch", nargs="?", choices=("pwas", "pqtl", "all"), default="all")
    parser.add_argument("--config", type=Path, default=SRC / "config/config_crc_protein_vumc.yaml")
    args = parser.parse_args()
    failed = False
    for branch in ("pwas", "pqtl"):
        if args.branch in ("all", branch):
            try:
                if branch == "pwas":
                    pwas(yaml.safe_load(args.config.read_text(encoding="utf-8")))
                else:
                    pqtl(args.config)
                print(f"PASS: {branch}")
            except (ValueError, KeyError, OSError) as exc:
                failed = True
                print(f"FAIL: {branch}: {exc}", file=sys.stderr)
    sys.exit(int(failed))
