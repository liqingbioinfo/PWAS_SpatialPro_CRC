#!/usr/bin/env python3
"""
6_qtl_map.py -- stage 6: cis- and trans-QTL mapping with tensorQTL.

  --mode cis_nominal      all variant-phenotype pairs within the cis window
                          -> <COHORT>.cis_qtl_pairs.<chr>.parquet (one per chromosome)
  --mode cis_permutation  one row per phenotype: top cis variant, beta-approximated permutation P,
                          then ONE false-discovery calibration across all chromosomes
                          -> <COHORT>.cis_qtl.txt.gz  (q-values with R qvalue via rpy2, else
                             Benjamini-Hochberg on pval_beta in column pval_beta_bh)
  --mode trans            every phenotype against the variants of each chromosome; pairs closer
                          than trans.cis_window to the phenotype are removed
                          -> <COHORT>.trans_qtl_pairs.<chr>.parquet
  --mode cis | all        cis = nominal + permutation; all = cis + trans
  --chrom C               one chromosome (e.g. one HPC array task per chromosome). With the permutation
                          pass this writes <COHORT>.cis_qtl.chr<C>.txt.gz WITHOUT FDR; when all are
                          done, run --mode cis_fdr to combine them and calibrate the FDR once.
  --mode cis_fdr          combine the per-chromosome permutation files -> <COHORT>.cis_qtl.txt.gz

MAPPING.joint_adjustment enables the stage-2 design automatically with stage-5 abundance BEDs.
Covariates: none by default, because the phenotype is the stage-3 residual (covariates and hidden
factors already removed); giving them again would adjust twice. --covariates passes the stage-2 design
(OUTPUT.dir/2_hidden_factors/<COHORT>.covariates_and_factors.txt) -- use it only if stage 5 was fed a
non-residualized matrix.

Genotypes: PLINK 2 pgen/pvar/psam per chromosome (MAPPING.genotype_perchr with a {chrom} placeholder).
Sample IDs in the .psam must equal the BED sample columns (stage 1 maps them).
Outputs: OUTPUT.dir/6_qtl/.  Usage:
  python 6_qtl_map.py --config config/my_qtl.yaml --mode cis [--chrom 22] [--dry-run]

Provenance: generalized in 2026-12 by Qing (Leah) Li from 9_qtl_map.py, which called tensorQTL through
a separate framework checkout; tensorQTL (1.0.10) is now called directly.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qtl_common import banner, die, get, load_config, paths, require_fresh, resolve_path

MODES = ("cis_nominal", "cis_permutation", "cis", "trans", "all", "cis_fdr")


def pgen_prefix(tmpl, chrom):
    p = tmpl.replace("{chrom}", str(chrom))
    for ext in (".pvar", ".pgen", ".psam"):
        if p.endswith(ext):
            return p[: -len(ext)]
    return p


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def add_fdr(res, fdr):
    """One FDR calibration over all phenotypes: Storey q-values if R qvalue is available, else BH."""
    import tensorqtl
    try:
        tensorqtl.calculate_qvalues(res, fdr=fdr)
        return "qval"
    except Exception as exc:                       # R qvalue / rpy2 missing
        res["pval_beta_bh"] = bh(res["pval_beta"])
        print(f"  q-values unavailable ({type(exc).__name__}); Benjamini-Hochberg on pval_beta -> pval_beta_bh")
        return "pval_beta_bh"


def write_cis(res, out, fdr):
    qcol = add_fdr(res, fdr)
    res.to_csv(out, sep="\t", float_format="%.10g")
    print(f"  {len(res)} phenotypes; {int((res[qcol] <= fdr).sum())} with {qcol} <= {fdr} -> {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--mode", default="cis", choices=MODES)
    ap.add_argument("--chrom", default=None, help="one chromosome (as listed in CHROMS)")
    ap.add_argument("--covariates", action="store_true", help="pass the stage-2 design (non-residual phenotype only)")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    cfg = load_config(a.config)
    P = paths(cfg)
    banner("stage 6 · QTL mapping (tensorQTL)", a.config, cfg)

    chroms = [str(c) for c in (get(cfg, "CHROMS") or range(1, 23))]
    if a.chrom is not None:
        if str(a.chrom) not in chroms:
            die(f"--chrom {a.chrom} is not in CHROMS")
        chroms = [str(a.chrom)]
    tmpl = resolve_path(get(cfg, "MAPPING.genotype_perchr", required=True), cfg)
    if "{chrom}" not in tmpl:
        die("MAPPING.genotype_perchr needs a {chrom} placeholder")
    missing = [pgen_prefix(tmpl, c) + ext for c in chroms for ext in (".pgen", ".pvar", ".psam")
               if not os.path.exists(pgen_prefix(tmpl, c) + ext)]
    if missing:
        die(f"{len(missing)} genotype file(s) missing, e.g. {missing[:3]}")
    cis_cfg, trans_cfg = get(cfg, "MAPPING.cis", {}), get(cfg, "MAPPING.trans", {})
    out_dir, prefix = P["qtl_dir"], str(cfg["COHORT"])
    fdr = float(cis_cfg.get("fdr", 0.05))
    if a.mode == "cis_fdr":                            # combine per-chromosome permutation results
        if a.chrom is not None:
            die("--mode cis_fdr combines all CHROMS; do not pass --chrom")
        files = {c: os.path.join(out_dir, f"{prefix}.cis_qtl.chr{c}.txt.gz") for c in chroms}
        absent = [c for c, f in files.items() if not os.path.exists(f)]
        if absent:
            die("per-chromosome permutation results missing for chromosome(s) " + ", ".join(absent))
        res = pd.concat([pd.read_csv(f, sep="\t", index_col=0) for f in files.values()])
        res = res.drop(columns=[c for c in ("qval", "pval_nominal_threshold", "pval_beta_bh") if c in res.columns])
        write_cis(res, os.path.join(out_dir, f"{prefix}.cis_qtl.txt.gz"), fdr)
        return
    if get(cfg, "MAPPING.joint_adjustment", False):
        require_fresh(P["design"], [P["complete"], P["covariates"]], "2_hidden_factors.py")
        require_fresh(P["bed"], [P["full"], P["design"]], "5_phenotype_bed.py")
        a.covariates = True
    require_fresh(P["bed"], [P["filtered"], P["residuals"]], "5_phenotype_bed.py")
    print(f"  BED      : {P['bed']}\n  genotype : {tmpl}\n  mode     : {a.mode}; chromosomes {', '.join(chroms)}")
    print("  covariates: " + (P["design"] + " (passed)" if a.covariates else "none (residual phenotype)"))
    if a.dry_run:
        print("dry run: inputs present; stopping.")
        return

    import tensorqtl
    from tensorqtl import cis, pgen, trans
    os.makedirs(out_dir, exist_ok=True)
    pheno, pheno_pos = tensorqtl.read_phenotype_bed(P["bed"])
    pheno.columns = pheno.columns.astype(str)
    cov = None
    if a.covariates:
        cov = pd.read_csv(P["design"], sep="\t", index_col=0).T
        cov.index = cov.index.astype(str)
    print(f"  phenotypes: {pheno.shape[0]} x {pheno.shape[1]} samples")

    def load_chr(c):
        pr = pgen.PgenReader(pgen_prefix(tmpl, c))
        g = pr.load_genotypes()
        v = pr.variant_df
        g.columns = g.columns.astype(str)
        common = [s for s in pheno.columns if s in set(g.columns)]
        if not common:
            die(f"no shared sample IDs between the BED and {pgen_prefix(tmpl, c)}.psam")
        if len(common) < pheno.shape[1]:
            print(f"    {pheno.shape[1] - len(common)} phenotype sample(s) lack genotypes on chr {c}; excluded")
        return g[common], v, common

    def chrom_mask(v, c):
        labels = set(v["chrom"].astype(str).unique())
        m = pheno_pos["chr"].astype(str).isin(labels)
        if not m.any():
            print(f"    chr {c}: no phenotype on genotype contig(s) {sorted(labels)[:3]} -- check chr naming")
        return m

    window = int(cis_cfg.get("window", 1_000_000))
    maf = float(cis_cfg.get("maf_threshold", 0.0))

    do_nom = a.mode in ("cis_nominal", "cis", "all")
    do_perm = a.mode in ("cis_permutation", "cis", "all")
    do_trans = a.mode in ("trans", "all")
    seed = {"seed": int(cis_cfg["seed"])} if cis_cfg.get("seed") is not None else {}
    frames = []
    for c in chroms:                                   # genotypes are loaded once per chromosome
        print(f"\n== chromosome {c} ==")
        g, v, common = load_chr(c)
        cv = None if cov is None else cov.loc[common]
        if get(cfg, "MAPPING.joint_adjustment", False):
            if len(common) != pheno.shape[1]:
                die(f"chromosome {c} is missing phenotype donors")
            design = np.column_stack([np.ones(len(common)), cv.to_numpy(dtype=float)])
            if not np.isfinite(design).all() or np.linalg.matrix_rank(design) < design.shape[1]:
                die("joint adjustment needs finite, independent covariates and factors")
        m = chrom_mask(v, c)
        if m.any() and do_nom:
            cis.map_nominal(g, v, pheno.loc[m, common], pheno_pos[m], prefix, covariates_df=cv,
                            maf_threshold=maf, window=window, output_dir=out_dir)
        if m.any() and do_perm:
            frames.append(cis.map_cis(g, v, pheno.loc[m, common], pheno_pos[m], covariates_df=cv,
                                      maf_threshold=maf, window=window,
                                      nperm=int(cis_cfg.get("nperm", 10000)), **seed))
        if do_trans:
            pairs = trans.map_trans(g, pheno[common], covariates_df=cv, return_sparse=True,
                                    pval_threshold=float(trans_cfg.get("pval_threshold", 1e-5)),
                                    maf_threshold=float(trans_cfg.get("maf_threshold", 0.05)),
                                    batch_size=int(trans_cfg.get("batch_size", 20000)))
            pairs = trans.filter_cis(pairs, pheno_pos, v, window=int(trans_cfg.get("cis_window", 5_000_000)))
            out = os.path.join(out_dir, f"{prefix}.trans_qtl_pairs.{c}.parquet")
            pairs.to_parquet(out)
            print(f"  trans: {len(pairs)} pairs with variants on chr {c} -> {out}")

    if do_perm:
        if not frames:
            die("no chromosome produced a permutation result")
        res = pd.concat(frames)
        if a.chrom is not None:                        # FDR must span all chromosomes: defer it
            out = os.path.join(out_dir, f"{prefix}.cis_qtl.chr{a.chrom}.txt.gz")
            res.to_csv(out, sep="\t", float_format="%.10g")
            print(f"  {len(res)} phenotypes on chr {a.chrom} -> {out} (no FDR yet; run --mode cis_fdr "
                  "after all chromosomes)")
        else:
            write_cis(res, os.path.join(out_dir, f"{prefix}.cis_qtl.txt.gz"), fdr)
    print("\ndone.")


if __name__ == "__main__":
    main()
