#!/usr/bin/env python3
"""
5_phenotype_bed.py -- stage 5: give every feature a genomic position and write the tensorQTL BED.

With MAPPING.joint_adjustment, use stage-1 abundances for the stage-4 eligible rows.
Stage 6 supplies the design to TensorQTL. Otherwise write residuals as before.

Two position sources (FEATURE_POSITIONS.source):
  gtf_tss  gene-level features (expression, protein): the gene's TSS from a GTF. A feature is matched
           to a gene by, in order: exact gene_id -> gene_id without version -> gene_name. If features
           are not gene IDs or symbols (e.g. UniProt entry names), give feature_map_file to translate
           them first. Written as start = TSS-1, end = TSS (BED, 0-based half-open), so tensorQTL
           reads the phenotype position as exactly the TSS.
  file     features with their own coordinates (APA 3'UTR, splicing intron cluster, CpG, peak):
           a TSV with feature_id, chr, start, end in BED convention (0-based start). tensorQTL then
           measures the cis window from both ends of the interval.

Chromosome names follow the genotype .pvar ("chr1" or "1"); tensorQTL matches them as strings, and a
mismatch drops every phenotype ("No phenotypes remain after filters").

Input: stage-4 output if present (FILTER_IMPUTE), else the stage-3 residuals with incomplete features
dropped. Outputs (OUTPUT.dir/5_bed/): <COHORT>.phenotype.bed.gz and .feature_positions.tsv (how each
feature was placed, including the unplaced ones).
Usage:  python 5_phenotype_bed.py --config config/my_qtl.yaml

Provenance: generalized in 2026-12 by Qing (Leah) Li from 8b_qtl_phenotype_bed.py. GTF parsing is now
self-contained (previously imported from a separate framework checkout).
"""
import argparse
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qtl_common import banner, die, ensure_dir, get, input_path, load_config, paths, require_fresh, resolve_path


def read_gtf_genes(path):
    """Gene TSS table. Uses 'gene' lines; if the GTF has none (some collapsed gene models), the gene span
    is taken from its transcript/exon lines."""
    opener = gzip.open if path.endswith(".gz") else open
    rid, rname = re.compile(r'gene_id "([^"]+)"'), re.compile(r'gene_name "([^"]+)"')
    rows, span = [], {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "transcript", "exon"):
                continue
            gid, gname = rid.search(f[8]), rname.search(f[8])
            if not gid:
                continue
            start, end = int(f[3]), int(f[4])
            if f[2] == "gene":
                rows.append((gid.group(1), gname.group(1) if gname else None, f[0],
                             start if f[6] == "+" else end))
            else:
                a = span.setdefault(gid.group(1), [gname.group(1) if gname else None, f[0], f[6], start, end])
                a[3], a[4] = min(a[3], start), max(a[4], end)
    if not rows and span:
        print("  GTF    : no 'gene' lines; using the span of each gene's transcript/exon lines")
        rows = [(g, a[0], a[1], a[3] if a[2] == "+" else a[4]) for g, a in span.items()]
    g = pd.DataFrame(rows, columns=["gene_id", "gene_name", "chr", "tss"])
    print(f"  GTF    : {len(g)} genes")
    return g


def pvar_chrom_style(cfg):
    tmpl = resolve_path(get(cfg, "MAPPING.genotype_perchr"), cfg)
    if not tmpl:
        return None
    prefix = tmpl.replace("{chrom}", str((get(cfg, "CHROMS") or [1])[0]))
    for ext in (".pvar", ".pgen", ".psam"):
        if prefix.endswith(ext):
            prefix = prefix[: -len(ext)]
    pvar = prefix + ".pvar"
    if not os.path.exists(pvar):
        return None
    with open(pvar) as fh:
        for line in fh:
            if not line.startswith("#"):
                return "chr" if line.startswith("chr") else ""
    return None


def norm_chrom(c, style):
    s = str(c)
    s = s[3:] if s.lower().startswith("chr") else s
    return ("chr" + s) if style == "chr" else s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    a = ap.parse_args()
    cfg = load_config(a.config)
    P = paths(cfg)
    banner("stage 5 · phenotype BED", a.config, cfg)

    # ---- phenotype matrix --------------------------------------------------
    if get(cfg, "MAPPING.joint_adjustment", False):
        # TensorQTL projects both genotype and abundance on the stage-2 design.
        require_fresh(P["design"], [P["complete"], P["covariates"]], "2_hidden_factors.py")
        require_fresh(P["filtered"], [P["design"], P["residuals"]], "4_filter_impute.py")
        eligible = pd.read_csv(P["filtered"], index_col=0).index
        expr = pd.read_csv(P["full"], index_col=0).loc[eligible]
        if expr.isna().any().any():
            die("joint adjustment requires complete pre-residualization phenotypes")
        print(f"  joint adjustment: {len(expr)} stage-4 eligible features from {P['full']}")
    elif os.path.exists(P["filtered"]):
        require_fresh(P["filtered"], [P["residuals"], P["residuals_int"]], "4_filter_impute.py")
        expr = pd.read_csv(P["filtered"], index_col=0)
        print(f"  input  : {P['filtered']} (stage 4)")
    elif os.path.exists(P["residuals"]):
        require_fresh(P["residuals"], [P["design"]], "3_residualize.py")
        expr = pd.read_csv(P["residuals"], index_col=0)
        n0 = expr.shape[0]
        expr = expr.dropna()
        print(f"  input  : {P['residuals']} (stage 3); dropped {n0 - expr.shape[0]} features with missing values")
    else:
        die("no stage-3/4 output found; run the earlier stages first")
    expr.index = expr.index.astype(str)

    style = pvar_chrom_style(cfg)
    if style is None:
        style = get(cfg, "FEATURE_POSITIONS.chrom_prefix", "chr")
        print(f"  chromosome names: '{style or 'none'}' prefix (from config; genotype .pvar not readable)")
    else:
        print(f"  chromosome names: '{style or 'none'}' prefix (matches the genotype .pvar)")
    chroms = [norm_chrom(c, style) for c in (get(cfg, "CHROMS") or range(1, 23))]

    # ---- positions ----------------------------------------------------------
    source = get(cfg, "FEATURE_POSITIONS.source", required=True)
    audit = []
    if source == "file":
        pos = pd.read_csv(input_path(cfg, "FEATURE_POSITIONS.positions_file"), sep="\t", dtype=str)
        key = get(cfg, "FEATURE_POSITIONS.id_column")
        if key:
            pos = pos[[key, "chr", "start", "end"]].rename(columns={key: "feature_id"})
            if pos["feature_id"].duplicated().any():
                die("ambiguous position IDs in FEATURE_POSITIONS.positions_file")
        # a tensorQTL-style BED (#chr/start/end/phenotype_id, optionally followed by sample columns) is accepted as is
        pos = pos.rename(columns={"#chr": "chr", "#chrom": "chr", "chrom": "chr", "phenotype_id": "feature_id", "gene_id": "feature_id"})
        pos = pos[[c for c in ("feature_id", "chr", "start", "end") if c in pos.columns]]
        need = {"feature_id", "chr", "start", "end"}
        if not need <= set(pos.columns):
            die("positions_file needs columns feature_id, chr, start, end")
        pos["feature_id"] = pos["feature_id"].astype(str)
        pos = pos.drop_duplicates("feature_id").set_index("feature_id")
        for f in expr.index:
            if f in pos.index:
                r = pos.loc[f]
                audit.append((f, None, norm_chrom(r["chr"], style), int(r["start"]), int(r["end"]), "positions_file"))
            else:
                audit.append((f, None, None, None, None, "not_in_positions_file"))
    elif source == "gtf_tss":
        genes = read_gtf_genes(input_path(cfg, "FEATURE_POSITIONS.gtf"))
        by_id = genes.drop_duplicates("gene_id").set_index("gene_id")
        by_nover = {g.split(".")[0]: g for g in by_id.index}
        by_name = {}
        for gid, name in zip(genes["gene_id"], genes["gene_name"]):
            if name is not None:
                by_name.setdefault(name, gid)
        fmap = {}
        mfile = resolve_path(get(cfg, "FEATURE_POSITIONS.feature_map_file"), cfg)
        if mfile:
            m = pd.read_csv(mfile, sep=None, engine="python", dtype=str)
            fc = get(cfg, "FEATURE_POSITIONS.feature_map_from", required=True)
            tc = get(cfg, "FEATURE_POSITIONS.feature_map_to", required=True)
            suffix = get(cfg, "FEATURE_POSITIONS.feature_map_strip_suffix", "")
            for k, v in zip(m[fc], m[tc]):
                if isinstance(v, str) and v.strip():
                    k = k[: -len(suffix)] if suffix and k.endswith(suffix) else k
                    fmap.setdefault(k, v)
            print(f"  feature map: {len(fmap)} entries from {mfile}")
        for f in expr.index:
            cand = fmap.get(f, f)
            gid, how = None, None
            if cand in by_id.index:
                gid, how = cand, "gene_id"
            elif cand.split(".")[0] in by_nover:
                gid, how = by_nover[cand.split(".")[0]], "gene_id_no_version"
            elif cand in by_name:
                gid, how = by_name[cand], "gene_name"
            elif f in by_name:
                gid, how = by_name[f], "gene_name_of_feature"
            if gid is None:
                audit.append((f, None, None, None, None, "no_gene_match"))
            else:
                r = by_id.loc[gid]
                audit.append((f, gid, norm_chrom(r["chr"], style), int(r["tss"]) - 1, int(r["tss"]), how))
    else:
        die("FEATURE_POSITIONS.source must be gtf_tss or file")

    aud = pd.DataFrame(audit, columns=["feature_id", "gene_id", "chr", "start", "end", "placed_by"])
    placed = aud[aud["chr"].isin(chroms)].copy()
    off = aud["chr"].notna() & ~aud["chr"].isin(chroms)
    aud.loc[off, "placed_by"] = "chromosome_not_analysed"
    print("  placement: " + ", ".join(f"{k}={v}" for k, v in aud["placed_by"].value_counts().items()))
    if placed.empty:
        die("no feature could be placed on the analysed chromosomes")

    # ---- write the BED, sorted by CHROMS order then position -----------------
    placed["_c"] = placed["chr"].map({c: i for i, c in enumerate(chroms)})
    placed = placed.sort_values(["_c", "start", "end"])
    bed = placed[["chr", "start", "end", "feature_id"]].rename(columns={"chr": "#chr", "feature_id": "phenotype_id"})
    bed = bed.reset_index(drop=True).join(expr.loc[placed["feature_id"]].reset_index(drop=True))
    ensure_dir(P["bed"])
    bed.to_csv(P["bed"], sep="\t", index=False, float_format="%.8g", compression="gzip")
    aud.to_csv(P["bed_map"], sep="\t", index=False)
    print(f"  wrote  : {P['bed']}  ({len(bed)} phenotypes x {bed.shape[1] - 4} samples)")
    extra = get(cfg, "OUTPUT.bed_file")   # optional: also write the BED to a fixed path (e.g. an existing pipeline's name)
    if extra:
        extra = resolve_path(extra, cfg)
        ensure_dir(extra)
        bed.to_csv(extra, sep="\t", index=False, float_format="%.8g", compression="gzip")
        print(f"  also   : {extra}")
    print(f"           {P['bed_map']}")


if __name__ == "__main__":
    main()
