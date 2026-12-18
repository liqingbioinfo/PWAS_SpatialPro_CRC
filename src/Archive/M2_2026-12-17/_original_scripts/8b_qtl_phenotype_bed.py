#!/usr/bin/env python3
"""
8_qtl_phenotype_bed.py -- build the tensorQTL phenotype BED from stage-3 residuals.

Stage 8 of the CRC proteins pipeline. Stages 4-7 are the PWAS branch; stages
8-9 are the pQTL branch. Both consume the SAME stage-3 output
(PEER$residuals_file) and neither depends on the other.

    3_residualize_protein.py   proteins x samples residual matrix
            |
            +--> 4..7   PWAS  (cis elastic-net models -> SPrediXcan)
            |
            +--> 8      this script: residuals -> tensorQTL BED
                 9      9_qtl_map.py: cis / trans mapping

Why a dedicated stage instead of LQ_frameworks/QTLS/phenotype.py
---------------------------------------------------------------
`phenotype.expr_to_bed_tss()` assumes the matrix is already keyed by Ensembl
gene ID. The VUMC protein matrix is keyed by UniProt entry name (KV37, NUD4B)
and its columns are protein sample labels, not genotype IDs, so three cohort
specific things have to happen before a BED exists:

  1. protein -> gene, through PWAS$feature_mapping (the same table and the same
     exact -> version-insensitive -> symbol resolution stage 4 uses, so the
     PWAS and pQTL branches cannot disagree about which gene a protein belongs
     to);
  2. gene -> TSS, from the GENCODE GTF;
  3. protein sample label -> genotype ID, through PWAS$sample_map, because
     tensorQTL matches phenotype columns to genotype columns by name.

The GTF parsing itself is reused unchanged from the shared framework
(`annotation.get_gene_annotation`); only the three steps above and the BED
interval convention live here.

TSS interval convention
-----------------------
GTF coordinates are 1-based inclusive; BED is 0-based half-open. For a TSS at
1-based position P this script writes  start = P-1,  end = P,  which is the
GTEx/tensorQTL convention: `read_phenotype_bed()` takes `end` as the TSS, so
the phenotype position comes back as exactly P.

(`annotation.get_tss_table()` in the shared framework writes start = P,
end = P+1, i.e. a position of P+1. That is a 1 bp shift -- immaterial inside a
1 Mb window, but it would make cis-window edges and any downstream distance
column disagree with the GTF by one base. The shift is corrected here rather
than in the shared framework, which this pipeline does not modify.)

Config keys read
----------------
    QTL$tensorqtl_input_file   protein x sample matrix (stage-3 residuals);
                               falls back to PEER$residuals_file
    QTL$bed_file               the BED this stage WRITES (.bed.gz)
    QTL$phenotype_id           'feature' (default) or 'gene_id'
    QTL$na_policy              'drop_features' (default) or 'fail'
    QTL$chromosomes            default: top-level CHROMS, else 1-22
    QTL$framework_dir          default: /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS
    gene_annot_file            GENCODE GTF (top level)
    PWAS$feature_mapping, PWAS$sample_map   protein->gene and protein->genotype IDs

Usage
  python 8_qtl_phenotype_bed.py --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc2.yaml
                              [--dry-run]
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import yaml


# ---------------------------------------------------------------------------
# config helpers (same conventions as stages 1-7)
# ---------------------------------------------------------------------------

def resolve_path(path, remap):
    """Rewrite a config path through PATH_REMAP, longest matching prefix first."""
    if path is None or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def read_table(path, index_col=0):
    sep = "\t" if path.endswith((".txt", ".tsv", ".tsv.gz", ".txt.gz")) else ","
    return pd.read_csv(path, sep=sep, index_col=index_col)


def die(msg):
    sys.exit("ERROR: " + msg)


def import_framework(framework_dir, module):
    """Import a module from LQ_frameworks/QTLS without modifying it."""
    if not os.path.isdir(framework_dir):
        die(f"QTL$framework_dir does not exist: {framework_dir}\n"
            "       This is the shared QTL framework checkout "
            "(/data/l2_bioinfo1/liq17/LQ_frameworks/QTLS on ACCRE).")
    if framework_dir not in sys.path:
        sys.path.insert(0, framework_dir)
    try:
        return __import__(module)
    except ImportError as exc:
        die(f"cannot import {module} from {framework_dir}: {exc}")


# ---------------------------------------------------------------------------
# protein -> gene
# ---------------------------------------------------------------------------

def compress_bed(plain, bed_file):
    """
    plain .bed -> .bed.gz. Returns which writer was used.

    BGZF when a WORKING bgzip or pysam is available, plain gzip otherwise.
    A bgzip on PATH is not assumed to run: a local build linked against a
    missing libcrypto/libhts exits non-zero, and that must not lose the BED.
    tensorQTL's read_phenotype_bed() goes through pandas, so plain gzip is
    readable either way -- only tabix indexing needs real BGZF.
    """
    bgzip = shutil.which("bgzip")
    if bgzip:
        try:
            subprocess.run([bgzip, "-f", plain], check=True)
            return "bgzip"
        except (subprocess.CalledProcessError, OSError) as exc:
            print(f"  NOTE: {bgzip} did not run ({exc});")
            print("        falling back. `module load HTSlib` (or pip install "
                  "pysam) for a BGZF file.")
    try:
        import pysam
        pysam.tabix_compress(plain, bed_file, force=True)
        os.remove(plain)
        return "BGZF via pysam"
    except Exception:
        pass
    with open(plain, "rb") as fin, gzip.open(bed_file, "wb") as fout:
        shutil.copyfileobj(fin, fout)
    os.remove(plain)
    return "gzip"


def load_feature_gene_map(pwas_cfg, remap):
    """
    Return {feature_id -> (gene_id, gene_name)} from PWAS$feature_mapping.

    mode: mapping_file  VUMC. Features are UniProt entry names; the lookup
                        table is keyed <feature><feature_suffix> (KV37_HUMAN).
    mode: gencode       GTEx. Features are already gene symbols, so the GTF
                        itself is the mapping and this returns {} -- the caller
                        falls back to symbol resolution.
    """
    fm = pwas_cfg.get("feature_mapping") or {}
    mode = fm.get("mode", "gencode")
    if mode == "gencode":
        return {}, mode
    if mode != "mapping_file":
        die(f"PWAS$feature_mapping.mode must be mapping_file or gencode, got '{mode}'")

    path = resolve_path(fm.get("file"), remap)
    if path is None:
        die("PWAS$feature_mapping.mode is mapping_file but no .file is set")
    if not os.path.exists(path):
        die(f"PWAS$feature_mapping.file not found: {path}")

    feat_col = fm.get("feature_column", "From")
    gid_col = fm.get("gene_id_column", "gene_id")
    gname_col = fm.get("gene_name_column", "gene_name")
    suffix = fm.get("feature_suffix", "")

    tbl = pd.read_csv(path, sep="\t", dtype=str)
    for col in (feat_col, gid_col):
        if col not in tbl.columns:
            die(f"PWAS$feature_mapping.file has no '{col}' column; found: "
                + ", ".join(tbl.columns))
    if gname_col not in tbl.columns:
        tbl[gname_col] = None

    out = {}
    for _, row in tbl.iterrows():
        key = str(row[feat_col])
        if suffix and key.endswith(suffix):
            key = key[: -len(suffix)]
        gid = row[gid_col]
        if pd.isna(gid) or str(gid).strip() == "":
            continue
        out.setdefault(key, (str(gid), row[gname_col]))
    return out, mode


def build_tss_table(gtf_file, framework_dir, chroms, chrom_style):
    """
    Gene -> TSS, using the shared framework's GTF parser unchanged.

    Returns a frame indexed by geneid with columns chrom, tss (1-based),
    genename, plus lookup helpers keyed by unversioned ID and by symbol.
    """
    annotation = import_framework(framework_dir, "annotation")
    print(f"parsing GTF    : {gtf_file}")
    print("                 (annotation.get_gene_annotation from the shared "
          "framework; a full GENCODE GTF takes a few minutes)")
    ann = annotation.get_gene_annotation(gtf_file)

    ann = ann.copy()
    ann["start"] = ann["start"].astype(int)
    ann["end"] = ann["end"].astype(int)
    # + strand -> start is the TSS; - strand -> end is the TSS.
    ann["tss"] = np.where(ann["direction"] == "+", ann["start"], ann["end"])

    wanted = {_norm_chrom(c, chrom_style) for c in chroms}
    ann["chrom"] = [_norm_chrom(c, chrom_style) for c in ann["chr"]]
    before = len(ann)
    ann = ann[ann["chrom"].isin(wanted)]
    print(f"GTF genes      : {len(ann)} on the configured chromosomes "
          f"({before} after the framework's own chrX/Y/M drop)")
    return ann.set_index("geneid")


def _norm_chrom(c, style):
    s = str(c)
    s = s[3:] if s.lower().startswith("chr") else s
    return ("chr" + s) if style == "chr" else s


def resolve_gene(feature, feat_map, ann, by_nover, by_symbol):
    """
    Exact -> version-insensitive -> symbol, the same order stage 4 uses.
    Returns (geneid, reason) or (None, reason).
    """
    gid = feat_map.get(feature, (None, None))[0] if feat_map else None
    candidate = gid if gid is not None else feature

    if candidate in ann.index:
        return candidate, "exact"
    nover = str(candidate).split(".")[0]
    if nover in by_nover:
        return by_nover[nover], "version_insensitive"
    if str(candidate) in by_symbol:
        return by_symbol[str(candidate)], "symbol"
    # A mapped gene_id that misses can still match on the protein's own symbol.
    if gid is not None and feature in by_symbol:
        return by_symbol[feature], "symbol_of_feature"
    return None, "unmapped_in_gtf" if gid is not None else "no_mapping"


# ---------------------------------------------------------------------------
# sample labels -> genotype IDs
# ---------------------------------------------------------------------------

def load_sample_map(pwas_cfg, remap):
    sm = pwas_cfg.get("sample_map") or {}
    path = resolve_path(sm.get("file"), remap)
    if path is None:
        return None, True
    if not os.path.exists(path):
        die(f"PWAS$sample_map.file not found: {path}")
    pid = sm.get("protein_id_column", "ProteinSampleIDs")
    gid = sm.get("genotype_id_column", "GenotypeIDInVCF")
    tbl = pd.read_csv(path, dtype=str)
    for col in (pid, gid):
        if col not in tbl.columns:
            die(f"PWAS$sample_map.file has no '{col}' column; found: "
                + ", ".join(tbl.columns))
    tbl = tbl.dropna(subset=[pid, gid])
    return dict(zip(tbl[pid], tbl[gid])), bool(sm.get("drop_unmapped", True))


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--dry-run", action="store_true",
                    help="resolve and stat every input, then stop")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        die("invalid YAML: expected a top-level mapping in " + args.config)

    remap = cfg.get("PATH_REMAP") or {}
    qtl = cfg.get("QTL") or {}
    peer_cfg = cfg.get("PEER") or {}
    pwas_cfg = cfg.get("PWAS") or {}
    if not qtl:
        die("config has no QTL block: " + args.config)

    chroms = qtl.get("chromosomes") or cfg.get("CHROMS") or list(range(1, 23))
    # The framework's run_cis_qtl() masks phenotype positions with a hardcoded
    # f"chr{chrom_num}", so the BED is always chr-prefixed. No config switch.
    chrom_style = "chr"

    # Phenotype matrix: QTL$tensorqtl_input_file, else the stage-3 residuals.
    expr_file = resolve_path(qtl.get("tensorqtl_input_file")
                             or peer_cfg.get("residuals_file"), remap)
    bed_file = resolve_path(qtl.get("bed_file"), remap)
    if bed_file is None:
        die("no output BED: set QTL$bed_file")
    # tensorqtl_input_bed in the config duplicates tensorqtl_input_file; the BED
    # this stage WRITES is QTL$bed_file. Warn rather than ignore it silently.
    stray = qtl.get("tensorqtl_input_bed")
    if stray and not str(stray).endswith(".bed.gz"):
        print("WARNING        : QTL$tensorqtl_input_bed is not a .bed.gz and is not "
              "used;\n                 this stage writes QTL$bed_file. Delete the key.")
    if not bed_file.endswith(".bed.gz"):
        die(f"the BED path must end in .bed.gz (tensorQTL's read_phenotype_bed "
            f"keys on the extension): {bed_file}")

    gtf_file = resolve_path(cfg.get("gene_annot_file"), remap)
    framework_dir = resolve_path(
        qtl.get("framework_dir", "/data/l2_bioinfo1/liq17/LQ_frameworks/QTLS"), remap)

    print("config         : " + os.path.abspath(args.config))
    print("phenotype      : " + expr_file)
    print("GTF            : " + str(gtf_file))
    print("framework      : " + str(framework_dir))
    print("output BED     : " + bed_file)

    for label, path in (("phenotype matrix", expr_file), ("gene_annot_file", gtf_file)):
        if path is None:
            die(f"no {label} configured")
        if not os.path.exists(path):
            die(f"missing {label}: {path}")

    feat_map, map_mode = load_feature_gene_map(pwas_cfg, remap)
    samp_map, drop_unmapped = load_sample_map(pwas_cfg, remap)
    print(f"feature mapping: mode={map_mode}, {len(feat_map)} protein->gene entries")
    print(f"sample map     : {0 if samp_map is None else len(samp_map)} "
          f"protein->genotype entries (drop_unmapped={drop_unmapped})")

    if args.dry_run:
        print("\n--dry-run: inputs resolved and present; nothing written.")
        return

    # ---- phenotype matrix, oriented features x samples --------------------
    expr = read_table(expr_file)
    # Stage 3 writes features x samples. If the sample map recognises the index
    # instead of the columns, the matrix is transposed.
    if samp_map:
        keys = set(samp_map)
        if len(keys & set(map(str, expr.index))) > len(keys & set(map(str, expr.columns))):
            expr = expr.T
            print("orientation    : transposed (sample IDs were in the index)")
    if expr.index.duplicated().any():
        die("duplicated feature IDs in the phenotype matrix")
    n_na = int(expr.isna().sum().sum())
    print(f"matrix         : {expr.shape[0]} features x {expr.shape[1]} samples, "
          f"{n_na} missing ({100 * n_na / expr.size:.2f}%)")

    # ---- rename sample columns to genotype IDs ----------------------------
    if samp_map:
        mapped = [c for c in expr.columns if c in samp_map]
        missing = [c for c in expr.columns if c not in samp_map]
        if missing:
            print(f"  {len(missing)} sample(s) absent from the sample map"
                  + (": dropped" if drop_unmapped else ": KEPT under their protein label")
                  + f" (e.g. {missing[:3]})")
        if drop_unmapped:
            expr = expr[mapped]
        expr = expr.rename(columns={c: samp_map[c] for c in mapped})
        if expr.columns.duplicated().any():
            dup = expr.columns[expr.columns.duplicated()].unique().tolist()
            die("the sample map sends two protein samples to one genotype ID: "
                + ", ".join(map(str, dup[:5])))
        print(f"samples        : {expr.shape[1]} renamed to genotype IDs")

    # ---- NA policy --------------------------------------------------------
    # tensorQTL has no missing-value handling: a NaN phenotype row propagates
    # into every statistic for that feature. The default residual matrix is
    # complete-case so this is normally a no-op.
    na_policy = qtl.get("na_policy", "drop_features")
    n_na = int(expr.isna().sum().sum())
    if n_na:
        bad = expr.index[expr.isna().any(axis=1)]
        if na_policy == "fail":
            die(f"{len(bad)} feature(s) carry missing values and QTL$na_policy is "
                f"'fail'. tensorQTL cannot handle NaN. Point QTL$tensorqtl_input_file at "
                f"the complete-case residual matrix, or set na_policy: drop_features.")
        if na_policy != "drop_features":
            die("QTL$na_policy must be 'drop_features' or 'fail'")
        print(f"na_policy      : dropped {len(bad)} feature(s) with any missing value")
        expr = expr.drop(index=bad)

    # ---- resolve genes and TSS -------------------------------------------
    ann = build_tss_table(gtf_file, framework_dir, chroms, chrom_style)
    by_nover = {}
    for gid in ann.index:
        by_nover.setdefault(str(gid).split(".")[0], gid)
    by_symbol = {}
    for gid, name in zip(ann.index, ann["genename"]):
        if pd.notna(name):
            by_symbol.setdefault(str(name), gid)

    rows, audit = [], []
    reasons = {}
    for feature in expr.index:
        gid, why = resolve_gene(str(feature), feat_map, ann, by_nover, by_symbol)
        reasons[why] = reasons.get(why, 0) + 1
        if gid is None:
            audit.append((feature, None, None, None, None, why))
            continue
        rec = ann.loc[gid]
        if isinstance(rec, pd.DataFrame):
            rec = rec.iloc[0]
        tss = int(rec["tss"])
        rows.append((rec["chrom"], tss - 1, tss, feature, gid))
        audit.append((feature, gid, rec["genename"], rec["chrom"], tss, why))

    print("gene resolution: " + ", ".join(f"{k}={v}" for k, v in sorted(reasons.items())))
    if not rows:
        die("no protein resolved to a gene with a TSS; check PWAS$feature_mapping "
            "and gene_annot_file")

    pos = pd.DataFrame(rows, columns=["#chr", "start", "end", "phenotype_id", "gene_id"])
    bed = pos[["#chr", "start", "end", "phenotype_id"]].join(
        expr.loc[pos["phenotype_id"]].reset_index(drop=True))

    # ---- optional collapse to one row per gene ----------------------------
    id_mode = qtl.get("phenotype_id", "feature")
    if id_mode == "gene_id":
        n_before = len(bed)
        order = expr.notna().sum(axis=1).reindex(pos["phenotype_id"]).to_numpy()
        pos = pos.assign(_n=order).sort_values(["gene_id", "_n", "phenotype_id"],
                                               ascending=[True, False, True])
        keep = pos.drop_duplicates("gene_id")["phenotype_id"]
        bed = bed[bed["phenotype_id"].isin(set(keep))]
        bed["phenotype_id"] = bed["phenotype_id"].map(
            dict(zip(pos["phenotype_id"], pos["gene_id"])))
        print(f"phenotype_id   : gene_id -- collapsed {n_before} proteins to "
              f"{len(bed)} genes (most observed samples wins, ties by feature ID)")
    elif id_mode != "feature":
        die("QTL$phenotype_id must be 'feature' or 'gene_id'")
    else:
        print(f"phenotype_id   : feature -- {len(bed)} protein rows kept as-is "
              "(a gene with two proteins keeps both)")

    bed = bed.sort_values(["#chr", "start", "end"])
    if bed["phenotype_id"].duplicated().any():
        dup = bed["phenotype_id"][bed["phenotype_id"].duplicated()].unique()
        die("duplicated phenotype_id in the BED: " + ", ".join(map(str, dup[:5])))

    # ---- write ------------------------------------------------------------
    os.makedirs(os.path.dirname(bed_file), exist_ok=True)
    plain = bed_file[: -len(".gz")]
    bed.to_csv(plain, sep="\t", index=False, na_rep="NA")

    how = compress_bed(plain, bed_file)
    print(f"  wrote {bed_file}  ({how})")
    if how == "gzip":
        print("  NOTE: plain gzip is fine for tensorQTL (read_phenotype_bed goes "
              "through pandas)\n        but cannot be tabix-indexed.")
    elif shutil.which("tabix"):
        try:
            subprocess.run([shutil.which("tabix"), "-p", "bed", "-f", bed_file],
                           check=True)
            print("  wrote " + bed_file + ".tbi")
        except (subprocess.CalledProcessError, OSError) as exc:
            print(f"  NOTE: tabix failed ({exc}); no .tbi written. tensorQTL does "
                  "not need one.")

    audit_file = bed_file[: -len(".bed.gz")] + ".bed_feature_map.tsv"
    pd.DataFrame(audit, columns=["feature", "gene_id", "gene_name", "chrom",
                                 "tss_1based", "resolution"]).to_csv(
        audit_file, sep="\t", index=False)
    print("  wrote " + audit_file)

    print(f"\nBED            : {len(bed)} phenotypes x {bed.shape[1] - 4} samples")
    print("done.")


if __name__ == "__main__":
    main()
