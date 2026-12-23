#!/usr/bin/env python
"""Compare PLINK variant ID formats with an optional tensorQTL parquet file.

From src: python diag/check_variant_ids.py --config config/config_crc_protein_gtex.yaml --chroms 22
Choose --source pwas to inspect the model training .traw files.
"""

import argparse
import gzip
import os
import re
import sys
from collections import Counter

import yaml

# Patterns in the order they are tested; first match wins.
PATTERNS = [
    ("rs;chr_pos_ref_alt", re.compile(r"^rs\d+;chr[0-9XYM]+_\d+_[ACGTN<>a-z]+_[ACGTN<>a-z]+$")),
    ("rs;chr:pos:ref:alt", re.compile(r"^rs\d+;chr[0-9XYM]+:\d+:[ACGTN<>a-z]+:[ACGTN<>a-z]+$")),
    ("rs;other",           re.compile(r"^rs\d+;")),
    (".;chr_pos_ref_alt",  re.compile(r"^\.;")),
    ("bare rsID",          re.compile(r"^rs\d+$")),
    ("chr_pos_ref_alt",    re.compile(r"^chr[0-9XYM]+_\d+_")),
    ("chr:pos:ref:alt",    re.compile(r"^(chr)?[0-9XYM]+:\d+:")),
]


def classify(v):
    for name, rx in PATTERNS:
        if rx.match(v):
            return name
    return "other"


def resolve_path(path, remap):
    if not path or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def open_pvar(prefix):
    """.pvar, or .pvar.zst when plink2 wrote it compressed."""
    for cand, opener in ((prefix + ".pvar", open), (prefix + ".pvar.gz", gzip.open)):
        if os.path.exists(cand):
            return cand, opener
    if os.path.exists(prefix + ".pvar.zst"):
        return prefix + ".pvar.zst", None     # needs zstd; reported, not read
    return None, None


def summarise(ids, label, n_show=3):
    counts = Counter(classify(v) for v in ids)
    total = sum(counts.values())
    print(f"\n{label}: {total:,} IDs")
    for style, n in counts.most_common():
        print(f"   {style:22} {n:>12,}  ({100 * n / total:5.1f}%)")
    print("   examples: " + ", ".join(ids[:n_show]))
    return counts


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--source", choices=("pqtl", "pwas"), default="pqtl")
    ap.add_argument("--chroms", nargs="*", default=None,
                    help="chromosomes to sample (default: the first in CHROMS)")
    ap.add_argument("--limit", type=int, default=200000,
                    help="IDs to read per .pvar (0 = all)")
    ap.add_argument("--parquet", default=None,
                    help="also classify variant_id in this tensorQTL output")
    args = ap.parse_args(argv)

    with open(args.config, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    fallback = cfg.get("GENOTYPE", {}).get("plink_prefix")
    if args.source == "pqtl":
        pqtl = cfg.get("PQTL", {})
        template = pqtl.get("MAPPING", pqtl.get("QTL", {})).get("genotype_perchr")
    else:
        template = cfg.get("PWAS", {}).get("genotype", {}).get("traw_template")
    prefix_tpl = resolve_path(template or fallback, cfg.get("PATH_REMAP") or {})
    if not prefix_tpl:
        sys.exit("Missing genotype path in " + args.config)

    chroms = args.chroms or [str((cfg.get("CHROMS") or [1])[0])]
    overall = Counter()

    for c in chroms:
        path = prefix_tpl.replace("{chrom}", str(c))
        if path.endswith(".traw"):
            if not os.path.exists(path):
                print(f"\nchr{c}: MISSING {path}")
                continue
            ids = []
            with open(path) as fh:
                fh.readline()
                for line in fh:
                    ids.append(line.split("\t", 2)[1])
                    if args.limit and len(ids) >= args.limit:
                        break
            overall += summarise(ids, f"chr{c} .traw SNP column ({os.path.basename(path)})")
            continue

        pvar, opener = open_pvar(path)
        if pvar is None:
            print(f"\nchr{c}: no .pvar/.pvar.gz/.pvar.zst beside {path}")
            continue
        if opener is None:
            print(f"\nchr{c}: {pvar} is zstd-compressed; check it with "
                  f"`zstdcat {pvar} | grep -v '^#' | head -3`")
            continue
        ids = []
        id_col = 2                     # plink2 .pvar: CHROM POS ID REF ALT
        with opener(pvar, "rt") as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                f = line.rstrip("\n").split("\t")
                if line.startswith("#"):          # the #CHROM header names the columns
                    if "ID" in f:
                        id_col = f.index("ID")
                    continue
                if len(f) <= id_col:
                    continue
                ids.append(f[id_col])
                if args.limit and len(ids) >= args.limit:
                    break
        overall += summarise(ids, f"chr{c} .pvar ID column ({os.path.basename(pvar)})")

    if args.parquet:
        try:
            import pandas as pd
            d = pd.read_parquet(args.parquet)
        except Exception as e:
            sys.exit(f"ERROR: could not read {args.parquet}: {e}")
        col = "variant_id" if "variant_id" in d.columns else None
        if col is None:
            sys.exit(f"ERROR: {args.parquet} has no variant_id column; found "
                     + ", ".join(map(str, d.columns)))
        summarise(d[col].astype(str).tolist(), f"parquet variant_id ({os.path.basename(args.parquet)})")

    if overall:
        print("\n" + "=" * 60)
        print(f"Total {args.source} IDs inspected: {sum(overall.values()):,}")
    else:
        sys.exit("No genotype variant IDs read. Check the paths and compression format.")

if __name__ == "__main__":
    main()
