#!/usr/bin/env python
"""
9a_check_variant_ids.py -- report the variant-ID style of the pQTL genotype and
of any tensorQTL output, so the two can be compared before a join.

WHY: tensorqtl.pgen.PgenReader indexes genotypes by the .pvar ID column, the
framework's load_genotype_chr() passes that through untouched, and stage 9
writes it straight into the parquet. So whatever string sits in the .pvar ID
field IS the parquet's variant_id -- no normalisation happens anywhere in the
pipeline. The same ID also lands in the .traw SNP column that stage 4 (PWAS)
reads, which is why the two branches agree only if the pgen and the .traw were
exported from the same set.

Usage
  python 9a_check_variant_ids.py --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml
  python 9a_check_variant_ids.py --config $CFG --chroms 1 2 22
  python 9a_check_variant_ids.py --config $CFG --parquet <cis_qtl output>.parquet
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
    ap.add_argument("--chroms", nargs="*", default=None,
                    help="chromosomes to sample (default: the first in CHROMS)")
    ap.add_argument("--limit", type=int, default=200000,
                    help="IDs to read per .pvar (0 = all)")
    ap.add_argument("--parquet", default=None,
                    help="also classify variant_id in this tensorQTL output")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    remap = cfg.get("PATH_REMAP") or {}
    geno = cfg.get("GENOTYPE") or {}
    prefix_tpl = resolve_path(geno.get("plink_prefix"), remap)
    if not prefix_tpl:
        sys.exit("ERROR: GENOTYPE$plink_prefix is not set in " + args.config)
    if prefix_tpl.endswith(".traw"):
        print("NOTE: GENOTYPE$plink_prefix ends in .traw -- that is stage 4's input, "
              "not a pgen set. Stage 9 rejects it; the ID check below reads the .traw "
              "SNP column instead.")

    chroms = args.chroms or [str((cfg.get("CHROMS") or [1])[0])]
    overall = Counter()

    for c in chroms:
        path = prefix_tpl.format(chrom=c)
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
        wanted = "rs;chr_pos_ref_alt"
        n_wanted = overall.get(wanted, 0)
        total = sum(overall.values())
        print(f"genotype IDs matching {wanted}: {n_wanted:,} / {total:,}")
        if n_wanted != total:
            print("Other styles are present. The parquet variant_id will carry the .pvar "
                  "ID VERBATIM -- PgenReader indexes on it and nothing in qtls.py or "
                  "9_qtl_map.py rewrites it. To change the form, rewrite the IDs on the "
                  "pgen itself (plink2 --set-all-var-ids / --update-name) and re-export; "
                  "do it for the .traw too so the PWAS and pQTL branches stay joinable.")


if __name__ == "__main__":
    main()
