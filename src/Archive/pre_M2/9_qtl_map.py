#!/usr/bin/env python3
"""
9_qtl_map.py -- cis- and trans-pQTL mapping (tensorQTL), driven by the cohort config.

Stage 9 of the CRC proteins pipeline. Phenotype = the stage-8 BED, built from
the stage-3 residual matrix; genotype = the cohort's PLINK2 pgen set.

This is a WRAPPER. The tensorQTL calls for nominal cis and for trans live in
the shared framework and are reused unchanged:

    /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/qtls.py
        run_cis_qtl()      <- --mode cis_nominal
        run_trans_qtl()    <- --mode trans
        load_genotype_chr()  (reused by the permutation pass below)

Nothing in LQ_frameworks/QTLS is modified. This file only
  * translates the YAML config into the two dicts those functions expect,
  * adds the cis PERMUTATION pass, which the framework has no entry point for,
  * checks inputs up front (--dry-run) so a 22-chromosome job does not fail an
    hour in on a missing .pvar.

Covariates: deliberately NOT passed
-----------------------------------
The phenotype is already a residual -- stage 3 regressed out the known
covariates AND the PEER factors per protein. Passing the same design to
tensorQTL would correct for it twice, shrinking effects and inflating
residual df. `run_cis_qtl()` / `run_trans_qtl()` in the framework load
`covariates_file` and then never pass it to tensorQTL, which is the correct
behaviour for a residual phenotype but is silent about it, so this wrapper
says so in the log. The permutation pass here follows the same rule.

Set `QTL$tensorqtl_covariates_file` only if `QTL$tensorqtl_input_file` is a
NON-residual matrix; then run with --covariates to pass it through to the
permutation pass. The framework's nominal/trans runners will still ignore it
-- that would need a change inside qtls.py, which this pipeline does not make.

Config keys read (QTL block; nothing else)
-----------------------------------------
    bed_file                   phenotype BED written by stage 8
    output_dir                 where the parquet results go
    genotype_perchr            per-chromosome pgen set, {chrom} placeholder
                               -- cis (nominal + permutation), per-chrom trans
    genotype_22chrs            merged chr1-22 pgen set (optional) -- trans
    tensorqtl_covariates_file  provenance only, unless --covariates
    prefix                     output file stem (default: COHORT)
    chromosomes                default: top-level CHROMS, else 1-22
    cis: {cis_window, nperm, maf_threshold, seed, fdr}
    trans: {load_mode, pval_threshold, maf_threshold, batch_size, cis_window}
    framework_dir              default: /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS

Both genotype keys may be given as the .pvar path (as the config does); the
suffix is stripped to the prefix PgenReader expects. load_mode defaults to
'merged' when genotype_22chrs is set, else 'per_chrom'.

Usage
  CFG=../01_VUMC_colon_protein/config/config_crc_protein_vumc2.yaml

  python 9_qtl_map.py --config $CFG --mode cis_nominal     [--chrom 1]
  python 9_qtl_map.py --config $CFG --mode cis_permutation
  python 9_qtl_map.py --config $CFG --mode trans           [--chrom 1]
  python 9_qtl_map.py --config $CFG --mode all
  python 9_qtl_map.py --config $CFG --mode all --dry-run
"""

import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd
import yaml


MODES = ("cis_nominal", "cis_permutation", "cis", "trans", "all")


def resolve_path(path, remap):
    """Rewrite a config path through PATH_REMAP, longest matching prefix first."""
    if path is None or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def die(msg):
    sys.exit("ERROR: " + msg)


def pgen_files(prefix):
    """The three files tensorqtl.pgen.PgenReader needs (.pvar may be zstd)."""
    pvar = prefix + ".pvar"
    if not os.path.exists(pvar) and os.path.exists(pvar + ".zst"):
        pvar = pvar + ".zst"
    return [prefix + ".pgen", pvar, prefix + ".psam"]


def first_data_chrom(path, is_bed=False):
    """First data row's chromosome label, or None if it cannot be read."""
    try:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            for line in fh:
                if line.startswith("#") or (is_bed and line.startswith("#chr")):
                    continue
                field = line.split("\t", 1)[0].strip()
                if field:
                    return field
    except (OSError, EOFError, UnicodeDecodeError):
        return None
    return None


def check_chrom_labels(bed_file, prefixes, chrom):
    """
    The BED's 'chr' column and the .pvar's #CHROM field are matched by STRING
    equality inside tensorQTL (genotypeio.InputGeneratorCis intersects them;
    trans._in_cis compares them). 'chr1' vs '1' therefore means: cis raises
    "No phenotypes remain after filters", and trans silently keeps every cis
    pair because filter_cis never matches a chromosome. One row of each file
    settles it, so check before anything expensive runs.
    """
    bed_label = first_data_chrom(bed_file, is_bed=True)
    if bed_label is None:
        return
    bed_chr = bed_label.startswith("chr")
    for prefix in prefixes:
        pvar = pgen_files(prefix.format(chrom=chrom) if "{chrom}" in prefix
                          else prefix)[1]
        label = first_data_chrom(pvar)
        if label is None:
            print(f"chrom labels   : {os.path.basename(pvar)} unreadable "
                  "(.zst?) - not checked")
            continue
        if label.startswith("chr") != bed_chr:
            die("chromosome labels disagree between the phenotype BED and the "
                "genotype:\n"
                f"       BED  : '{bed_label}'  ({bed_file})\n"
                f"       pvar : '{label}'  ({pvar})\n"
                "       tensorQTL matches these as strings, so cis mapping would "
                "abort with\n"
                "       'No phenotypes remain after filters' and trans would keep "
                "cis pairs\n"
                "       silently. The .pgen holds no chromosome names, so fix the "
                ".pvar:\n"
                "         sed -i.bak '/^#/!{/^chr/!s/^/chr/}' <prefix>.pvar")
        print(f"chrom labels   : BED '{bed_label}' / pvar '{label}'  (match)")


def patch_filter_cis(trans):
    """
    qtls.run_trans_qtl hands tensorqtl.trans.filter_cis a
    phenotype_pos_df.T.to_dict(), which current tensorQTL does itself -- it
    wants the DataFrame and fails with "'dict' object has no attribute 'T'"
    AFTER map_trans has finished, discarding the whole run. Accept either form
    here so the shared framework stays unmodified.
    """
    original = trans.filter_cis
    if getattr(original, "_accepts_dict", False):
        return

    def filter_cis(pairs_df, phenotype_pos_df, variant_df, window=5000000):
        if isinstance(phenotype_pos_df, dict):
            phenotype_pos_df = pd.DataFrame.from_dict(phenotype_pos_df,
                                                      orient="index")
        return original(pairs_df, phenotype_pos_df, variant_df, window=window)

    filter_cis._accepts_dict = True
    trans.filter_cis = filter_cis


def bh_fdr(pvals):
    """
    Benjamini-Hochberg q-values; returns (values, which implementation).

    statsmodels is the standard routine, but this runs inside the handler for a
    failed tensorqtl.calculate_qvalues -- a missing optional dependency there
    would discard a finished permutation pass, so the same formula is also
    available in numpy.
    """
    try:
        from statsmodels.stats.multitest import multipletests
        return multipletests(pvals, method="fdr_bh")[1], "statsmodels"
    except ImportError:
        p = np.asarray(pvals, dtype=float)
        n = p.size
        order = np.argsort(p)
        ranked = p[order] * n / np.arange(1, n + 1)
        q = np.minimum.accumulate(ranked[::-1])[::-1]
        out = np.empty(n, dtype=float)
        out[order] = np.minimum(q, 1.0)
        return out, "numpy"


def pgen_prefix(path):
    """Config names a .pvar (or .pgen/.psam); PgenReader wants the bare prefix."""
    if path is None:
        return None
    for ext in (".pvar", ".pgen", ".psam"):
        if path.endswith(ext):
            return path[: -len(ext)]
    return path


def check_genotype(template, chroms):
    """Report any chromosome whose pgen set is incomplete. Returns missing list."""
    missing = []
    for c in chroms:
        prefix = template.format(chrom=c)
        for f in pgen_files(prefix):
            if not os.path.exists(f):
                missing.append(f)
    return missing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--mode", default="all", choices=MODES,
                    help="cis = cis_nominal + cis_permutation; all = cis + trans")
    ap.add_argument("--chrom", type=int, default=None,
                    help="restrict to one chromosome (cis_nominal, trans)")
    ap.add_argument("--covariates", action="store_true",
                    help="pass QTL$tensorqtl_covariates_file to the permutation pass; only "
                         "correct for a NON-residual phenotype (see module docstring)")
    ap.add_argument("--dry-run", action="store_true",
                    help="resolve and stat every input, then stop")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        die("invalid YAML: expected a top-level mapping in " + args.config)

    remap = cfg.get("PATH_REMAP") or {}
    qtl = cfg.get("QTL") or {}
    if not qtl:
        die("config has no QTL block: " + args.config)

    chroms = qtl.get("chromosomes") or cfg.get("CHROMS") or list(range(1, 23))
    if args.chrom is not None:
        if args.chrom not in chroms:
            die(f"--chrom {args.chrom} is not in the configured chromosomes {chroms}")
        chroms = [args.chrom]

    prefix = qtl.get("prefix") or cfg.get("COHORT") or "qtl"
    bed_file = resolve_path(qtl.get("bed_file"), remap)
    output_dir = resolve_path(qtl.get("output_dir"), remap)
    cov_file = resolve_path(qtl.get("tensorqtl_covariates_file"), remap)

    # Genotype. The config names the .pvar of each set; tensorqtl.pgen.PgenReader
    # wants the PREFIX, so the extension is stripped here rather than asking the
    # config to carry the same path twice.
    #   genotype_perchr  one pgen set per chromosome, {chrom} placeholder  -> cis
    #   genotype_22chrs  one merged chr1-22 set (optional)                 -> trans
    perchr = pgen_prefix(resolve_path(qtl.get("genotype_perchr"), remap))
    merged = pgen_prefix(resolve_path(qtl.get("genotype_22chrs"), remap))

    if bed_file is None:
        die("no phenotype BED: set QTL$bed_file (run 8_qtl_phenotype_bed.py first)")
    if output_dir is None:
        die("no output directory: set QTL$output_dir")
    if perchr is None:
        die("no genotype: set QTL$genotype_perchr (the per-chromosome pgen set)")
    if "{chrom}" not in perchr:
        die("QTL$genotype_perchr must contain a {chrom} placeholder: " + perchr)

    # trans source: the merged set when there is one. Validated here so --dry-run
    # catches a bad value before the framework is imported.
    load_mode = (qtl.get("trans") or {}).get("load_mode") or ("merged" if merged
                                                              else "per_chrom")
    if load_mode not in ("merged", "all", "per_chrom"):
        die("QTL$trans.load_mode must be 'merged', 'all' or 'per_chrom'")
    if load_mode == "merged" and not merged:
        die("QTL$trans.load_mode is 'merged' but QTL$genotype_22chrs is not set")

    framework_dir = resolve_path(
        qtl.get("framework_dir", "/data/l2_bioinfo1/liq17/LQ_frameworks/QTLS"), remap)
    if not os.path.isdir(framework_dir):
        die(f"QTL$framework_dir does not exist: {framework_dir}")

    print("config         : " + os.path.abspath(args.config))
    print("mode           : " + args.mode)
    print("framework      : " + framework_dir + "  (imported unchanged)")
    print("phenotype BED  : " + bed_file)
    print("genotype/chrom : " + perchr + "  (.pgen/.pvar/.psam)")
    print("genotype/merged: " + (merged + "  (chr1-22 in one set)" if merged
                                 else "none -- trans loads per chromosome"))
    print("output_dir     : " + output_dir)
    print("prefix         : " + prefix)
    print("chromosomes    : " + ", ".join(map(str, chroms)))
    if cov_file and not args.covariates:
        print("covariates     : " + cov_file)
        print("                 NOT passed to tensorQTL - the phenotype is a stage-3 "
              "residual, so\n                 the covariates and PEER factors are "
              "already regressed out. Pass\n                 --covariates only for a "
              "non-residual phenotype.")
    elif args.covariates:
        if cov_file is None:
            die("--covariates given but QTL$tensorqtl_covariates_file is not set")
        print("covariates     : " + cov_file + "  (PASSED to the permutation pass)")
    else:
        print("covariates     : none (residual phenotype)")

    # ---- input checks -----------------------------------------------------
    if not os.path.exists(bed_file):
        die(f"phenotype BED not found: {bed_file}\n"
            "       Build it first:  python 8_qtl_phenotype_bed.py --config <cfg>")
    missing = check_genotype(perchr, chroms)
    if merged:
        missing += check_genotype(merged, [chroms[0]])
    if missing:
        die(f"{len(missing)} genotype file(s) missing, e.g.:\n       "
            + "\n       ".join(missing[:6]))
    print(f"genotype check : pgen/pvar/psam present for all {len(chroms)} chromosome(s)"
          + (" and for the merged set" if merged else ""))
    check_chrom_labels(bed_file, [p for p in (perchr, merged) if p], chroms[0])

    if args.dry_run:
        print("\n--dry-run: inputs resolved and present; nothing computed.")
        return

    os.makedirs(output_dir, exist_ok=True)

    # ---- import the shared framework -------------------------------------
    if framework_dir not in sys.path:
        sys.path.insert(0, framework_dir)
    try:
        import qtls
    except ImportError as exc:
        die(f"cannot import qtls from {framework_dir}: {exc}\n"
            f"       interpreter: {sys.executable}\n"
            "       tensorqtl and torch must be importable in THIS interpreter. A\n"
            "       package that `pip list` shows but this import cannot see means\n"
            "       python is not the one belonging to the active environment --\n"
            "       check `which -a python`, or call the env's python by full path.")

    patch_filter_cis(sys.modules["tensorqtl"].trans)

    # The dicts qtls.run_cis_qtl / run_trans_qtl expect.
    phenotype_cfg = {
        "bed_file": bed_file,
        "output_dir": output_dir,
        # Loaded by the framework and then not passed to tensorQTL; see docstring.
        "covariates_file": cov_file,
        "impute_median": bool(qtl.get("impute_median", False)),
    }
    genotype_cfg = {"plink_prefix": perchr}

    cis_cfg = qtl.get("cis") or {}
    trans_cfg = qtl.get("trans") or {}

    run_cis_nom = args.mode in ("cis_nominal", "cis", "all")
    run_cis_perm = args.mode in ("cis_permutation", "cis", "all")
    run_trans = args.mode in ("trans", "all")

    if run_cis_nom:
        print("\n" + "=" * 80)
        print("cis nominal -- qtls.run_cis_qtl (shared framework)")
        print("=" * 80)
        qtls.run_cis_qtl(prefix, phenotype_cfg, genotype_cfg, chroms)
        print(f"  -> {output_dir}/{prefix}.cis_qtl_pairs.<chr>.parquet")

    if run_cis_perm:
        print("\n" + "=" * 80)
        print("cis permutation -- tensorqtl.cis.map_cis (this wrapper)")
        print("=" * 80)
        run_cis_permutation(qtls, prefix, bed_file, perchr, output_dir,
                            chroms, cis_cfg,
                            cov_file if args.covariates else None,
                            impute_median=phenotype_cfg["impute_median"])

    if run_trans:
        print("\n" + "=" * 80)
        print("trans -- qtls.run_trans_qtl (shared framework)")
        print("=" * 80)
        kwargs = dict(
            pval_threshold=float(trans_cfg.get("pval_threshold", 1)),  # p=1 to keep all variants
            maf_threshold=float(trans_cfg.get("maf_threshold", 0.05)),
            batch_size=int(trans_cfg.get("batch_size", 20000)),
            cis_window=int(trans_cfg.get("cis_window", 5_000_000)),
        )
        print("  pval_threshold=%(pval_threshold)g  maf_threshold=%(maf_threshold)g  "
              "batch_size=%(batch_size)d  cis_window=%(cis_window)d" % kwargs)
        if load_mode == "merged":
            print("  load_mode: merged -- the chr1-22 pgen set is loaded once and all\n"
                  "  phenotypes are mapped against it in a single genome-wide call.")
            qtls.run_trans_qtl(prefix, phenotype_cfg, {"plink_prefix": merged},
                               [chroms[0]], **kwargs)
        elif load_mode == "all":
            print("  load_mode: all -- every chromosome concatenated into one matrix "
                  "before mapping.\n  Peak memory is the whole genotype matrix; use a "
                  "high-memory node.")
            qtls.run_trans_qtl(prefix, phenotype_cfg, genotype_cfg, chroms, **kwargs)
        else:
            print("  load_mode: per_chrom -- one chromosome of variants at a time,\n"
                  "  each mapped against ALL phenotypes genome-wide.")
            for c in chroms:
                print(f"\n--- trans, variants on chr{c} " + "-" * 40)
                qtls.run_trans_qtl(prefix, phenotype_cfg, genotype_cfg, [c], **kwargs)
        print(f"  -> {output_dir}/{prefix}.trans_qtl_pairs.<chr>.parquet")

    print("\ndone.")


def run_cis_permutation(qtls, prefix, bed_file, plink_prefix, output_dir,
                        chroms, cis_cfg, cov_file, impute_median=False):
    """
    Beta-approximated permutation pass: one row per protein, then a SINGLE
    q-value calibration across all chromosomes.

    The framework has no permutation entry point, so tensorqtl.cis.map_cis is
    called here. Genotype loading reuses qtls.load_genotype_chr so the two cis
    passes cannot read the genotypes differently.
    """
    import tensorqtl
    from tensorqtl import cis

    phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(bed_file)
    print(f"phenotypes     : {phenotype_df.shape[0]} x {phenotype_df.shape[1]} samples")

    # tensorQTL has no missing-phenotype handling: center_normalize() takes a
    # plain mean, so one NaN makes a whole phenotype NaN and map_cis then
    # raises "All correlations resulted in NaN". The framework's nominal and
    # trans runners median-impute when QTL$impute_median is set; do the same
    # here so the three passes see the same matrix.
    n_na = int(phenotype_df.isna().sum().sum())
    if n_na:
        if impute_median:
            phenotype_df = phenotype_df.apply(lambda row: row.fillna(row.median()),
                                              axis=1)
            print(f"               : median-imputed {n_na} missing value(s) "
                  "(QTL$impute_median)")
        else:
            bad = int(phenotype_df.isna().any(axis=1).sum())
            die(f"the BED carries {n_na} missing value(s) in {bad} phenotype(s).\n"
                "       tensorqtl.cis.map_cis cannot handle NaN. Rebuild the BED with\n"
                "       stage 8 (na_policy: drop_features) or set QTL$impute_median: true.")

    covariates_df = None
    if cov_file is not None:
        covariates_df = pd.read_csv(cov_file, sep="\t", index_col=0)
        # The pipeline writes the design as terms x samples; tensorQTL wants
        # samples x terms. Settle it by overlap rather than assuming.
        if len(set(covariates_df.columns) & set(phenotype_df.columns)) > \
           len(set(covariates_df.index) & set(phenotype_df.columns)):
            covariates_df = covariates_df.T
        print(f"covariates     : {covariates_df.shape[1]} terms x "
              f"{covariates_df.shape[0]} samples")

    window = int(cis_cfg.get("cis_window", 1_000_000))
    nperm = int(cis_cfg.get("nperm", 10000))
    seed = cis_cfg.get("seed")
    maf_threshold = float(cis_cfg.get("maf_threshold", 0.0))
    fdr = float(cis_cfg.get("fdr", 0.05))
    print(f"  window={window}  nperm={nperm}  maf_threshold={maf_threshold}  "
          f"seed={seed}  fdr={fdr}")

    chrom_col = "chr" if "chr" in phenotype_pos_df.columns else phenotype_pos_df.columns[0]
    frames = []
    for c in chroms:
        chrom = f"chr{c}"
        mask = phenotype_pos_df[chrom_col] == chrom
        if mask.sum() == 0:
            print(f"chr{c}: no phenotype. Skip.")
            continue
        genotype_df, variant_df = qtls.load_genotype_chr(plink_prefix, c)
        common = genotype_df.columns.intersection(phenotype_df.columns)
        if len(common) == 0:
            die("no overlapping samples between genotype and phenotype. The BED "
                "columns must be genotype IDs - stage 8 applies PWAS$sample_map "
                "for exactly this reason.")
        kw = {}
        if seed is not None:
            kw["seed"] = int(seed)
        if covariates_df is not None:
            kw["covariates_df"] = covariates_df.loc[list(common)]
        res = cis.map_cis(
            genotype_df[common],
            variant_df,
            phenotype_df.loc[mask, common],
            phenotype_pos_df[mask],
            window=window,
            nperm=nperm,
            maf_threshold=maf_threshold,
            beta_approx=True,
            **kw,
        )
        print(f"chr{c}: {len(res)} phenotypes tested")
        frames.append(res)

    if not frames:
        die("no chromosome produced a permutation result")
    res_df = pd.concat(frames)

    # q-values once, over every protein on every chromosome. Calibrating per
    # chromosome would give 22 incomparable FDR thresholds.
    qcol, how = "qval", "tensorqtl.calculate_qvalues"
    try:
        tensorqtl.calculate_qvalues(res_df, fdr=fdr)
    except Exception as exc:  # qvalue/rpy2 not installed, or API drift
        pcol = "pval_beta" if "pval_beta" in res_df.columns else "pval_perm"
        res_df["pval_beta_bh"], impl = bh_fdr(res_df[pcol])
        qcol, how = "pval_beta_bh", f"Benjamini-Hochberg on {pcol} ({impl})"
        print(f"  NOTE: tensorqtl.calculate_qvalues unavailable ({type(exc).__name__}: "
              f"{exc}).\n        Fell back to {how}; the column is named "
              f"'{qcol}', not 'qval'.")
    print(f"  FDR            : {how}")

    out = os.path.join(output_dir, f"{prefix}.cis_qtl.txt.gz")
    res_df.to_csv(out, sep="\t", float_format="%.6g")
    n_sig = int((res_df[qcol] <= fdr).sum()) if qcol in res_df.columns else -1
    print(f"  wrote {out}  ({len(res_df)} proteins, {n_sig} with {qcol} <= {fdr})")


if __name__ == "__main__":
    main()
