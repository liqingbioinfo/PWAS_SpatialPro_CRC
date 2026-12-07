#!/usr/bin/env python3
"""
1b_prepare_gtex.py -- stage 1 for the GTEx colon protein cohort.

Stage 1 has two cohort variants:
  1_preprocess_protein.R  VUMC: raw intensities -> median-norm -> log2
  1b_prepare_gtex.py      GTEx: the matrix is ALREADY normalised, so it is only
                          reshaped and subset - never renormalised

pQTL_Input.Colon_*.protein_normalized.tsv is already normalised upstream by
eGTEx - per-feature standardised and clipped at +/-2.624976. It is NOT a
rank-based inverse normal transform (verified: 0 of 400 rows match
qnorm(i/(n+1)), and ~3,800 cells sit at each bound). Re-running stage 1's
median-normalisation and log2 on it would be wrong, which is why this script
exists; no inverse normal transform is applied here either.

What it does:
  1. drop the BED annotation columns (gene_name, gene_id, chr, start, end)
  2. trim specimen IDs to donor IDs: GTEX-17KNJ-1826-SM-DMJ5X -> GTEX-17KNJ
  3. subset the columns to the cohort donor list from phase A
  4. write the FULL matrix (NAs intact)   -> kept for reference only
     and the COMPLETE-CASE matrix         -> stage 2 PEER + stage 3 response

Outputs are proteins x samples with the feature id in column 1. A transposed
copy (samples as rows) is written only when the optional key
PREPROCESS$output_complete_transposed_file is set; nothing downstream consumes
it, because 2_peer_factors.py reads peer_input_file and works out the
orientation from the sample IDs itself. Neither saved config sets the key, so
by default no transposed copy is produced.

Usage
  python 1b_prepare_gtex.py --config ../02_GTEx_N100/config/config_crc_protein_gtex.yaml
                            [--dry-run]
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import yaml


def resolve_path(path, remap):
    """Rewrite a config path through PATH_REMAP, longest matching prefix first."""
    if path is None or not remap:
        return path
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def int_rows_nan_safe(df):
    """Rank-based INT per row over observed cells only; NA stays NA."""
    from scipy.stats import norm
    # to_numpy() may hand back a READ-ONLY view under pandas copy-on-write
    # (fine on some versions, ValueError: assignment destination is read-only
    # on others), so take an explicit writable copy and rebuild the frame.
    vals = df.to_numpy(dtype=float, copy=True)
    for i in range(vals.shape[0]):
        row = vals[i]
        ok = ~np.isnan(row)
        n = int(ok.sum())
        if n == 0:
            continue
        ranks = pd.Series(row[ok]).rank(method="average").to_numpy()
        row[ok] = norm.ppf(ranks / (n + 1))
    return pd.DataFrame(vals, index=df.index, columns=df.columns)


def build_cohort(cfg, remap):
    """Phase A: define the analysis cohort and write its covariates table.

    Returns (subject_list_file, covariates_file) as resolved paths.
    """
    co = cfg.get("COHORT_BUILD") or {}
    pp = cfg.get("PREPROCESS") or {}
    if not co:
        sys.exit("ERROR: --build-cohort needs a COHORT_BUILD block in the config")

    paths = {k: resolve_path(co.get(k), remap) for k in
             ["subject_phenotypes_file", "genotype_pcs_file",
              "dbgap_subject_phenotypes_file", "genotype_header_file",
              "covariates_all_file", "subject_list_file"]}
    protein_file = resolve_path(co.get("protein_file") or pp.get("input_file"), remap)
    cov_out = resolve_path(co.get("covariates_file") or pp.get("covariates_file")
                           or cfg.get("COVARIATES"), remap)

    required = ["subject_phenotypes_file", "genotype_pcs_file",
                "dbgap_subject_phenotypes_file", "genotype_header_file"]
    for k in required:
        if paths[k] is None:
            sys.exit(f"ERROR: config has no COHORT_BUILD${k}")
        if not os.path.exists(paths[k]):
            sys.exit(f"ERROR: missing input ({k}): {paths[k]}")
    if protein_file is None or not os.path.exists(protein_file):
        sys.exit(f"ERROR: missing COHORT_BUILD$protein_file: {protein_file}")
    if cov_out is None:
        sys.exit("ERROR: config has no COHORT_BUILD$covariates_file")

    print("-- phase A: cohort and covariates --")

    # covariates: SEX/AGE joined to genotype PCs
    age_sex = pd.read_csv(paths["subject_phenotypes_file"], sep="\t")
    pcs = pd.read_csv(paths["genotype_pcs_file"], sep="\t").rename(columns={"#IID": "SUBJID"})
    pc_cols = co.get("pc_columns", ["PC1", "PC2", "PC3", "PC4", "PC5"])
    for df, cols, name in [(age_sex, ["SUBJID", "SEX", "AGE"], "subject_phenotypes_file"),
                           (pcs, ["SUBJID"] + pc_cols, "genotype_pcs_file")]:
        missing = [c for c in cols if c not in df.columns]
        if missing:
            sys.exit(f"ERROR: {name} lacks column(s): {', '.join(missing)}")
    cov_all = pd.merge(age_sex[["SUBJID", "SEX", "AGE"]],
                       pcs[["SUBJID"] + pc_cols], on="SUBJID", how="inner")
    print(f"  covariates  : {cov_all.shape[0]} donors with SEX/AGE and {len(pc_cols)} PCs")
    if paths["covariates_all_file"]:
        os.makedirs(os.path.dirname(paths["covariates_all_file"]), exist_ok=True)
        cov_all.to_csv(paths["covariates_all_file"], index=False)
        print("    wrote " + paths["covariates_all_file"])

    # cohort: colon protein AND genotype AND EUR
    sep = "\t" if protein_file.endswith((".tsv", ".txt")) else ","
    prot_cols = pd.read_csv(protein_file, sep=sep, nrows=0).columns
    subjects = [c for c in prot_cols if str(c).startswith("GTEX")]
    nfields = co.get("sample_id_keep_fields", pp.get("sample_id_keep_fields", 2))
    short = {"-".join(str(x).split("-")[:nfields]) for x in subjects}
    print(f"  protein     : {len(subjects)} sample columns -> {len(short)} donors")

    geno_header = pd.read_csv(paths["genotype_header_file"], sep="\t", header=None)
    with_geno = short & {str(x) for x in geno_header.iloc[0].tolist()}
    print(f"    with genotype: {len(with_geno)}")

    pheno = pd.read_csv(paths["dbgap_subject_phenotypes_file"], comment="#", sep="\t")
    race_col = co.get("race_column", "RACE")
    race_value = co.get("race_value", 3)      # 3 = white, per the dbGaP data dictionary
    if race_col not in pheno.columns:
        sys.exit(f"ERROR: dbgap_subject_phenotypes_file has no '{race_col}' column")
    eur = set(pheno.loc[pheno[race_col] == race_value, "SUBJID"].astype(str))
    cohort = sorted(with_geno & eur)
    print(f"    and {race_col}=={race_value} (EUR): {len(cohort)}  <- the analysis cohort")
    if not cohort:
        sys.exit("ERROR: no donor satisfies protein AND genotype AND ancestry")

    if paths["subject_list_file"]:
        os.makedirs(os.path.dirname(paths["subject_list_file"]), exist_ok=True)
        with open(paths["subject_list_file"], "w") as fw:
            fw.write("\n".join(cohort) + "\n")
        print("    wrote " + paths["subject_list_file"])

    out = cov_all[cov_all["SUBJID"].isin(cohort)]
    absent = sorted(set(cohort) - set(out["SUBJID"]))
    if absent:
        print(f"    WARNING: {len(absent)} cohort donor(s) have no covariates and are "
              f"absent from the output: {', '.join(absent[:5])}")
    os.makedirs(os.path.dirname(cov_out), exist_ok=True)
    out.to_csv(cov_out, index=False)
    print(f"    wrote {cov_out}  ({out.shape[0]} donors x {out.shape[1]} columns, with header)")
    return paths["subject_list_file"], cov_out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--build-cohort", action="store_true",
                    help="force phase A even when the subject list and covariates exist")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        sys.exit("ERROR: invalid YAML: expected a top-level mapping in " + args.config)
    remap = cfg.get("PATH_REMAP") or {}
    pp = cfg.get("PREPROCESS") or {}
    peer_cfg = cfg.get("PEER") or {}

    in_file = resolve_path(pp.get("input_file"), remap)
    cov_file = resolve_path(pp.get("covariates_file") or cfg.get("COVARIATES"), remap)
    # Deliberately NOT residualize_input_file: that key names stage 3's input,
    # which is now the complete-case matrix, so reusing it here would write the
    # full matrix and then clobber it with the complete one.
    out_full = resolve_path(pp.get("output_full_file") or pp.get("output_log2_file"), remap)
    # Optional transposed convenience copy. Legacy configs called this
    # output_complete_int_file; no INT is applied, and stage 2 does not read it.
    out_cp = resolve_path(pp.get("output_complete_transposed_file")
                          or pp.get("output_complete_int_file"), remap)
    out_cp_long = resolve_path(pp.get("output_complete_log2_file")
                               or pp.get("peer_input_file"), remap)
    if out_full is not None and out_full in (out_cp, out_cp_long):
        sys.exit("ERROR: output_full_file collides with the complete-case output "
                 f"({out_full}); give the full matrix its own path.")
    subj_file = resolve_path((cfg.get("COHORT_BUILD") or {}).get("subject_list_file"), remap)

    if in_file is None:
        sys.exit("ERROR: config has no PREPROCESS$input_file")
    if cov_file is None:
        sys.exit("ERROR: config has neither PREPROCESS$covariates_file nor COVARIATES")
    if not os.path.exists(in_file):
        sys.exit(f"ERROR: missing input (input_file): {in_file}")

    print("config        : " + args.config)
    print("cohort        : " + str(cfg.get("COHORT")))

    # Phase A runs on demand, or automatically when its outputs are absent.
    # It reads four GTEx/dbGaP resource files, so it is skipped once the
    # subject list and covariates table are in place.
    need_build = args.build_cohort or not os.path.exists(cov_file) \
        or (subj_file is not None and not os.path.exists(subj_file))
    if need_build and not args.dry_run:
        subj_file, cov_file = build_cohort(cfg, remap)
        print()
    elif need_build:
        print("NOTE: phase A would run (cohort outputs missing); --dry-run skips it")
    else:
        print("phase A        : skipped (subject list and covariates already exist; "
              "use --build-cohort to rebuild)")

    print("input_file    : " + in_file)
    print("covariates    : " + cov_file)
    for label, f in [("input_file", in_file), ("covariates", cov_file)]:
        if not os.path.exists(f):
            sys.exit(f"ERROR: missing input ({label}): {f}")
    if args.dry_run:
        print("dry run - inputs resolve, stopping.")
        return

    # ---- 1. read and drop the BED annotation columns -----------------------
    sep = "\t" if in_file.endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(in_file, sep=sep, low_memory=False)
    ann = pp.get("annotation_columns", ["gene_name", "gene_id", "chr", "start", "end"])
    id_col = pp.get("feature_id_column", "gene_name")
    if id_col not in df.columns:
        sys.exit(f"ERROR: input_file has no '{id_col}' column (PREPROCESS$feature_id_column)")
    sample_cols = [c for c in df.columns if c not in ann]
    print(f"input         : {df.shape[0]} features x {len(sample_cols)} sample columns "
          f"({len(ann)} annotation columns dropped)")

    feats = df[id_col].astype(str)
    mat = df[sample_cols].apply(pd.to_numeric, errors="coerce")
    mat.index = feats

    # ---- 2. trim specimen IDs to donor IDs ----------------------------------
    nfields = pp.get("sample_id_keep_fields", 2)
    if nfields:
        trimmed = ["-".join(str(c).split("-")[:nfields]) for c in mat.columns]
        if len(set(trimmed)) != len(trimmed):
            dupes = pd.Series(trimmed)[pd.Series(trimmed).duplicated()].unique()[:5]
            sys.exit("ERROR: trimming sample IDs to the first "
                     f"{nfields} fields collides: {', '.join(map(str, dupes))}")
        print(f"sample IDs    : trimmed to {nfields} fields, "
              f"e.g. {mat.columns[0]} -> {trimmed[0]}")
        mat.columns = trimmed

    # ---- 3. keep donors in the analysis cohort ------------------------------
    # The GTEx cohort is colon protein INTERSECT genotype INTERSECT EUR ancestry
    # (GTEx_PWAS.ipynb cell 11), NOT simply "has covariates". Prefer the explicit
    # subject list so that criterion stays visible and auditable.
    cov = pd.read_csv(cov_file)
    cov_id = peer_cfg.get("covariate_id_column", "SUBJID")
    if cov_id not in cov.columns:
        sys.exit(f"ERROR: covariates file has no '{cov_id}' column "
                 f"(PEER$covariate_id_column). Columns seen: "
                 f"{', '.join(map(str, cov.columns[:6]))}\n"
                 "       A headerless peertool covariate file will fail here - "
                 "point COVARIATES at the version with a header row "
                 "(phase A of this script writes one).")
    cov_ids = set(cov[cov_id].astype(str))

    if subj_file and os.path.exists(subj_file):
        with open(subj_file) as fh:
            cohort_ids = {ln.strip() for ln in fh if ln.strip()}
        print(f"cohort list   : {len(cohort_ids)} donors from {subj_file}")
        no_cov = sorted(cohort_ids - cov_ids)
        if no_cov:
            sys.exit(f"ERROR: {len(no_cov)} donor(s) in the subject list have no "
                     f"covariates, e.g. {', '.join(no_cov[:3])}. Re-run "
                     "this script with --build-cohort so the two agree.")
        allowed = cohort_ids
        basis = "subject list"
    else:
        if subj_file:
            print(f"NOTE: COHORT_BUILD$subject_list_file not found ({subj_file}); "
                  "falling back to the covariates file")
        allowed = cov_ids
        basis = "covariates file"

    donors = [c for c in mat.columns if c in allowed]
    dropped = [c for c in mat.columns if c not in allowed]
    print(f"samples       : {len(donors)} kept via the {basis}, {len(dropped)} dropped"
          + (f" (e.g. {', '.join(dropped[:3])})" if dropped else ""))
    if not donors:
        sys.exit("ERROR: no expression sample matches the cohort after trimming")
    missing_from_expr = sorted(allowed - set(mat.columns))
    if missing_from_expr:
        print(f"  {len(missing_from_expr)} cohort donor(s) absent from the expression "
              f"matrix: {', '.join(missing_from_expr[:5])}")
    mat = mat[donors]

    # The supplied matrix was normalised across ALL original samples; after the
    # subset the rows are no longer exactly N(0,1). Report it, and re-normalise
    # only if explicitly asked.
    rs = mat.std(axis=1, ddof=0)
    print(f"row sd after subset: median {rs.median():.4f} "
          f"(5-95%: {rs.quantile(0.05):.3f}..{rs.quantile(0.95):.3f})")
    if pp.get("reinvnorm_after_subset", False):
        print("re-applying NaN-safe INT on the subset (reinvnorm_after_subset: true)")
        mat = int_rows_nan_safe(mat)

    n_na = int(mat.isna().sum().sum())
    print(f"full matrix   : {mat.shape[0]} x {mat.shape[1]}, {n_na} missing "
          f"({100 * n_na / mat.size:.2f}%)")

    # ---- 4. write full + complete-case --------------------------------------
    def write(obj, path, label):
        if path is None:
            print(f"  (no config path for {label} - skipped)")
            return
        os.makedirs(os.path.dirname(path), exist_ok=True)
        obj.to_csv(path)
        print(f"  wrote {label:14s} {path} ({os.path.getsize(path) / 1e6:.1f} MB)")

    mat.index.name = id_col
    write(mat, out_full, "full")

    complete = mat.loc[mat.notna().all(axis=1)]
    print(f"complete-case : {complete.shape[0]} of {mat.shape[0]} features "
          f"({100 * complete.shape[0] / mat.shape[0]:.1f}%), nothing imputed")
    if complete.empty:
        sys.exit("ERROR: no feature is complete across all samples")
    complete.index.name = id_col
    write(complete, out_cp_long, "complete-long")

    if out_cp is not None:
        t = complete.T
        t.index.name = pp.get("transposed_index_col_name",
                              pp.get("int_index_col_name", "")) or ""
        write(t, out_cp, "complete-T")

    print("done.")


if __name__ == "__main__":
    main()
