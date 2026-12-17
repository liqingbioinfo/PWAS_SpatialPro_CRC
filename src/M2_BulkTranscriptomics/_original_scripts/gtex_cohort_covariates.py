#!/usr/bin/env python3
"""
gtex_cohort_covariates.py -- GTEx-specific helper: define a cohort and write its covariates table
before stage 1. Cohort = donors with the molecular phenotype AND genotypes AND the chosen ancestry
(dbGaP RACE code). Covariates = SEX, AGE (GTEx annotations) + genotype PCs.

Reads the GTEX_COHORT block of the config (see ../config/examples/gtex_colon_protein.yaml) and writes:
  subject_list_out  one donor ID per line  -> PHENOTYPE.subject_list_file
  covariates_out    SUBJID, SEX, AGE, PCs  -> COVARIATES.file
Usage:  python examples/gtex_cohort_covariates.py --config config/examples/gtex_colon_protein.yaml

Provenance: phase A of 1b_prepare_gtex.py (Qing (Leah) Li), moved here in 2026-12 so that stage 1 stays
cohort-neutral. Logic unchanged. For another cohort, write the same two files any way you like.
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from qtl_common import die, ensure_dir, get, load_config, resolve_path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    a = ap.parse_args()
    cfg = load_config(a.config)
    co = get(cfg, "GTEX_COHORT", required=True)
    p = {k: resolve_path(co.get(k), cfg) for k in
         ("protein_file", "subject_phenotypes_file", "dbgap_subject_phenotypes_file", "genotype_pcs_file",
          "genotype_header_file", "subject_list_out", "covariates_out")}
    for k in list(p)[:5]:
        if not p[k] or not os.path.exists(p[k]):
            die(f"GTEX_COHORT.{k} not found: {p[k]}")
    pcs_cols = co.get("pc_columns", ["PC1", "PC2", "PC3", "PC4", "PC5"])

    age_sex = pd.read_csv(p["subject_phenotypes_file"], sep="\t")
    pcs = pd.read_csv(p["genotype_pcs_file"], sep="\t").rename(columns={"#IID": "SUBJID", "IID": "SUBJID"})
    cov = pd.merge(age_sex[["SUBJID", "SEX", "AGE"]], pcs[["SUBJID"] + pcs_cols], on="SUBJID")
    print(f"covariates available : {len(cov)} donors (SEX, AGE, {len(pcs_cols)} PCs)")

    sep = "\t" if p["protein_file"].endswith((".tsv", ".txt")) else ","
    cols = pd.read_csv(p["protein_file"], sep=sep, nrows=0).columns
    k = int(co.get("sample_id_keep_fields", 2))
    donors = {"-".join(str(c).split("-")[:k]) for c in cols if str(c).startswith("GTEX")}
    print(f"phenotype donors     : {len(donors)}")
    geno = {str(x) for x in pd.read_csv(p["genotype_header_file"], sep="\t", header=None).iloc[0]}
    with_geno = donors & geno
    print(f"  with genotypes     : {len(with_geno)}")
    ph = pd.read_csv(p["dbgap_subject_phenotypes_file"], sep="\t", comment="#")
    rc, rv = co.get("race_column", "RACE"), co.get("race_value", 3)
    anc = set(ph.loc[ph[rc] == rv, "SUBJID"].astype(str))
    cohort = sorted(with_geno & anc & set(cov["SUBJID"].astype(str)))
    print(f"  and {rc} == {rv}, with covariates: {len(cohort)}  <- cohort")
    if not cohort:
        die("empty cohort")
    for key in ("subject_list_out", "covariates_out"):
        ensure_dir(p[key])
    with open(p["subject_list_out"], "w") as fh:
        fh.write("\n".join(cohort) + "\n")
    cov[cov["SUBJID"].astype(str).isin(cohort)].to_csv(p["covariates_out"], index=False)
    print(f"wrote {p['subject_list_out']}\nwrote {p['covariates_out']}")


if __name__ == "__main__":
    main()
