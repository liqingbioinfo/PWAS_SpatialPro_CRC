#!/usr/bin/env python3
"""
make_synthetic_covariates.py -- fully synthetic covariates for a public phenotype matrix.

For a tutorial built on an OPEN-ACCESS phenotype matrix (e.g. the full GTEx colon proteomics download,
all samples as released), this writes a covariates table whose values are random draws: they carry no
information about the real donors. Use it so a public example never needs protected covariates
(exact age, race/ethnicity, genotype PCs computed from controlled genotypes).

Columns: sample_id, synthetic_sex (0/1), synthetic_age (20-79), synthetic_race (one-hot dummies of a
random 3-level label: synthetic_race_B, synthetic_race_C; level A is the reference), synthetic_PC1..PCk.
All values are drawn with a fixed seed and are independent of the phenotypes, so covariate effects in
the tutorial are null by construction (say so wherever results are shown).

Do NOT run it on a sample subset that was itself selected with protected data (e.g. one ancestry chosen
from dbGaP race): the list of sample IDs would still reveal that attribute.

Usage:
  python examples/make_synthetic_covariates.py --phenotype /path/to/open_access_matrix.tsv \
      --id-columns gene_name gene_id chr start end --keep-fields 2 --out synthetic_covariates.csv
"""
import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phenotype", required=True, help="features x samples matrix (.tsv/.txt tab, else comma)")
    ap.add_argument("--id-columns", nargs="*", default=[], help="non-sample columns of the matrix")
    ap.add_argument("--keep-fields", type=int, default=None,
                    help="trim sample labels to the first N '-'-separated fields (as PHENOTYPE.sample_id)")
    ap.add_argument("--n-pcs", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    sep = "\t" if a.phenotype.endswith((".tsv", ".txt", ".tsv.gz", ".txt.gz")) else ","
    cols = pd.read_csv(a.phenotype, sep=sep, nrows=0).columns
    samples = [c for c in cols if c not in set(a.id_columns)]
    if a.keep_fields:
        samples = ["-".join(str(s).split("-")[: a.keep_fields]) for s in samples]
    samples = list(dict.fromkeys(samples))            # one row per donor, first-seen order
    n = len(samples)
    rng = np.random.default_rng(a.seed)

    race = rng.choice(["A", "B", "C"], size=n, p=[0.6, 0.25, 0.15])
    cov = pd.DataFrame({
        "sample_id": samples,
        "synthetic_sex": rng.integers(0, 2, n),
        "synthetic_age": rng.integers(20, 80, n),
        "synthetic_race_B": (race == "B").astype(int),
        "synthetic_race_C": (race == "C").astype(int),
    })
    for k in range(1, a.n_pcs + 1):
        cov[f"synthetic_PC{k}"] = np.round(rng.normal(0, 1, n), 6)
    cov.to_csv(a.out, index=False)
    print(f"wrote {a.out}: {n} samples; synthetic covariates (seed {a.seed}), independent of the data")


if __name__ == "__main__":
    main()
