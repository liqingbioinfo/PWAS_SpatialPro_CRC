#!/usr/bin/env python3
"""
Synthetic inputs for tests/run_test.sh: 2 chromosomes (21, 22), 240 samples, 300 gene features
(of which 30 carry a cis-QTL with a known lead variant), known covariates with an effect, a hidden
batch factor, ~3% missing values in 40 features, plate-style sample labels (TOY0001-PLATE-X1) that
stage 1 trims to two fields. Also a positions file (interval features) for the non-gene route.
  python make_synthetic_data.py <out_dir>
Writes: genotypes/chr{21,22}.vcf, genes.gtf, phenotype.tsv, covariates.csv, positions.tsv,
truth.tsv, config_gtf.yaml, config_positions.yaml.
"""
import os
import sys

import numpy as np
import pandas as pd

out = os.path.abspath(sys.argv[1])
os.makedirs(os.path.join(out, "genotypes"), exist_ok=True)
rng = np.random.default_rng(7)
n, n_feat, n_qtl = 240, 300, 30
samples = [f"TOY{i:04d}" for i in range(n)]       # toy IDs: simulated, not real people
chroms = {"21": 46_000_000, "22": 50_000_000}

# genotypes: 1,500 variants per chromosome, MAF 0.05-0.5, written as VCF (converted by plink2)
geno, variants = {}, {}
for c, length in chroms.items():
    pos = np.sort(rng.choice(np.arange(1_000_000, length - 1_000_000), 1500, replace=False))
    maf = rng.uniform(0.05, 0.5, len(pos))
    G = rng.binomial(2, maf[:, None], size=(len(pos), n))
    geno[c], variants[c] = G, pos
    with open(os.path.join(out, "genotypes", f"chr{c}.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + f"##contig=<ID=chr{c},length={length}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        code = {0: "0/0", 1: "0/1", 2: "1/1"}
        for j, p in enumerate(pos):
            fh.write(f"chr{c}\t{p}\tchr{c}_{p}\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(code[x] for x in G[j]) + "\n")

# genes: TSS spread over both chromosomes; Ensembl-like versioned IDs
gene_chr = rng.choice(list(chroms), n_feat)
tss = np.array([rng.integers(2_000_000, chroms[c] - 2_000_000) for c in gene_chr])
strand = rng.choice(["+", "-"], n_feat)
gid = [f"ENSG{i:011d}.{rng.integers(1, 9)}" for i in range(n_feat)]
gname = [f"GENE{i}" for i in range(n_feat)]
with open(os.path.join(out, "genes.gtf"), "w") as fh:
    for i in range(n_feat):
        s, e = (tss[i], tss[i] + 20000) if strand[i] == "+" else (tss[i] - 20000, tss[i])
        fh.write(f"chr{gene_chr[i]}\tsynthetic\tgene\t{s}\t{e}\t.\t{strand[i]}\t.\t"
                 f'gene_id "{gid[i]}"; gene_name "{gname[i]}";\n')

# covariates and a hidden factor
cov = pd.DataFrame({"sample_id": samples, "SEX": rng.integers(0, 2, n), "AGE": rng.uniform(20, 80, n)})
for k in range(1, 4):
    cov[f"PC{k}"] = rng.normal(size=n)
hidden = rng.normal(size=n)

# phenotypes: covariate + hidden effects, plus a cis-QTL for the first 30 features
Y = rng.normal(size=(n_feat, n))
Y += np.outer(rng.normal(0, 0.5, n_feat), cov["AGE"].to_numpy() / 30)
Y += np.outer(rng.normal(0, 1.0, n_feat), hidden)
truth = []
for i in range(n_qtl):
    c = gene_chr[i]
    near = np.where(np.abs(variants[c] - tss[i]) < 200_000)[0]
    if len(near) == 0:
        continue
    j = rng.choice(near)
    g = geno[c][j]
    Y[i] += 0.8 * (g - g.mean()) / g.std()
    truth.append((gname[i], f"chr{c}_{variants[c][j]}"))
Y = Y - Y.min() + 5                                    # positive values so log2 can be tested
for i in rng.choice(np.arange(n_qtl, n_feat), 40, replace=False):  # some gaps
    Y[i, rng.choice(n, rng.integers(1, 12), replace=False)] = np.nan
labels = [f"{s}-PLATE-X{rng.integers(1, 9)}" for s in samples]
ph = pd.DataFrame(Y, columns=labels)
ph.insert(0, "gene_name", gname)
ph.insert(1, "gene_id", gid)
ph.to_csv(os.path.join(out, "phenotype.tsv"), sep="\t", index=False)
cov.to_csv(os.path.join(out, "covariates.csv"), index=False)
pd.DataFrame(truth, columns=["feature_id", "causal_variant"]).to_csv(os.path.join(out, "truth.tsv"), sep="\t", index=False)
# interval coordinates for the 'file' route: a 2-kb interval ending at the TSS (e.g. a 3'UTR or cluster)
pd.DataFrame({"feature_id": gname, "chr": [f"chr{c}" for c in gene_chr],
              "start": tss - 2000, "end": tss}).to_csv(os.path.join(out, "positions.tsv"), sep="\t", index=False)

base = f"""COHORT: toy
BUILD: hg38
CHROMS: [21, 22]
PHENOTYPE:
  modality: protein
  input_file: {out}/phenotype.tsv
  feature_id_column: gene_name
  drop_columns: [gene_id]
  sample_id: {{keep_fields: 1, separator: "-"}}
  normalization: log2_median
  min_observed_fraction: 0.5
COVARIATES:
  file: {out}/covariates.csv
  id_column: sample_id
  columns: [SEX, AGE, PC1, PC2, PC3]
HIDDEN_FACTORS: {{method: pca}}
RESIDUALS: {{input: full, min_residual_df: 30}}
FILTER_IMPUTE: {{max_missing: 0.05, min_observed: 100, method: median}}
QTL:
  genotype_perchr: {out}/genotypes/chr{{chrom}}
  cis: {{window: 1000000, nperm: 1000, seed: 1, fdr: 0.05}}
  trans: {{pval_threshold: 1.0e-5, maf_threshold: 0.05, batch_size: 20000, cis_window: 5000000}}
"""
with open(os.path.join(out, "config_gtf.yaml"), "w") as fh:
    fh.write(base + f"FEATURE_POSITIONS: {{source: gtf_tss, gtf: {out}/genes.gtf}}\nOUTPUT: {{dir: {out}/results_gtf}}\n")
with open(os.path.join(out, "config_positions.yaml"), "w") as fh:
    fh.write(base + f"FEATURE_POSITIONS: {{source: file, positions_file: {out}/positions.tsv}}\nOUTPUT: {{dir: {out}/results_positions}}\n")
print(f"synthetic data in {out}: {n} samples, {n_feat} features, {len(truth)} true cis-QTLs")
