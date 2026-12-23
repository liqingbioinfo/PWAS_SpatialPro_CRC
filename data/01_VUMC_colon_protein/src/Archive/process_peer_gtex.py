'''
Function: calcuate PEER factors and get residuals
Inputs:
Outputs:
Time estimated: Dependes on GxN, (~300, ~3M), 5 min/iteration

| Output File | Dimensions | Description | Used in TensorQTL |
|-------------|------------|-------------|-------------------|
| `X.csv` | Samples × PEER factors (N × K) | Estimated latent factors for each sample. These hidden factors are used as covariates to account for unmeasured confounders. | ✅ Yes |
| `W.csv` | Features × PEER factors (G × K) | Factor loadings for each feature (gene, APA site, CpG, etc.). Describes how strongly each factor influences each feature. | ❌ No |
| `residuals.csv` | Samples × Features (N × G) | Residual phenotype values after regressing out known covariates and PEER factors. | ❌ No (GTEx-style pipeline) |
| `Alpha.csv` | PEER factors × 1 (K × 1) | Automatic relevance determination (ARD) precision for each factor. Useful for diagnostics only. | ❌ No |
'''

import sys
import os
sys.path.append("/data/l2_bioinfo1/liq17/LQ_frameworks/QTLS")
from pathlib import Path
import subprocess
import config_crc_protein as cfg
import phenotype
import importlib
import pandas as pd
import numpy as np

n_iterations=600
out_dir=os.path.join(cfg.PROCESSED, "protein")
cov_file=cfg.COVARIATES
filename=cfg.PHENOTYPES["Pro"]["raw_file"]

df_all=pd.read_csv(filename, sep="\t") # GxN
df_all = df_all.set_index(df_all["gene_name"])
df_all = df_all.drop(columns=["gene_name","gene_id","chr","start","end"])
df_all.columns = [ "-".join(col.split("-")[:2]) for col in df_all.columns ]
phenotype.check_quantile_normalization(df_all)
df_all_INV = phenotype.inverse_normal_transform(df_all)
phenotype.check_inverse_normal_transform(df_all_INV)

cov_df_all=pd.read_csv(cov_file, sep=",") # NxC
cov_ids = set(cov_df_all["SUBJID"])
common_N = [col for col in df_all_INV.columns if col in cov_ids]
print(f'Samples with covariates {len(common_N)}')

#keep expression in common samples
df_INV=df_all_INV[common_N]
df_INV_NxG = df_INV.transpose()
df_INV_NxG.to_csv(os.path.join(out_dir, "GTEx_colon_protein_N107_ProMixNorm_INV.csv"), index=False, header=False)

#keep covariates in common samples
cov_df= cov_df_all.set_index("SUBJID").loc[common_N].reset_index()
cov_df.to_csv(os.path.join(out_dir, "GTEx_colon_protein_N107_age_sex_geno5PCs.csv"), index=False, header=False)

n_samples = df_INV_NxG.shape[0]  # number of samples (rows)
if n_samples < 150:
    n_peer_factors = 15
elif n_samples < 250:
    n_peer_factors = 30
elif n_samples < 350:
    n_peer_factors = 45
else:  # n >= 350
    n_peer_factors = 60
print(f"Sample size: {n_samples}. GTEx recommends {n_peer_factors} PEER factors.")

n_iterations=1000
peer_out_dir = os.path.join(out_dir, "PEER_outputs")
os.makedirs(peer_out_dir, exist_ok=True)
peer_cmd = [
    "peertool",
    "-f", str(os.path.join(out_dir, "GTEx_colon_protein_N107_ProMixNorm_INV.csv")),
    "-c", str(os.path.join(out_dir, "GTEx_colon_protein_N107_age_sex_geno5PCs.csv")),
    "-n", str(n_peer_factors),
    "-i", str(n_iterations),
    "-o", str(peer_out_dir)
    #"--has_header",
    #"--has_rownames"
]
print("Running:", " ".join(peer_cmd))
subprocess.run(peer_cmd, check=True)

### PEER output add colnames and rownames
gene_names = df_INV_NxG.columns.tolist()
sample_names = df_INV_NxG.index.tolist()
covr_names=cov_df.columns.tolist()
factor_names = [f"PEER{i+1}" for i in range(n_peer_factors)]

# Residual expression after removing PEER factors (genes x samples)
resid = pd.read_csv(os.path.join(out_dir, "PEER_outputs", "residuals.csv"), header=None) #(28359, 284)
resid.index = gene_names
resid.columns = sample_names
resid.index.name = "GeneID"
resid.to_csv(filename + ".PEER_residuals.csv")

# Hidden PEER factors (factors x genes)
W = pd.read_csv(os.path.join(out_dir, "PEER_outputs", "W.csv"), header=None) #(53, 28359)
W.index = covr_names + factor_names
W.columns =  gene_names
W.index.name = "COV_factor"
W.to_csv(filename + ".PEER_W.csv")

# Gene loadings for each PEER factor (factors × samples)
X = pd.read_csv(os.path.join(out_dir, "PEER_outputs", "X.csv"), header=None) #(53, 284)
X.index = covr_names + factor_names
X.columns = sample_names
X.index.name = "SampleID"
X.to_csv(filename + ".PEER_X.csv")