#!/usr/bin/env python3
"""CRC only: tumor vs stroma boxplots for the nine candidate proteins.

Run 1_prepare_expression.py first. Titles give log2FC (Tumor - Stroma) and q from
OLS (compartment + log10 AOI area), patient-clustered SE, normal-approximation
p values, BH across the nine proteins. Boxes: median, IQR, 5th-95th percentiles.
"""
import argparse
from math import erf, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
CANDIDATES = ["eNOS3", "LAMC2", "PGDH", "EPCR/CD201", "PYGL", "SATB2",
              "rhophilin", "V-ATPase G2", "Thioredoxin 1"]
COLORS = {"Tumor": "#c0392b", "Stroma": "#2874a6"}


def tumor_vs_stroma(y, meta):
    """Return (Tumor - Stroma coefficient, cluster-robust SE, two-sided p)."""
    X = np.column_stack([np.ones(len(meta)), meta["compartment"] == "Tumor",
                         meta["log10_area"]]).astype(float)
    bread = np.linalg.pinv(X.T @ X)
    beta = bread @ X.T @ y
    resid = y - X @ beta
    groups = meta["patient_id"].to_numpy()
    scores = [X[groups == g].T @ resid[groups == g] for g in np.unique(groups)]
    n, k, m = len(y), X.shape[1], len(scores)
    cov = m / (m - 1) * (n - 1) / (n - k) * bread @ sum(np.outer(s, s) for s in scores) @ bread
    se = sqrt(cov[1, 1])
    p = 2 * (1 - 0.5 * (1 + erf(abs(beta[1] / se) / sqrt(2))))
    return beta[1], se, p


def bh(p):
    p = np.asarray(p)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out-dir", type=Path,
                        default=REPO / "outputs/SpatialProteomics/01_quant_viz")
    args = parser.parse_args()

    expr = pd.read_csv(args.out_dir / "expression_BG_batchadj.tsv", sep="\t", index_col=0)
    meta = pd.read_csv(args.out_dir / "aoi_metadata.tsv", sep="\t", index_col=0)
    meta = meta[meta["stage"] == "Carcinoma"]

    rows = [(t, *tumor_vs_stroma(expr.loc[t, meta.index].to_numpy(float), meta))
            for t in CANDIDATES]
    stats = pd.DataFrame(rows, columns=["target", "log2FC_TumorMinusStroma", "SE", "pvalue"])
    stats["q_BH"] = bh(stats["pvalue"])
    stats.to_csv(args.out_dir / "CRC_tumor_vs_stroma_9candidates.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(3, 3, figsize=(10, 10))
    for ax, row in zip(axes.flat, stats.itertuples()):
        values = [expr.loc[row.target, meta.index[meta["compartment"] == c]] for c in COLORS]
        boxes = ax.boxplot(values, widths=0.6, whis=(5, 95), showfliers=False,
                           patch_artist=True, medianprops={"color": "black"})
        for patch, color in zip(boxes["boxes"], COLORS.values()):
            patch.set_facecolor(color)
            patch.set_alpha(0.8)
        ax.set_xticks([1, 2], ["CRC\nTum", "CRC\nStr"], fontsize=9)
        ax.set_ylabel("log2 (adj)")
        q_text = "q < 1e-15" if row.q_BH < 1e-15 else f"q = {row.q_BH:.2g}"
        ax.set_title(f"{row.target}\nT-S = {row.log2FC_TumorMinusStroma:+.2f}, {q_text}",
                     fontsize=10)
    fig.tight_layout(h_pad=2.5, w_pad=2.0)
    for ext in ("png", "pdf"):
        fig.savefig(args.out_dir / f"CRC_9candidates_tumor_vs_stroma.{ext}",
                    dpi=300, bbox_inches="tight")
    n = meta["compartment"].value_counts()
    print(stats.to_string(index=False))
    print(f"AOIs: Tumor {n['Tumor']}, Stroma {n['Stroma']}; patients {meta['patient_id'].nunique()}")


if __name__ == "__main__":
    main()
