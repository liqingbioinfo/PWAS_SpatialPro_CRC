#!/usr/bin/env python3
"""Early adenoma -> late adenoma -> CRC boxplots, tumor and stroma separately.

Titles give the trend slope (beta, log2 per stage step) and q. Per compartment:
OLS of log2 value on stage (Early -1, Late 0, CRC +1) + log10 AOI area,
patient-clustered SE, normal-approximation p, BH across all 69 proteins.
Boxes: median, IQR, 5th-95th percentiles; the line joins the medians.

Run ../01_quant_viz/1_prepare_expression.py first.
"""
import argparse
from math import erfc, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
IN_DIR = REPO / "outputs/SpatialProteomics/01_quant_viz"
OUT_DIR = REPO / "outputs/SpatialProteomics/02_alter_stages"

PROTEINS = ["eNOS3", "LAMC2", "EPCR/CD201", "PYGL", "rhophilin"]
STAGES = {"EarlyAdenoma": ("Early", -1), "LateAdenoma": ("Late", 0),
          "Carcinoma": ("CRC", 1)}
COLORS = {"Tumor": "#c0392b", "Stroma": "#2874a6"}


def load(in_dir):
    meta = pd.read_csv(in_dir / "aoi_metadata.tsv", sep="\t", index_col=0)
    expr = pd.read_csv(in_dir / "expression_BG_batchadj.tsv", sep="\t", index_col=0)
    return expr[meta.index], meta


def cluster_ols(X, y, groups):
    """OLS coefficients and patient-clustered standard errors."""
    bread = np.linalg.pinv(X.T @ X)
    beta = bread @ X.T @ y
    resid = y - X @ beta
    scores = np.array([X[groups == g].T @ resid[groups == g] for g in np.unique(groups)])
    n, k, m = len(y), X.shape[1], len(scores)
    cov = m / (m - 1) * (n - 1) / (n - k) * bread @ (scores.T @ scores) @ bread
    return beta, np.sqrt(np.diag(cov))


def bh(p):
    p = np.asarray(p)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
    return out


def stage_trend(expr, meta):
    tables = []
    for compartment in COLORS:
        m = meta[(meta["compartment"] == compartment) & meta["stage"].isin(list(STAGES))]
        step = m["stage"].map({s: v for s, (_, v) in STAGES.items()})
        X = np.column_stack([np.ones(len(m)), step, m["log10_area"]]).astype(float)
        groups = m["patient_id"].to_numpy()
        rows = []
        for protein in expr.index:
            beta, se = cluster_ols(X, expr.loc[protein, m.index].to_numpy(float), groups)
            rows.append((protein, compartment, beta[1], se[1],
                         erfc(abs(beta[1] / se[1]) / sqrt(2)), len(m)))
        table = pd.DataFrame(rows, columns=["target", "compartment", "slope_per_step",
                                            "SE", "pvalue", "n_AOI"])
        table["q_BH"] = bh(table["pvalue"])
        tables.append(table.sort_values("pvalue"))
    return pd.concat(tables, ignore_index=True)


def draw(expr, meta, trend):
    plt.rcParams.update({"font.size": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "axes.titlesize": 9, "pdf.fonttype": 42})
    stats = trend.set_index(["compartment", "target"])
    fig = plt.figure(figsize=(10, 8.5), layout="constrained")
    halves = fig.subfigures(1, 2, wspace=0.06)
    for half, (compartment, color) in zip(halves, COLORS.items()):
        half.suptitle(f"{compartment} AOIs", color=color, fontsize=9, fontweight="bold")
        axes = half.subplots(3, 2).ravel()
        m = meta[meta["compartment"] == compartment]
        for ax, protein in zip(axes, PROTEINS):
            values = [expr.loc[protein, m.index[m["stage"] == s]].to_numpy(float)
                      for s in STAGES]
            boxes = ax.boxplot(values, positions=range(len(STAGES)), widths=0.6,
                               whis=(5, 95), showfliers=False, patch_artist=True,
                               medianprops={"color": "black"})
            for patch in boxes["boxes"]:
                patch.set_facecolor(color)
                patch.set_alpha(0.8)
            ax.plot(range(len(STAGES)), [np.median(v) for v in values], "-o",
                    color="black", lw=1.2, ms=4)
            ax.set_xticks(range(len(STAGES)),
                          [f"{short}\nn={len(v)}"
                           for (short, _), v in zip(STAGES.values(), values)])
            ax.set_ylabel("log2 (batch-adj)")
            row = stats.loc[(compartment, protein)]
            ax.set_title(f"{protein}\nβ = {row.slope_per_step:+.2f}, q = {row.q_BH:.2g}")
        for ax in axes[len(PROTEINS):]:
            ax.set_axis_off()
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--in-dir", type=Path, default=IN_DIR)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    expr, meta = load(args.in_dir)
    trend = stage_trend(expr, meta)
    trend.to_csv(args.out_dir / "stage_trend_all_proteins.tsv", sep="\t", index=False)

    fig = draw(expr, meta, trend)
    # Shows: Five proteins by stage: boxplots, Early, Late, CRC across, batch-adjusted log2 up, tumor and stroma.
    # Methods:
    # 1. Used IgG-normalised, batch-adjusted log2 values per AOI, tumor and stroma analysed separately.
    # 2. Fitted a linear slope over stage (Early -1, Late 0, CRC +1) with log10 AOI area as covariate.
    # 3. Used patient-clustered standard errors and Benjamini-Hochberg q across all 69 proteins per compartment.
    # 4. Boxes show median and quartiles, whiskers the 5th to 95th percentiles; the line joins stage medians.
    for ext in ("png", "pdf"):
        fig.savefig(args.out_dir / f"stage_trends_5proteins.{ext}", dpi=300,
                    bbox_inches="tight")
    plt.close(fig)
    shown = trend[trend["target"].isin(PROTEINS)].sort_values(["compartment", "target"])
    print(shown.to_string(index=False))


if __name__ == "__main__":
    main()
