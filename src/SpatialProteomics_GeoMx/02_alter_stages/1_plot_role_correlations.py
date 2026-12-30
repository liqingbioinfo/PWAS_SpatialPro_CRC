#!/usr/bin/env python3
"""Correlation of six proteins with marker groups, adjusted for patient.

Each protein is centred on its patient mean (all AOIs: both compartments, all
stages), then correlated (Pearson r) with the other 68 proteins. Bars show the
mean r of each marker group; n = proteins in the group, sig = proteins with
BH q < 0.05 and |r| > 0.20. Groups with one protein (p53) are not drawn.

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

# protein: (title colour, description)
RED, TEAL, GREY = "#c0392b", "#11806a", "#5f6b6c"
FOCUS = {
    "SATB2": (RED, "epithelial identity + proliferation"),
    "LAMC2": (RED, "invasive-front laminin"),
    "rhophilin": (RED, "Rho-GTPase effector, cytoskeleton"),
    "PYGL": (TEAL, "glycogen metabolism; loss with progression"),
    "eNOS3": (GREY, "nitric oxide synthase; angiogenesis / signaling"),
    "EPCR/CD201": (GREY, "endothelial protein C receptor; stromal / immune"),
}

# Hand-curated marker groups; proteins not listed are "Other / uncategorized".
GROUPS = {
    "Proliferation": ["Ki-67", "PanCk", "EGFR", "MET", "ERBB2", "BRAF", "pan-RAS"],
    "MAPK signaling": [
        "Phospho-p44/42 MAPK ERK1/2 (T202/Y204)", "p44/42 MAPK ERK1/2",
        "Phospho-MEK1 (S217/S221)", "Phospho-p38 MAPK (T180/Y182)",
        "Phospho-JNK (T183/Y185)", "Phospho-p90 RSK (T359/S363)"],
    "PI3K/AKT signaling": [
        "Phospho-AKT1 (S473)", "Pan-AKT", "Phospho-GSK3B (S9)",
        "Phospho-GSK3A (S21)/Phospho-GSK3B (S9)", "Phospho-PRAS40 (T246)",
        "Phospho-Tuberin (T1462)", "INPP4B", "PLCG1"],
    "Apoptosis (pro-)": ["BAD", "BIM", "Cleaved Caspase 9", "PARP"],
    "Apoptosis (anti-)": ["BCLXL", "BCL6"],
    "Tumor suppressor": ["p53"],
    "T-cell / cytotoxic": ["CD3", "CD4", "CD8", "GZMA", "GZMB", "CD45RO", "CD127"],
    "Myeloid": ["CD68", "CD163", "CD11c", "CD14"],
    "Checkpoint / activation": [
        "PD-L1", "PD-L2", "PD-1", "CTLA4", "CD40", "CD80", "ICOS", "HLA-DR", "CD25"],
    "Stromal / vascular": ["SMA", "Fibronectin", "CD34", "FAP-alpha"],
    # CD95/Fas is counted here only, not also under apoptosis.
    "Immune identity": ["CD45", "CD20", "FOXP3", "CD56", "CD66b", "CD44", "CD95/Fas"],
}


def load(in_dir):
    meta = pd.read_csv(in_dir / "aoi_metadata.tsv", sep="\t", index_col=0)
    expr = pd.read_csv(in_dir / "expression_BG_batchadj.tsv", sep="\t", index_col=0)
    return expr[meta.index], meta


def patient_center(expr, meta):
    """Subtract each patient's mean (patients with a single AOI are left as is)."""
    grouped = expr.T.groupby(meta["patient_id"])
    mean, count = grouped.transform("mean"), grouped.transform("count")
    return (expr.T - mean.where(count >= 2, 0)).T


def bh(p):
    p = np.asarray(p)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
    return out


def correlate(centered):
    """One row per (focus protein, partner), with Fisher-z p and BH q."""
    r_all = pd.DataFrame(np.corrcoef(centered.to_numpy(float)),
                         index=centered.index, columns=centered.index)
    n = centered.shape[1]
    group_of = {p: g for g, proteins in GROUPS.items() for p in proteins}
    tables = []
    for target in FOCUS:
        r = r_all[target].drop(target)
        z = np.arctanh(r.clip(-0.999999, 0.999999)) * sqrt(n - 3)
        table = pd.DataFrame({"target": target, "partner": r.index,
                              "r": r.to_numpy(), "n": n,
                              "p": [erfc(abs(v) / sqrt(2)) for v in z]})
        table["q"] = bh(table["p"])
        table["group"] = table["partner"].map(group_of).fillna("Other / uncategorized")
        table["significant"] = (table["q"] < 0.05) & (table["r"].abs() > 0.20)
        tables.append(table.sort_values("r", ascending=False))
    return pd.concat(tables, ignore_index=True)


def summarise(corr):
    summary = (corr.groupby(["target", "group"], sort=False)
                   .agg(mean_r=("r", "mean"), n=("r", "size"),
                        n_sig=("significant", "sum"))
                   .reset_index())
    return summary[summary["n"] >= 2]


def draw(summary):
    plt.rcParams.update({"font.size": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "axes.titlesize": 9, "pdf.fonttype": 42})
    fig, axes = plt.subplots(len(FOCUS), 1, figsize=(6, 2.7 * len(FOCUS)),
                             layout="constrained")
    for ax, (target, (color, description)) in zip(axes, FOCUS.items()):
        data = summary[summary["target"] == target].sort_values("mean_r")
        y = np.arange(len(data))
        ax.barh(y, data["mean_r"],
                color=[RED if v > 0 else "#2874a6" for v in data["mean_r"]])
        for yi, row in zip(y, data.itertuples()):
            # labels of negative bars go right of zero, clear of the group names
            ax.text(max(row.mean_r, 0) + 0.008, yi, f"n={row.n}, sig={row.n_sig}",
                    fontsize=8, va="center")
        low, high = min(data["mean_r"].min(), 0), data["mean_r"].max()
        span = high - low
        ax.set_xlim(low - (0.04 * span if low < 0 else 0), high + 0.26 * span)
        ax.axvline(0, color="black", lw=0.5)
        ax.set_yticks(y, data["group"])
        ax.set_xlabel("mean patient-adjusted r")
        ax.set_title(f"{target} — role-supportive correlations\n({description})",
                     color=color)
        ax.spines[["top", "right"]].set_visible(False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--in-dir", type=Path, default=IN_DIR)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    expr, meta = load(args.in_dir)
    corr = correlate(patient_center(expr, meta))
    summary = summarise(corr)
    corr.to_csv(args.out_dir / "role_correlations.tsv", sep="\t", index=False)
    summary.to_csv(args.out_dir / "role_correlations_by_group.tsv", sep="\t", index=False)

    fig = draw(summary)
    # Shows: Six proteins: horizontal bar charts, mean patient-adjusted Pearson r across, marker group down.
    # Methods:
    # 1. Used IgG-normalised, batch-adjusted log2 values of 69 proteins from tumor and stroma AOIs of all stages.
    # 2. Subtracted each patient's mean from each protein, then correlated each of six proteins with the other 68.
    # 3. Called a partner significant at Benjamini-Hochberg q < 0.05 and absolute r > 0.20 (Fisher z, AOIs as units).
    # 4. Bars are the mean r of each hand-curated marker group; groups with one protein are not drawn.
    for ext in ("png", "pdf"):
        fig.savefig(args.out_dir / f"role_correlations_6proteins.{ext}", dpi=300,
                    bbox_inches="tight")
    plt.close(fig)
    print(f"{len(expr)} proteins, {expr.shape[1]} AOIs -> {args.out_dir}")


if __name__ == "__main__":
    main()
