#!/usr/bin/env python3
"""GeoMx DSP protein data: exported xlsx -> batch-adjusted log2 matrix.

Steps (ported from the spatial_project_nCounter pipeline)
  1. Read raw counts and AOI metadata; join the annotation sheet.
  2. Keep AOIs with a mapped stage (controls are dropped).
  3. HYB-POS scaling, then IgG-geomean (background) normalization, log2(x + 1).
  4. Batch adjustment: per protein and compartment, remove each batch's
     EarlyAdenoma offset. Early AOIs are needed here even for CRC-only figures.

Input : data/SpatialProteomics/
Output: outputs/SpatialProteomics/01_quant_viz/
        {expression_BG_batchadj,aoi_metadata,signal_over_igg}.tsv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
COUNTS = "01 GeoMx_Guo_150cases_Initial Dataset.xlsx"
ANNOTATION = "annotation/Annotation template file_20260429.xlsx"
STAGES = {"Small adenoma": "EarlyAdenoma", "Large adenoma": "LateAdenoma", "CRC": "Carcinoma"}
COMPARTMENTS = {"CK+": "Tumor", "PanCK+": "Tumor", "CK-": "Stroma", "PanCK-": "Stroma"}
IGG = ["Rb IgG", "Ms IgG2a", "Ms IgG1"]
JOIN = ["Scan Name", "ROI (Label)", "Segment (Name/ Label)"]


def geomean(table):
    return np.exp(np.log(table.clip(lower=1.0)).mean(axis=0))


def load(data_dir):
    raw = pd.read_excel(data_dir / COUNTS, sheet_name="Exported dataset", header=None)
    header = raw.index[raw[0] == "#Target Group"][0]

    def field(name):
        return raw.loc[raw[0] == name].iloc[0, 4:].to_numpy()

    meta = pd.DataFrame({key: field(key) for key in JOIN})
    meta["AOI_label"] = field("Custom Segment Name")
    meta["AOI_area"] = pd.to_numeric(field("AOI surface area"), errors="coerce")

    meta["x"] = pd.to_numeric(field("ROI X Coordinate"), errors="coerce")
    meta["y"] = pd.to_numeric(field("ROI Y Coordinate"), errors="coerce")

    annotation = pd.read_excel(data_dir / ANNOTATION, sheet_name="Annotation")
    for table in (meta, annotation):
        table[JOIN] = table[JOIN].astype(str)
        # the export pads ROI labels ("001"); the annotation sheet stores integers
        table["ROI (Label)"] = table["ROI (Label)"].str.lstrip("0")
    meta = meta.merge(annotation[JOIN + ["TissueType", "StudyID", "BatchImage"]],
                      on=JOIN, how="left", validate="many_to_one")
    meta["stage"] = meta["TissueType"].map(STAGES)
    meta["compartment"] = meta["Segment (Name/ Label)"].map(COMPARTMENTS)

    targets = raw.iloc[header + 1:]
    counts = targets.iloc[:, 4:].apply(pd.to_numeric, errors="coerce")
    counts.index = targets[3].astype(str)
    counts.columns = meta["AOI_label"]
    endogenous = targets.loc[targets[2] == "Endogenous", 3].astype(str).tolist()

    meta = meta.set_index("AOI_label")
    meta = meta[meta["stage"].notna()]
    meta["patient_id"] = meta["StudyID"]
    meta["batch"] = meta["BatchImage"].astype(str)
    meta["log10_area"] = np.log10(meta["AOI_area"].clip(lower=1))
    return counts[meta.index], meta, endogenous


def normalize(counts, endogenous):
    positive = geomean(counts.loc[["HYB-POS"]])
    scaled = counts.div(positive / positive.mean(), axis=1)
    background = geomean(scaled.loc[IGG])
    scaled = scaled.div(background / background.mean(), axis=1)
    return np.log2(scaled.loc[endogenous] + 1)


def batch_adjust(expr, meta):
    adjusted = expr.copy()
    for compartment in ("Tumor", "Stroma"):
        aois = meta.index[meta["compartment"] == compartment]
        early = aois[meta.loc[aois, "stage"] == "EarlyAdenoma"]
        offsets = expr[early].T.groupby(meta.loc[early, "batch"]).mean()  # batch x protein
        for batch, offset in offsets.iterrows():
            cols = aois[meta.loc[aois, "batch"] == batch]
            adjusted[cols] = expr[cols].sub(offset - offsets.mean(), axis=0)
    return adjusted


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data-dir", type=Path, default=REPO / "data/SpatialProteomics")
    parser.add_argument("--out-dir", type=Path,
                        default=REPO / "outputs/SpatialProteomics/01_quant_viz")
    args = parser.parse_args()

    counts, meta, endogenous = load(args.data_dir)
    expr = batch_adjust(normalize(counts, endogenous), meta)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    expr.rename_axis("Target").to_csv(args.out_dir / "expression_BG_batchadj.tsv", sep="\t")
    meta[["stage", "compartment", "patient_id", "batch", "log10_area", "x", "y"]].to_csv(
        args.out_dir / "aoi_metadata.tsv", sep="\t")
    # raw signal / IgG geomean of the same AOI; <= 1 means not above background
    ratio = counts.loc[endogenous] / geomean(counts.loc[IGG])
    ratio.rename_axis("Target").to_csv(args.out_dir / "signal_over_igg.tsv", sep="\t")
    print(f"{expr.shape[0]} proteins x {expr.shape[1]} AOIs -> {args.out_dir}")


if __name__ == "__main__":
    main()
