"""Prepare the CRC plot data and export the combined radial tree locally."""
from pathlib import Path
import json
import subprocess
import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parents[2] / "results/Drugs_20261229"
OUT = HERE.parent / "figures"
STAGES = {3: "Phase 2", 4: "Phase 3", 5: "Phase 4 or approved"}


def prepare():
    records = pd.read_csv(RESULTS / "source_records.csv", keep_default_na=False)
    pairs = pd.read_csv(RESULTS / "gene_drug_pairs.csv", keep_default_na=False)
    pairs = pairs[pairs.Tier.isin(STAGES)].copy()
    keys = ["Gene", "Drug", "Tier"]
    top = records.merge(pairs[keys], on=keys, validate="many_to_one")
    top["Mixed"] = top["Max Phase"].str.contains(r"/|PHASE [12] [23]", case=False)
    top["Cancer"] = top["NCI Cancer Drugs"].astype(str).str.lower().isin(["true", "1"])
    flags = top.groupby(keys, as_index=False).agg(
        Mixed_only=("Mixed", "all"), Cancer_flag=("Cancer", "any"),
        Single_at_stage=("Single", "any"),
        Stage_sources=("Source", lambda s: " | ".join(sorted(set(s)))))
    data = pairs.merge(flags, on=keys, validate="one_to_one")
    if data.empty or len(data) != len(pairs) or data.duplicated(["Gene", "Drug"]).any():
        raise ValueError("Check matching source_records.csv and gene_drug_pairs.csv")
    data["Stage"] = data.Tier.map(STAGES)
    data = data.sort_values(keys)
    OUT.mkdir(parents=True, exist_ok=True)
    data.to_csv(OUT / "CRC_radial_pairs.csv", index=False, encoding="utf-8-sig")
    top.to_csv(OUT / "CRC_radial_records.csv", index=False, encoding="utf-8-sig")
    tree = {"name": "Colorectal cancer", "children": [
        {"name": gene, "children": json.loads(group.to_json(orient="records"))}
        for gene, group in data.groupby("Gene")]}
    (OUT / "CRC_radial.json").write_text(json.dumps(tree, indent=2), encoding="utf-8")




