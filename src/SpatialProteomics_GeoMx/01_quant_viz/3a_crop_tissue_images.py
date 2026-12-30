#!/usr/bin/env python
"""Cut out the tissue around each case's ROIs from the GeoMx scan TIFFs,
as backgrounds for 3_spatial_bubble.R.

ROI coordinates and the exported scan images differ by a scale and an offset:
    image_pixel = scale * ROI_coordinate + offset
The values in SCANS were fitted to the ROI outlines drawn on each image.
A new export of a scan needs new values.

Run from the repo root, after 1_prepare_expression.py (needs pandas, pillow):
    python src/SpatialProteomics_GeoMx/01_quant_viz/3a_crop_tissue_images.py [image_dir]
"""
import sys
from pathlib import Path

import pandas as pd
from PIL import Image

CASES = ["TP8244", "TP1267", "18-04802", "TP9400"]

SCANS = {  # scan name: (scale, x offset, y offset); file is <scan name>.tiff
    "TP8244": (0.25, -9.0, -91.5),
    "TP9400-S06607": (0.25, -12.5, -1312.5),
    "TMA-Ademona-TMA02": (0.249522, -257.1, 20.4),
    "Geomx_TMA01_CRC_3-3-26": (0.124769, -645.9, 265.9),
}

MARGIN = 1500    # around the outermost ROI centres, in ROI coordinate units
MAX_SIDE = 2000  # longest side of a saved crop, pixels
GAIN = 1.4       # brightening, for display only

Image.MAX_IMAGE_PIXELS = None  # the scans are larger than Pillow's default limit

image_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "data/SpatialProteomics/tissue_images")
in_dir = Path("outputs/SpatialProteomics/01_quant_viz")
out_dir = in_dir / "tissue_crops"
out_dir.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(in_dir / "aoi_metadata.tsv", sep="\t")
meta["scan"] = meta["AOI_label"].str.split(" | ", regex=False).str[0]

crops = []
for case in CASES:
    aoi = meta[meta["patient_id"] == case]
    if aoi.empty:
        sys.exit(f"No AOIs for case {case}")
    scan = aoi["scan"].iloc[0]
    scale, dx, dy = SCANS[scan]

    # Frame in ROI coordinates, then the same frame in image pixels
    x0, y0 = aoi["x"].min() - MARGIN, aoi["y"].min() - MARGIN
    width = aoi["x"].max() + MARGIN - x0
    height = aoi["y"].max() + MARGIN - y0
    left, top = scale * x0 + dx, scale * y0 + dy
    box = (left, top, left + scale * width, top + scale * height)

    shrink = min(1.0, MAX_SIDE / (scale * max(width, height)))
    size = (round(scale * width * shrink), round(scale * height * shrink))
    with Image.open(image_dir / f"{scan}.tiff") as image:
        crop = image.resize(size, Image.LANCZOS, box=box).convert("RGB")
    crop = crop.point(lambda v: min(255, round(v * GAIN)))
    crop.save(out_dir / f"{case}.png")

    crops.append(dict(case=case, image=f"{case}.png", x0=x0, y0=y0, width=width, height=height))
    print(f"Saved {out_dir / case}.png  ({size[0]} x {size[1]})")

pd.DataFrame(crops).to_csv(out_dir / "crops.tsv", sep="\t", index=False)
