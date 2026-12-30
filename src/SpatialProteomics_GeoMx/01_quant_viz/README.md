# GeoMx protein quantification and visualization

Figure: nine candidate proteins, tumor vs stroma, CRC only.

Run from this folder (needs numpy, pandas, openpyxl, matplotlib):

```bash
python 1_prepare_expression.py
python 2_plot_crc_9candidates.py
```

- Input: `data/SpatialProteomics/` (exported xlsx and annotation workbook).
- Output: `outputs/SpatialProteomics/01_quant_viz/` (git-ignored).

Note: all CRC AOIs come from one batch, so batch cannot be separated from stage.
The batch adjustment is estimated from early adenoma AOIs, separately for tumor
and stroma, so it also shifts the CRC tumor-stroma difference.

## Spatial bubble plots

```bash
# from the repo root, after 1_prepare_expression.py
python  src/SpatialProteomics_GeoMx/01_quant_viz/3a_crop_tissue_images.py   # pandas, pillow
Rscript src/SpatialProteomics_GeoMx/01_quant_viz/3_spatial_bubble.R         # ggplot2, png
```

- `3a` cuts the tissue around each case out of the scan TIFFs in
  `data/SpatialProteomics/tissue_images/` and saves `tissue_crops/`.
  `3` draws one figure per case in `spatial_bubble/`. Both folders are under
  `outputs/SpatialProteomics/01_quant_viz/`.
- Scan images and ROI coordinates differ by a scale and an offset. The values in
  `SCANS` (in `3a`) were fitted to the ROI outlines drawn on each image. A new
  export of a scan needs new values. To add a case on one of the four scans, add
  its ID to the case list in both scripts.
- The crops are brightened for display. The coloured ROI areas are the
  segmentation drawn in the exported image, not protein signal.
- `NonTCPS1-S23-20429` has no scan image, so only its ROI positions are drawn.
- Expression is the same as in the boxplots. Sizes share one scale but should not
  be compared between proteins, because antibodies differ.
- TP8244, TP1267 and 18-04802 were picked earlier because they follow the cohort
  trends. Describe them as illustrative, not as independent evidence.
- Rewritten from `GeoMx_150Cases_Rcode_FromTim/GeoMx DSP 150cases_2.R`.
