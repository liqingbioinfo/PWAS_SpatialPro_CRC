# Changes across stages (early adenoma, late adenoma, CRC)

Run from the repo root (needs numpy, pandas, openpyxl, matplotlib):

```bash
python src/SpatialProteomics_GeoMx/01_quant_viz/1_prepare_expression.py
python src/SpatialProteomics_GeoMx/02_alter_stages/1_plot_role_correlations.py
python src/SpatialProteomics_GeoMx/02_alter_stages/2_plot_stage_trends.py
```

- Input: `data/SpatialProteomics/`, through the first script.
- Output: `outputs/SpatialProteomics/02_alter_stages/` (figures and tables).

| Script | Figure | Tables |
|---|---|---|
| `1_plot_role_correlations.py` | `role_correlations_6proteins` | `role_correlations.tsv`, `role_correlations_by_group.tsv` |
| `2_plot_stage_trends.py` | `stage_trends_5proteins` | `stage_trend_all_proteins.tsv` |

Rewritten from `spatial_project_nCounter/R/nat_05_deepdive_and_pdf.py` (bars) and
`nat_07_Fig4c_split_compartments.py` (boxplots). Correlations, slopes and q
values match the old tables to their 6 decimals. Differences from the old figure:
small q values are printed (the old titles showed `q = 0`), and labels of
negative bars no longer cover the group names.

## Read before interpreting

- **Bars are not protein-specific.** 91% of all 69 x 69 protein pairs are
  positively correlated after patient centring (median r = 0.26; about 0.5
  within tumor or within stroma). A positive bar mostly reflects signal shared by
  all proteins in an AOI, so it does not by itself support an oncogenic or
  suppressor role. PYGL, labelled suppressor-supportive, is most correlated with
  the proliferation group.
- Correlations pool tumor and stroma, so compartment differences contribute.
  Their p values treat AOIs as independent.
- The marker groups are hand-curated. CD95/Fas counts as immune identity only,
  as in the old figure.
- **Trends depend on the batch adjustment.** All CRC AOIs are in one batch, so
  batch cannot be separated from stage. Without the adjustment several slopes
  change a lot (for example rhophilin in tumor: +0.13 adjusted, -0.02 unadjusted).
- SATB2 is in the bar figure but not in the boxplots, as in the old figure. To
  add it, edit `PROTEINS` in `2_plot_stage_trends.py` (room for six).
