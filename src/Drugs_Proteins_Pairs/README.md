# CRC drug–protein supplement

Open CRC_Drug_Protein_Supplementary.xlsx. Drugs uses the CRA 13-column layout. Proteins includes all 63 symbols, including the 38 without a match. Coverage reports overlapping discovery groups and the genetically supported subset. Pairs collapses 408 records to 343 symbol–name pairs. Record index maps Drugs rows to the original workbook. The long PTGER4 synonym list in E135 can be read in the expanded formula bar.

## Figures

- coverage groups proteins by mutually exclusive discovery sets. Both includes 18 proteins, PWAS only 29 and pQTL only 16.
- drugs_by_gene shows distinct drug names for each of 25 matched proteins, ordered by clinical name count.
- CRC_all shows 99 pairs for 22 proteins and 90 drug names at phase II or higher. Filled circles indicate the highest reported tier across indications, using the higher phase for mixed trials. Gold labels mark the four CRC indication tags at phase II or higher in the source export. These include planned studies and do not establish dosing. See figures/CRC_trials.csv for the registry review. Original drug names and withdrawal flags remain in CRC_radial_pairs.csv.

Each figure has a vector PDF, editable SVG and 300 dpi PNG. The radial CSV and JSON files retain the plotted data. The qa directory holds small review images.

The radial layout uses the local figures/tree_radial.js. To refresh just the SVG and PDF from CRC_radial.json, run `node src/Drugs_Proteins_Pairs/scripts/render.mjs --radial-only` from the project root. The full build below also refreshes the PNG.

## Rebuild from the project root

Use Python with pandas, openpyxl, pypdfium2 and Pillow, Node 22+ and Chrome. The sibling CRA_proteins_2026 checkout supplies the matching and formatting functions, Drugs header from the December 29 supplementary workbook, and the installed D3 and Playwright Core renderer under src/Druggability_and_connectivity/druggability_plots. The sibling bioinformatics-project-skills checkout supplies the M6 scispaCy workbook.

    python -B src/reports/crc_drugs.py
    python -B src/Drugs_Proteins_Pairs/scripts/build.py

The first command refreshes results/Drugs_20261229 using the 258 EUR / 17 Multi ACAT lead assignment and significant PWAS results. The second checks the matched release, writes and reads back the workbook, then renders the three figures. The preview images are separate from the production exports.
