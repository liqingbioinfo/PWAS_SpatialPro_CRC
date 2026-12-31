"""Build the CRC supplement and CRA-style figures from the matched release."""
import sys
import subprocess
import textwrap
from pathlib import Path
import pandas as pd
import pypdfium2 as pdf
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter
import radial
import bars

dest = Path(__file__).resolve().parents[1]
cra = dest.parents[2] / "CRA_proteins_2026"
sys.path.insert(0, str(cra / "src/Druggability_and_connectivity"))
from supplement import formatted

def data(name, **kwargs):
    return pd.read_csv(radial.RESULTS / (name + ".csv"), keep_default_na=False, **kwargs)

g, pairs, coverage = data("genes"), data("gene_drug_pairs"), data("coverage")
raw = data("source_records", dtype=str)
raw["Tier"] = raw.Tier.astype(int)
assert len(g) == g.Gene.nunique() == 63 and g.Names.sum() == len(pairs) == 343
assert set(zip(raw.Gene, raw.Drug)) == set(zip(pairs.Gene, pairs.Drug))
assert len(raw) == 408 and set(raw.Gene) == set(g.loc[g.Names > 0, "Gene"])
g["Discovery"] = ["pQTL PWAS" if r.Both else "pQTL" if r.pQTL else "PWAS"
                  for r in g.itertuples()]
g["Phase II+"] = g.Gene.map(pairs[pairs.Tier >= 3].Gene.value_counts()).fillna(0).astype(int)
template = cra / "results/GWAS_lead_variants/Pooled_ACAT/Drugs/outputs/20261229/SupplementaryTables_20261229.xlsx"
ref = load_workbook(template, read_only=True)
headers = next(ref["Drugs"].values)
ref.close()
drugs = pd.DataFrame([formatted(r) for r in raw.to_dict("records")], columns=headers)
book = Workbook()
book.remove(book.active)

def sheet(name, frame, widths, freeze="B2"):
    s = book.create_sheet(name)
    assert len(widths) == len(frame.columns)
    s.sheet_view.showGridLines = False
    s.sheet_view.zoomScale = 85
    s.sheet_properties.pageSetUpPr.fitToPage = True
    s.page_setup.orientation = "landscape"
    s.page_setup.fitToWidth, s.page_setup.fitToHeight = 1, 0
    s.print_title_rows = "1:1"
    s.freeze_panes = freeze
    s.sheet_properties.tabColor = "00796B" if name in ["Drugs","Proteins"] else "416785"
    for j,w in enumerate(widths,1):
        s.column_dimensions[get_column_letter(j)].width = w
    for i,values in enumerate([list(frame.columns), *frame.itertuples(index=False,name=None)],1):
        lines = 1
        for j,(v,w) in enumerate(zip(values,widths),1):
            c = s.cell(i,j,v)
            if isinstance(v,str):
                c.data_type = "s"
                lines = max(lines,len(textwrap.wrap(v, max(6,int(w*.83)-3))))
            c.font = Font(name="Calibri",size=11,bold=i==1 or j==1,
                          color="FFFFFF" if i==1 else "173650")
            c.fill = PatternFill("solid",fgColor="173650" if i==1 else
                                 "D7F0EA" if v is True else "EFF5F8" if i%2==0 else "FFFFFF")
            c.alignment = Alignment(vertical="center",wrap_text=True,
                                    horizontal="center" if isinstance(v,(int,bool)) else "left")
        s.row_dimensions[i].height = min(405,max(52 if i==1 else 24,lines*16+8))
    if name != "Methods":
        s.auto_filter.ref = s.dimensions

sheet("Drugs", drugs, [18,15,23,38,43,29,22,65,21,19,29,22,25], "C2")
sheet("Proteins", g[["Gene","Discovery","Names","Clinical or approved","Phase II+","Approved",
                     "Highest stage","Single clinical","Single approved","Clinical action",
                     "Supported pQTL","Supported PWAS","Supported union"]],
      [17,20,14,20,16,16,31,18,18,18,18,18,18])
sheet("Coverage",coverage,[26,15,15,17,13,16,16,16,19])
sheet("Pairs",pairs,[17,44,10,30,35,48,14,17,19,18,14,18,16],"C2")
sheet("Record index",pd.DataFrame({"Drugs row":raw.index+2,"Gene":raw.Gene,"Drug":raw.Drug,
      "Source row":raw["Excel row"].astype(int),"Original target":raw.Genes,"Scope":raw.Scope,
      "Max phase":raw["Max Phase"],"Action":raw.Action,"Withdrawal flag":raw["Withdrawal flag"]=="True"}),
      [16,16,44,16,48,24,32,45,19],"C2")
notes = [
    ("Population","34 ACAT lead-variant pQTL proteins and 47 Bonferroni-significant PWAS proteins overlap at 18 symbols. All 63 appear in Proteins."),
    ("Source","Proteins_Drugs_20261229_scispaCy.xlsx, ChEMBL_DB_TTD_OpenTargets. Record index links Drugs rows to original Excel rows."),
    ("Matching","Exact symbols after splitting Genes at semicolons or vertical bars. Families and complexes included. No match means no record under that symbol."),
    ("Counts","Drugs retains source records and repeated indications. Pairs uses the highest tier per protein and trimmed uppercase drug name. Names can include aliases. Counts on Proteins refer to drug names."),
    ("Stage","Tiers 0–5 denote stopped, experimental or other, early or unspecified clinical, phase II, phase III or registration, and approved or phase IV. Mixed phases use the higher phase. Clinical+ includes tier 2 and above."),
    ("Interpretation","Stage applies to any indication. Cancer indication uses keywords in combined text. The NCI flag is independent. Clinical and cancer flags on one record do not establish a cancer-specific stage or CRC efficacy."),
    ("Single and action","Single excludes family, complex and interaction records. Clinical action requires a single-symbol clinical record with a CRA pharmacological action and no withdrawal flag on that row. Pooled actions may come from a different stage."),
    ("Support","pQTL uses the ACAT either flag. PWAS requires PP.H4 > 0.8 or SMR P < 0.05/59 and HEIDI P > 0.05 in any follow-up panel. Supported both requires both analyses to qualify independently."),
    ("Long text","Select a cell in the formula bar to read long synonyms and indications beyond the Excel row-height limit.")]
sheet("Methods",pd.DataFrame(notes,columns=["Topic","Definition and source"]),[25,110])
path = dest / "CRC_Drug_Protein_Supplementary.xlsx"
book.save(path)
check = load_workbook(path,read_only=True,data_only=True)
for table,expected in [("Drugs",drugs),("Proteins",g[["Gene"]]),("Pairs",pairs)]:
    actual = list(check[table].values)[1:]
    assert len(actual) == len(expected)
    for a,b in zip(actual,expected.itertuples(index=False,name=None)):
        assert tuple("" if v is None else v for v in a[:len(b)]) == b
check.close()
radial.prepare()
bars.plot(g,radial.OUT)
subprocess.run([sys.argv[1] if len(sys.argv)>1 else "node",str(dest/"scripts/render.mjs")],check=True)
for stem in ["coverage","drugs_by_gene","CRC_all"]:
    with pdf.PdfDocument(str(radial.OUT/(stem+".pdf"))) as doc:
        assert len(doc)==1
        doc[0].render(scale=300/72).to_pil().save(radial.OUT/(stem+".png"),dpi=(300,300))
print(path)
