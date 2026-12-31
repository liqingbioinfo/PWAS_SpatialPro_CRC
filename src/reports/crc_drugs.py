"""Run from the CRC checkout with sibling CRA_proteins_2026 and M6 data."""
from pathlib import Path
import sys
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root.parent / "CRA_proteins_2026/src/Druggability_and_connectivity"))
import drugs as cra

source = root / "results/CRC_ACAT_258EUR_17Multi_gene_support.csv"
out = root / "results/Drugs_20261229"
follow = root / "data/pwas_cross_cohort_meta/final_15496202_15496189/followup/slurm_15535118"
q = pd.read_csv(source)
assert q.protein.is_unique and q.either.equals(q.coloc | q.smr)
Q = set(q.protein)
qs = set(q.loc[q.either, "protein"])
W = set()
for ancestry in ("EUR", "Multi"):
    w = pd.read_csv(root / f"data/pwas_cross_cohort_meta/PWAS_CauchyMeta.{ancestry}.csv")
    W.update(w.loc[w.META_P < .05 / len(w), "genename"])
assert (len(Q), len(W), len(Q & W), len(Q | W)) == (34, 47, 18, 63)

# Use independent PWAS follow-up, not lead-variant flags copied to the PWAS sheet.
tests = []
for c in sorted(follow.glob("*/*/coloc/*.coloc.csv")):
    panel = c.parents[1]
    a = pd.read_csv(c)[["gene_name", "coloc_PP.H4.abf"]]
    b = pd.read_csv(panel / "smr/smr_heidi_results.tsv", sep="\t")
    assert set(b.gene_name) <= set(a.gene_name)
    t = a.merge(b[["gene_name", "p_SMR", "p_HEIDI"]], how="left", validate="1:1")
    t["panel"] = panel.relative_to(follow).as_posix()
    tests.append(t)
t = pd.concat(tests, ignore_index=True)
print(len(t), t.p_SMR.count(), set(t.gene_name)^W, flush=True)
assert set(t.gene_name) == W and len(t) == 79
t["coloc"] = t["coloc_PP.H4.abf"] > .8
t["SMR_cutoff"] = .05 / t.p_SMR.count()
t["SMR_HEIDI"] = (t.p_SMR < t.SMR_cutoff) & (t.p_HEIDI > .05)
ws = set(t.loc[t.coloc | t.SMR_HEIDI, "gene_name"])
genes = pd.DataFrame({"Gene": sorted(Q | W)})
groups = {"pQTL": Q, "PWAS": W, "Both": Q & W, "Union": Q | W,
          "Supported pQTL": qs, "Supported PWAS": ws,
          "Supported both": qs & ws, "Supported union": qs | ws}
for name, symbols in groups.items():
    genes[name] = genes.Gene.isin(symbols)
rows = cra.records(cra.DRUGS, genes.Gene)
summary, pairs = cra.summarize(genes, rows)
strict = rows[rows["Single clinical"] & rows["Explicit action"] & ~rows["Withdrawal flag"]]
summary["Clinical action"] = summary.Gene.isin(strict.Gene)
counts = []
for name, symbols in groups.items():
    p = pairs[pairs.Gene.isin(symbols)]
    counts.append([name, len(symbols), p.Gene.nunique(), p.Drug.nunique(), len(p),
                   *[p.loc[p.Tier >= n, "Gene"].nunique() for n in (2, 3, 5)],
                   len(symbols & set(strict.Gene))])
coverage = pd.DataFrame(counts, columns=["Set", "Proteins", "Matched", "Drug names", "Pairs",
                                         "Clinical+", "Phase II+", "Approved", "Clinical action"])
out.mkdir(parents=True, exist_ok=True)
for name, table in dict(coverage=coverage, genes=summary, gene_drug_pairs=pairs,
                        clinical_pairs=pairs[pairs.Tier >= 2], source_records=rows,
                        clinical_action_records=strict, pwas_followup=t).items():
    table.to_csv(out / (name + ".csv"), index=False, encoding="utf-8-sig")
print(coverage.to_string(index=False))
print(summary.loc[summary.Names > 0, ["Gene","Names","Highest stage","Supported union","Clinical action"]].to_string(index=False))
