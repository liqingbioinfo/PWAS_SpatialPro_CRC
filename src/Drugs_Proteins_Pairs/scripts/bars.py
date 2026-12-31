"""Stacked bar plots in editable SVG format."""
from html import escape


def bars(path, title, data, legend, note):
    h = 145 + 28 * len(data)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="920" height="{h}" '
           f'viewBox="0 0 920 {h}" font-family="Arial, sans-serif" fill="#17324a">',
           '<rect width="100%" height="100%" fill="white"/>']

    def text(x, y, value, size=14, weight=400):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}">'
                   f'{escape(str(value))}</text>')

    def rect(x, y, width, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{width}" height="15" fill="{color}"/>')

    colors = ["#00796b", "#5486b6", "#b6c5d1"]
    text(24, 36, title, 23, 700)
    for i, item in enumerate(legend):
        rect(24 + i * 270, 56, 15, colors[i])
        text(46 + i * 270, 69, item)
    unit = 630 / max(sum(c) for c in data.values())
    for i, (label, counts) in enumerate(data.items()):
        y = 94 + i * 28
        text(24, y + 13, label, 14, 600)
        x = 165
        for count, color, key in zip(counts, colors, legend):
            svg.append(f'<g><title>{escape(key)} ({count})</title>')
            rect(x, y, count * unit, color)
            svg.append('</g>')
            x += count * unit
        text(x + 9, y + 13, sum(counts), 14, 600)
    text(24, h - 17, note, 13)
    path.write_text("\n".join(svg + ["</svg>"]), encoding="utf-8")


def plot(df, out):
    data = {}
    for group, label in [("pQTL PWAS", "Both"), ("PWAS", "PWAS only"), ("pQTL", "pQTL only")]:
        d = df[df["Discovery"] == group]
        clinical = d["Clinical or approved"].gt(0).sum()
        matched = d.Names.gt(0).sum()
        data[label] = [clinical, matched - clinical, len(d) - matched]
    bars(out / "coverage.svg", f"Drug evidence across {len(df)} CRC-associated proteins", data,
         ["Clinical or approved", "Other records only", "No match"],
         "Groups indicate discovery by pQTL, PWAS or both. Each gene is counted once.")
    d = df[df.Names.gt(0)].sort_values(["Clinical or approved", "Names", "Gene"],
                                       ascending=[False, False, True])
    data = {g: [a, c - a, n - c] for g, a, c, n in
            zip(d.Gene, d.Approved, d["Clinical or approved"], d.Names)}
    bars(out / "drugs_by_gene.svg", f"Distinct drug names linked to {len(d)} CRC-associated proteins", data,
         ["Approved", "Other clinical", "Experimental, stopped or other"],
         "Highest reported stage per gene and drug name. Includes complex and family records. Approval can be for any indication.")

