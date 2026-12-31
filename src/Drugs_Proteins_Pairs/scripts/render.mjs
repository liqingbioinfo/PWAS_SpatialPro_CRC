// Render the CRC hierarchy with the local figures/tree_radial.js.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { chromium } from "../../../../CRA_proteins_2026/src/Druggability_and_connectivity/druggability_plots/node_modules/playwright-core/index.mjs";

const here = path.dirname(fileURLToPath(import.meta.url));
const base = path.resolve(here, "../../../../CRA_proteins_2026/src/Druggability_and_connectivity/druggability_plots");
const out = path.resolve(here, "../figures");
const tree = JSON.parse(fs.readFileSync(path.join(out, "CRC_radial.json"), "utf8"));
const browser = await chromium.launch({channel: process.env.CRC_BROWSER || "chrome", headless: true});
try {
  const page = await browser.newPage({viewport: {width: 1280, height: 1280}});
  await page.setContent("<style>@page{size:1280px 1280px;margin:0}body{margin:0}svg{display:block;width:100%}</style>");
  await page.addScriptTag({path: path.join(base, "node_modules/d3/dist/d3.min.js")});
  await page.addScriptTag({path: path.join(out, "tree_radial.js")});
  const xml = await page.evaluate(data => {
    const colors = {3: "#2764be", 4: "#b75313", 5: "#00796e"};
    // CRC indication tags from Open Targets, independent of the all-indication tier.
    const crc = new Set(["BMS-986310","VORBIPIPRANT","MOLIBRESIB","INCB-057643"]);
    const drugs = data.children.flatMap(g => g.children);
    const displayNames = {
      "ZINC SULFATE, UNSPECIFIED FORM": "Zinc sulfate",
      "RQ-00000007 (ORAL)": "RQ-00000007",
      "ANTIHEMOPHILIC FACTOR, HUMAN RECOMBINANT": "Recombinant human factor VIII",
      "COAGULATION FACTOR IX (RECOMBINANT)": "Recombinant factor IX",
      "COAGULATION FACTOR IX HUMAN": "Human factor IX",
      "VON WILLEBRAND FACTOR HUMAN": "Human von Willebrand factor",
      "HUMAN IMMUNOGLOBULIN G": "Human immunoglobulin G",
      "BGC-20-1531 FREE BASE": "BGC-20-1531 (free base)",
      "REBMAB-100": "Rebmab-100"
    };
    for (const p of drugs) {
      p.value = p.Tier;
      p.name = displayNames[p.Drug] ?? (/\d/.test(p.Drug) || ["NADH","L-NAME"].includes(p.Drug)
        ? p.Drug : p.Drug[0] + p.Drug.slice(1).toLowerCase());
    }
    const stages = Object.keys(colors).map(k => {
      const rows = drugs.filter(p => p.Tier === Number(k));
      return rows.length ? [colors[k], rows[0].Stage + " (" + rows.length + ")"] : null;
    }).filter(Boolean);
    const svg = Tree(data, {
      width: 2400, height: 2400, margin: 535, ringFractions: [0, .62, 1],
      drugDepth: 2, drugColors: colors, stageLegend: stages,
      label: d => d.name, title: (d,n) => n.ancestors().reverse().map(a => a.data.name).join(" > ")
        + (d.Stage ? " | " + d.Stage + " | " + d.Stage_sources : ""),
      rootTitle: data.name, rootTitleFontSize: 31, rootTitleOffset: 22,
      fontFamily: "Arial, sans-serif", geneFontSize: 27, drugFontSize: 26,
      separation: (a,b) => (a.parent === b.parent ? 1 : 1.65) / a.depth,
      r: 13, labelOffset: 19, fill: "#243f57", stroke: "#688297", strokeWidth: 2.4,
      strokeOpacity: .62, labelFill: "#102739",
      legendFontSize: 25, pdfDownload: false,
      legendNotes: [{text:"CRC indication in source data"}]
    });
    document.body.append(svg);
    const leaves = [...svg.querySelectorAll("a")].filter(a => a.__data__.depth === 2);
    if (leaves.length !== drugs.length) throw Error("Missing drug labels");
    function highlight(t) {
      const b = t.getBBox();
      const rect = document.createElementNS(svg.namespaceURI, "rect");
      for (const [k,v] of Object.entries({x:b.x-4,y:b.y-1,width:b.width+8,height:b.height+2,
        rx:5,fill:"#ffe188",class:"crc-highlight"})) rect.setAttribute(k,v);
      if(t.hasAttribute("transform")) rect.setAttribute("transform",t.getAttribute("transform"));
      t.before(rect);
      t.setAttribute("stroke","none");
      t.setAttribute("fill","#162939");
    }
    highlight([...svg.querySelectorAll("text")].find(t=>t.textContent==="CRC indication in source data"));
    for (const a of leaves) {
      if (a.querySelector("circle").getAttribute("fill") !== colors[a.__data__.data.Tier])
        throw Error("Incorrect phase marker");
      const t = a.querySelector("text");
      const length = t.getComputedTextLength();
      if (length > 500) t.style.fontSize = (26 * 500 / length) + "px";
      if (crc.has(a.__data__.data.Drug)) highlight(t);
    }
    if(svg.querySelectorAll(".crc-highlight").length!==5) throw Error("Check CRC labels");
    const box = svg.getBoundingClientRect();
    for (const t of svg.querySelectorAll("text")) {
      if (/\*|unspecified form/i.test(t.textContent)) throw Error("Check label: " + t.textContent);
      if (getComputedStyle(t).fontWeight !== "400") throw Error("Unexpected bold label");
      const b = t.getBoundingClientRect();
      if (b.width && (b.left < 0 || b.top < 0 || b.right > box.right || b.bottom > box.bottom))
        throw Error("Clipped label: " + t.textContent);
    }
    return new XMLSerializer().serializeToString(svg);
  }, tree);
  fs.writeFileSync(path.join(out, "CRC_all.svg"), xml);
  await page.pdf({path: path.join(out, "CRC_all.pdf"), preferCSSPageSize:true, printBackground:true});
  for (const stem of process.argv.includes("--radial-only") ? [] : ["coverage","drugs_by_gene"]) {
    const source = fs.readFileSync(path.join(out, stem+".svg"),"utf8");
    const [,w,h] = source.match(/width="(\d+)" height="(\d+)"/);
    await page.setContent("<style>body{margin:0}svg{display:block}</style>"+source);
    await page.pdf({path:path.join(out,stem+".pdf"),width:w+"px",height:h+"px",printBackground:true});
  }
} finally {
  await browser.close();
}


