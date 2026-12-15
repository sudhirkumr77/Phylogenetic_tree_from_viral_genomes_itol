#!/usr/bin/env python3
"""Add a coloured bar + genus name to the right of the labels of an iTOL SVG export.

usage: add_genus_bars.py tree_from_itol.svg genome_genus.tsv out.svg
- leaves are matched to genera by the accession at the start of each label
  (labels of the query genomes must contain the tags S94 / S92, edit QUERY below)
- needs: lxml, pillow (Liberation Sans fonts, or change FONT paths)
"""
import re, sys
from lxml import etree
from PIL import ImageFont

svg_in, genus_file, svg_out = sys.argv[1:4]
QUERY = ["S94", "S92"]
FONT = "/usr/share/fonts/truetype/liberation/LiberationSans-%s.ttf"
NS = "http://www.w3.org/2000/svg"
COL = {"Alphacoronavirus": "#6a9bd1", "Betacoronavirus": "#79b473",
       "Gammacoronavirus": "#e08a4b", "Deltacoronavirus": "#b07cc6"}

genus = {}
for l in open(genus_file):
    p = l.rstrip("\n").split("\t")
    if p[0] == "ID":
        continue
    key = next((q for q in QUERY if q in p[0]), p[0])
    genus[key] = p[1]

tree = etree.parse(svg_in); root = tree.getroot(); main = root[0]
reg, bold30 = ImageFont.truetype(FONT % "Regular", 20), ImageFont.truetype(FONT % "Bold", 30)
lab32 = ImageFont.truetype(FONT % "Bold", 32)

rows = []
for tx in main.iter(f"{{{NS}}}text"):
    s, y, x = tx.text, float(tx.get("y")), float(tx.get("x"))
    key = next((q for q in QUERY if q in s), None) or re.match(r"([A-Z]+_?\d+\.\d+)", s).group(1)
    font = bold30 if tx.get("font-size") == "30" else reg
    rows.append((genus[key], y, x + font.getlength(s)))

barx, barw = max(r[2] for r in rows) + 30, 22
g = etree.SubElement(main, f"{{{NS}}}g", id="genusBars")
need = 0
for name, colour in COL.items():
    ys = [y for gg, y, _ in rows if gg == name]
    top, bot = min(ys) - 20, max(ys) + 5
    etree.SubElement(g, f"{{{NS}}}rect", x=str(barx), y=str(top), width=str(barw),
                     height=str(bot - top), fill=colour, stroke="none")
    t = etree.SubElement(g, f"{{{NS}}}text", x=str(barx + barw + 16), y=str((top + bot) / 2 + 11),
                         fill="#000000", **{"font-family": "Arial", "font-weight": "bold",
                                            "font-size": "32", "text-anchor": "start"})
    t.text = name
    need = max(need, barx + barw + 16 + lab32.getlength(name))

# widen the canvas if the bars fall outside it
m = re.search(r"scale\(([\d.]+)", main.get("transform")); k = float(m.group(1))
tr = float(re.search(r"translate\(([\d.]+)", main.get("transform")).group(1))
w = float(root.get("width"))
if tr + k * need + 20 > w:
    w = round(tr + k * need + 20, 1)
    root.set("width", str(w)); vb = re.split(r"[ ,]+", root.get("viewBox"))
    root.set("viewBox", f"0,0,{w},{vb[3]}")
tree.write(svg_out, xml_declaration=True, encoding="UTF-8")
