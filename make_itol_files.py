#!/usr/bin/env python3
"""Make the iTOL annotation files for the ROOTED tree.

usage: make_itol_files.py wg_all45_rooted.nwk genome_genus.tsv QUERY_TAG [QUERY_TAG ...]
  e.g. make_itol_files.py wg_all45_rooted.nwk genome_genus.tsv S94 S92

writes: itol_branch_colors.txt   (genus clades coloured + query branches yellow)
        itol_colorstrip_genus.txt (optional colour strip)
- each genus is written as 'leafA|leafB clade' (iTOL colours the MRCA clade)
- the script checks that every pair marks exactly that genus; it stops if not
  (this happens when the tree is not rooted as in root_tree.py)
- needs: biopython
"""
import sys
from Bio import Phylo

tree_file, genus_file = sys.argv[1:3]
tags = sys.argv[3:]
genus = dict(l.rstrip("\n").split("\t")[:2] for l in open(genus_file))
genus.pop("ID", None)
COL = {"Alphacoronavirus": ("#6a9bd1", "Alpha"), "Betacoronavirus": ("#79b473", "Beta"),
       "Gammacoronavirus": ("#e08a4b", "Gamma"), "Deltacoronavirus": ("#b07cc6", "Delta")}

t = Phylo.read(tree_file, "newick")
leaves = [x.name for x in t.get_terminals()]
missing = [l for l in leaves if l not in genus]
if missing:
    sys.exit(f"leaves without a genus: {missing}")

lines = ["TREE_COLORS", "SEPARATOR TAB", "DATA"]
for g, (colour, short) in COL.items():
    members = {l for l in leaves if genus[l] == g}
    clade = t.common_ancestor(list(members))
    tips = [x.name for x in clade.get_terminals()]
    if set(tips) != members:
        sys.exit(f"{g} is not a single clade on this tree")
    a, b = tips[0], tips[-1]
    if {x.name for x in t.common_ancestor(a, b).get_terminals()} != members:
        sys.exit(f"pair for {g} does not span the clade")
    lines.append(f"{a}|{b}\tclade\t{colour}\tnormal\t3")
    print(f"{short}: {len(members)} leaves  {a} | {b}")
for l in leaves:
    if any(tg in l for tg in tags):
        lines.append(f"{l}\tbranch\t#ffd400\tnormal\t6")   # style must be normal/dashed
open("itol_branch_colors.txt", "w").write("\n".join(lines) + "\n")

strip = ["DATASET_COLORSTRIP", "SEPARATOR TAB", "DATASET_LABEL\tGenus", "COLOR\t#888888",
         "COLOR_BRANCHES\t0", "STRIP_WIDTH\t30", "BORDER_WIDTH\t0", "SHOW_STRIP_LABELS\t0",
         "LEGEND_TITLE\tGenus", "LEGEND_SHAPES\t1\t1\t1\t1",
         "LEGEND_COLORS\t" + "\t".join(c for c, _ in COL.values()),
         "LEGEND_LABELS\t" + "\t".join(s for _, s in COL.values()), "DATA"]
for l in leaves:
    c, s = COL[genus[l]]
    strip.append(f"{l}\t{c}\t{s}")
open("itol_colorstrip_genus.txt", "w").write("\n".join(strip) + "\n")
