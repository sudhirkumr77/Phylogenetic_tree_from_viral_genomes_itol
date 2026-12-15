#!/usr/bin/env python3
"""Root an IQ-TREE tree on the stem of the alpha+beta clade (alpha+beta vs gamma+delta).

usage: root_tree.py wg_all45.treefile genome_genus.tsv wg_all45_rooted.nwk

- keeps only the UFBoot value when IQ-TREE wrote 'SH-aLRT/UFBoot' on the nodes
- puts the root in the middle of the alpha+beta stem branch (two-sided root)
- support values stay on their original branches
- needs: biopython
"""
import re, sys
from io import StringIO
from Bio import Phylo

tree_file, genus_file, out_file = sys.argv[1:4]
genus = dict(l.rstrip("\n").split("\t")[:2] for l in open(genus_file))
genus.pop("ID", None)

s = open(tree_file).read().strip()
s = re.sub(r"\)([\d.]+)/([\d.]+):", r")\2:", s)         # keep UFBoot only
t = Phylo.read(StringIO(s), "newick")

# undirected edge list: edge data = (branch length, support)
adj, data, names = {}, {}, {}
def walk(c, p):
    adj.setdefault(id(c), {})
    names[id(c)] = c.name if c.is_terminal() else None
    if p is not None:
        adj[id(c)][id(p)] = None; adj.setdefault(id(p), {})[id(c)] = None
        data[frozenset((id(c), id(p)))] = (c.branch_length or 0.0, c.confidence)
    for ch in c.clades:
        walk(ch, c)
walk(t.root, None)

# the node whose leaves are exactly the alpha + beta sequences
ab_leaves = {k for k, g in genus.items() if g in ("Alphacoronavirus", "Betacoronavirus")}
ab = [c for c in t.get_nonterminals() if c is not t.root
      and {x.name for x in c.get_terminals()} == ab_leaves]
if len(ab) != 1:
    sys.exit("alpha+beta is not a single clade in this tree: choose another rooting")
ab = ab[0]
path = t.get_path(ab)
parent = path[-2] if len(path) > 1 else t.root
u, v = id(ab), id(parent)
bl, conf = data[frozenset((u, v))]

def build(n, frm):
    kids = [m for m in adj[n] if m != frm]
    if not kids:
        return names[n]
    parts = []
    for m in kids:
        b, cf = data[frozenset((n, m))]
        sub = build(m, n)
        if len(adj[m]) > 1:                                  # internal node
            sub += f"{cf:g}" if cf is not None else ""
        parts.append(f"{sub}:{b:.10f}")
    return "(" + ",".join(parts) + ")"

nwk = f"({build(u, v)}{conf:g}:{bl/2:.10f},{build(v, u)}:{bl/2:.10f});"
open(out_file, "w").write(nwk + "\n")

r = Phylo.read(StringIO(nwk), "newick")
print("root children (leaves):", [len(c.get_terminals()) for c in r.root.clades])
