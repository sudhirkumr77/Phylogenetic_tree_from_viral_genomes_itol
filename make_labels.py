#!/usr/bin/env python3
"""Append /host/country/year to the iTOL labels file.

usage: make_labels.py itol_labels.txt metadata.xlsx out.txt
- itol_labels.txt : LABELS file, 'leaf_id<TAB>display label' (edited by hand, see steps)
- metadata.xlsx   : sheet 'Compiled' with Accession, Host, Country (or Geo_Location), Collection_Date
- the query genomes are labelled by hand in QUERY below (edit host/country/year)
- missing values are written as NA
- needs: pandas, openpyxl
"""
import re, sys
import pandas as pd

labels_in, xlsx, out = sys.argv[1:4]
QUERY = {  # tag in leaf id -> text added after the label
    "S94": "NIHSAD_SK-3-06-25-E0133-FD_S94_consensus_NC_048214.1/Gidden_duck/India/2025",
    "S92": "NIHSAD_ZD-25-777-TS-BS-ZD-25-25-784-TS-BS_S92_consensus_LC364342.1/Grey_heron/India/2025",
}
def clean(x):
    return "NA" if pd.isna(x) or not str(x).strip() else re.sub(r"[^A-Za-z0-9\-]+", "_", str(x).strip()).strip("_")

d = pd.read_excel(xlsx, sheet_name="Compiled")
d = d[d["Accession"].notna()]
meta = {}
for _, r in d.iterrows():
    cd = r["Collection_Date"]
    year = "NA" if pd.isna(cd) else re.match(r"(\d{4})", str(cd)).group(1)
    country = r["Country"] if not pd.isna(r["Country"]) else r["Geo_Location"]
    meta[str(r["Accession"]).strip()] = (clean(r["Host"]), clean(country), year)

lines = []
for line in open(labels_in).read().splitlines():
    p = line.split("\t")
    if len(p) < 2 or p[0] in ("LABELS", "DATA") or line.startswith("SEPARATOR"):
        lines.append(line); continue
    tag = next((q for q in QUERY if q in p[0]), None)
    if tag:
        lines.append(f"{p[0]}\t{QUERY[tag]}")
    else:
        h, c, y = meta[p[0].split(".")[0]]
        lines.append(f"{p[0]}\t{p[1]}/{h}/{c}/{y}")
open(out, "w").write("\n".join(lines) + "\n")
