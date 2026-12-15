# Whole-genome phylogeny of two N-rich coronavirus consensus genomes (S94 duck, S92 grey heron)

Places two Illumina/EsViritu consensus genomes among 43 reference coronaviruses (alpha, beta, gamma, delta) with a maximum-likelihood tree of a whole-genome alignment trimmed to the columns that every genome covers.

- **S94**: duck, sample SK-3-06-25-E0133-FD, consensus built on NC_048214.1, 27,752 bp, 60.6% N (10,925 real bases)
- **S92**: grey heron, sample ZD-25-777-TS-BS-ZD-25-25-784-TS-BS, consensus built on LC364342.1 (UAE-HKU27), 26,131 bp, 36.7% N (16,530 real bases)
- 43 references: 8 alpha, 8 beta, 13 gamma, 14 delta (45 sequences in total, 8/8/14/15 per genus with S94 as gamma and S92 as delta)

Run everything in one working folder. The helper scripts in this repo are `root_tree.py`, `make_itol_files.py`, `make_labels.py` and `add_genus_bars.py`; `genome_genus.tsv` lists the genus of each of the 45 leaves.

## Prerequisites

Two programs do the heavy lifting and must be installed before you start:

| program | what it does here | version used | check |
|---|---|---|---|
| **MAFFT** | multiple alignment of the 45 whole genomes (step 5) | 7.526 | `mafft --version` |
| **IQ-TREE** | model selection (ModelFinder) and maximum-likelihood tree with 1000 UFBoot and SH-aLRT (step 8) | 3.1.4 (binary `iqtree3`) | `iqtree3 --version` |

Also needed: trimAl (step 7), seqkit, the NCBI `datasets` CLI (step 2 only), and Python 3 with biopython, pandas, openpyxl, lxml and pillow (steps 9-11). Everything installs from conda with `environment.yml` (see Step 0). If your IQ-TREE binary is called `iqtree2` or `iqtree`, use that name instead of `iqtree3`; other versions may give slightly different numbers.

## Reproducing this exactly

1. `conda env create -f environment.yml && conda activate wgtree`.
2. Start from the committed files, not a fresh NCBI download (GenBank records can be updated, and sequence order affects MAFFT). `md5sum -c inputs.md5` checks the input `all_seqs.fasta`; `md5sum -c published_intermediates.md5` checks `wg.aln.fasta`, `wg.nogap.fasta` and `wg.all45.fasta` from the published run (a rerun overwrites them, so check before rerunning).
3. Full rerun: `bash wg_tree.sh` (steps 5-8, 2 threads, fixed seed). Tree step only, on the committed trimmed alignment: `iqtree3 -s wg.all45.fasta -m MFP -B 1000 -alrt 1000 -T 2 -seed 984853 --prefix wg_all45`.
4. Published run (log `wg_all45.log`): 45 sequences x 7,590 columns, GTR+F+I+R4, logL -168,283.508, tree length 10.155, seed 984853.
5. MAFFT is not guaranteed to give the identical alignment on every machine or thread count. An earlier run of the same pipeline gave 7,602 columns (seed 690962, logL -168,556.989, tree length 10.133); its tree has the same topology (Robinson-Foulds distance 0) with slightly different branch lengths and supports. If your column count differs from 7,590, compare topology, not decimals, or use the committed `wg.all45.fasta`.
6. `-T AUTO` is not used: it spent about 12 s (up to 13 min in another run) choosing threads. Supports can still vary slightly between thread counts.

## Step 0: Environment (once)

```bash
conda create -n phylo --override-channels -c conda-forge -c bioconda \
  ncbi-datasets-cli seqkit mafft trimal iqtree biopython pandas openpyxl lxml pillow -y
conda activate phylo
mafft --version; trimal --version; seqkit version; iqtree3 --version
```

`--override-channels` avoids conda's Terms-of-Service error on the default Anaconda channels. The original run used IQ-TREE 3.1.4 (command `iqtree3`; if your install calls it `iqtree2`, use that name below) and MAFFT 7.526.

## Step 1: Accession list (43 references)

Type the list directly in the shell (no hidden Windows characters) and add the `.1` version with `sed`.

```bash
cat > accessions.txt <<'EOF'
MT955604
OZ470518
LC922663
QB148670
PZ371019
OR960570
OQ297712
QB399380
MZ413341
PV730382
PV533968
OQ297692
PQ869634
PX775823
QB399381
OK067319
QB081633
KR902510
OR346994
PZ113107
OQ095389
NC_046965
NC_048214
NC_010646
NC_016995
NC_016994
NC_016993
NC_016992
OR208630
MW345814
PV544238
PX204799
OL311152
PP397109
LC364343
LC364344
PZ113112
LC364342
JF705860
OR208629
PQ536709
PQ821724
MW436465
EOF

sed 's/$/.1/' accessions.txt > acc_v1.txt
wc -l acc_v1.txt              # 43
head -3 acc_v1.txt | cat -A   # MT955604.1$   (no ^M)
```

## Step 2: Download the reference genomes

```bash
datasets download virus genome accession --inputfile acc_v1.txt \
  --include genome --filename selected_refs.zip
unzip -o selected_refs.zip -d selected_refs
seqkit stats selected_refs/ncbi_dataset/data/genomic.fna      # 43 sequences
```

## Step 3: Extract the two consensus genomes

Adjust the input file names to yours.

```bash
seqkit grep -p "NC_048214.1_SK-3-06-25-E0133-FD_S94_consensus" \
  SK-3-06-25-E0133-FD_S94_final_consensus.fasta > consensus_S94.fasta
seqkit grep -p "LC364342.1_ZD-25-777-TS-BS-ZD-25-25-784-TS-BS_S92_consensus" \
  ZD-25-777-TS-BS-ZD-25-25-784-TS-BS_S92_final_consensus.fasta > consensus_S92.fasta
seqkit stats consensus_S94.fasta consensus_S92.fasta          # 27,752 bp and 26,131 bp
```

Check against the EsViritu reports: the non-N bases of S94 should match exactly (10,925) and S92 within a few bases.

## Step 4: Combine all genomes (keep the full headers)

```bash
cat selected_refs/ncbi_dataset/data/genomic.fna consensus_S94.fasta consensus_S92.fasta > all_seqs.fasta
seqkit stats all_seqs.fasta
```

Expected: 45 sequences, sum_len 1,256,414, min 25,966, avg 27,920.3, max 31,686.
The leaf names in all later files are the first word of these headers (`MT955604.1`, ..., `NC_048214.1_SK-3-06-25-E0133-FD_S94_consensus`, `LC364342.1_ZD-25-777-TS-BS-ZD-25-25-784-TS-BS_S92_consensus`).

## Step 5: Align the whole genomes (MAFFT)

```bash
mafft --auto --thread 2 all_seqs.fasta > wg.aln.fasta
```

About 20 minutes on a laptop. MAFFT chose FFT-NS-2. The alignment can differ slightly with the thread count (two runs gave 7,590 and 7,602 kept columns after step 7; the published run is 7,590), so keep `wg.aln.fasta` with your results. The Ns in the consensus genomes are not a problem for MAFFT (it reports them as ambiguous characters).

## Step 6: Turn Ns (and any non-ACGT symbol) into gaps

trimAl only counts `-` as a gap, so Ns would otherwise count as real bases and nothing would be trimmed.

```bash
sed '/^>/! s/[^ACGTacgt-]/-/g' wg.aln.fasta > wg.nogap.fasta
```

## Step 7: Keep only columns that every genome covers (trimAl)

```bash
trimal -in wg.nogap.fasta -out wg.all45.fasta -gt 1 -keepheader
seqkit stats -a wg.all45.fasta
```

`-gt 1` keeps only columns with a real base in 100% of the sequences. Published run: 45 sequences x 7,590 columns, no gaps.
This removes most of the alignment (S94 has only 10,925 real bases), and what is left is mostly the conserved polymerase region. For a less strict version use `-gt 0.9` or `-gt 0.5`; the placements of S94 and S92 were the same for 45/45, 90% and 50% occupancy in an earlier run.

## Step 8: Maximum-likelihood tree (IQ-TREE)

```bash
iqtree3 -s wg.all45.fasta -m MFP -B 1000 -alrt 1000 -T 2 -seed 984853 --prefix wg_all45
```

- `-m MFP`: ModelFinder (built into IQ-TREE) tests the DNA models and picks the best by BIC
- `-B 1000`: 1000 ultrafast bootstraps; `-alrt 1000`: 1000 SH-aLRT replicates
- `-T AUTO` spent about 13 of the 15 minutes choosing the thread count (it picked 2 or 3); the tree search itself is much shorter. Use `-T 2`.

Published run (IQ-TREE 3.1.4):

| item | value |
|---|---|
| alignment | 45 sequences, 7,590 columns |
| constant sites | 1,567 (20.6%) |
| parsimony-informative sites | 5,778 |
| best model | GTR+F+I+R4 (BIC) |
| log-likelihood | -168,283.508 |
| total tree length | 10.155 |

Files that matter: `wg_all45.treefile` (the ML tree; two support values per node, `SH-aLRT/UFBoot`), `wg_all45.iqtree` (report), `wg_all45.contree` (bootstrap consensus), `wg_all45.mldist` (ML distances).
Upload `wg_all45.treefile`, not the `.iqtree` report, to iTOL.

44 of 45 sequences fail IQ-TREE's base-composition chi-square test. This is expected when four genera are compared and is a limit of the model.

## Step 9: Root the tree

```bash
python root_tree.py wg_all45.treefile genome_genus.tsv wg_all45_rooted.nwk
```

The script puts the root in the middle of the stem branch of the alpha+beta clade (16 leaves) versus gamma+delta (29 leaves), keeps the UFBoot value only, and leaves branch lengths and supports on their original branches.

**This rooting is a choice, not an outgroup result.** It follows genus classification and the RdRp-protein tree. Midpoint rooting would split delta from everything else on its very long stem (about 0.73), probably an artefact. A torovirus or similar outgroup is the proper fix.

## Step 10: iTOL annotation files

Genus per leaf comes from `genome_genus.tsv` (taken from the `genome_genus` sheet).

```bash
python make_itol_files.py wg_all45_rooted.nwk genome_genus.tsv S94 S92
# writes itol_branch_colors.txt and itol_colorstrip_genus.txt
```

- `itol_branch_colors.txt` (TREE_COLORS): each genus as a clade (`leafA|leafB clade`), S94 and S92 branches yellow. For branch/clade lines the style must be `normal` or `dashed` (`bold` is only for label lines). The script stops if a genus is not a single clade, which happens when the tree is not rooted as in step 9.
- `itol_colorstrip_genus.txt` (DATASET_COLORSTRIP): optional strip, one row per leaf.

Labels file (`LABELS`, tab-separated `leaf_id<TAB>display label`):

- Start from a hand-edited `itol_labels.txt` (shortened names; the two queries labelled `NIHSAD_..._consensus_<accession>`).
- Append `/host/country/year` from the `Compiled` sheet:

```bash
python make_labels.py itol_labels.txt SHEET_select_corona_compiled.xlsx itol_labels_host_country_year.txt
```

Edit the `QUERY` text in `make_labels.py` for the host, country and year of your own samples.

In iTOL:
1. Upload `wg_all45_rooted.nwk` (already rooted, no manual reroot needed; support values are UFBoot only).
2. Drag in `itol_labels_host_country_year.txt` and `itol_branch_colors.txt` (and the colour strip if wanted).
3. Dataset files are matched on the leaf IDs in the tree, never on the display labels. The first column of every file must be the raw leaf ID.
4. Do not use `itol_branch_colors.txt` on the unrooted `wg_all45.treefile`: gamma is not a single clade on that rooting and branches come out half coloured.

## Step 11: Genus bars on the exported figure

In iTOL export the tree as SVG, then add a coloured bar with the genus name to the right of the labels:

```bash
python add_genus_bars.py tree_from_itol.svg genome_genus.tsv tree_with_genus_bars.svg
```

The bar colours are the branch colours. The script uses Liberation Sans for text widths (edit `FONT` if you use another font).

## Results (original run)

- S94 groups in the gamma clade next to PQ821724 (UFBoot 96); its neighbours PQ536709, NC_048214.1 and PQ821724 are weakly resolved (48 and 38). By ML distance the closest reference is PQ536709 (0.047).
- S92 sits in the delta clade with the UAE-HKU27/28/29, OL311152, PP397109 and PZ113112 group (100); inside it S92 is not resolved to one sister (closest by ML distance: LC364343.1 and LC364344.1, 0.040).
- The same placements are found in the RdRp-protein tree (see `steps.md`).

## Caveats

- Deep branches are saturated (the branch carrying delta is about 0.73 long), so the order in which the four genera join in this tree is not reliable (here delta joins alpha+beta before gamma, unlike the RdRp tree). Use the tree for placement inside each genus, not for relationships between genera.
- Rooting is by assumption (step 9).
- ML distances are substitutions per site over the 7,590 shared columns; they are not whole-genome identities.
- The consensus genomes were built on a related reference, which can bias placement toward that reference.
