# Whole-genome coronavirus phylogeny for N-rich consensus genomes

This repository reproduces the whole-genome maximum-likelihood tree used to place two coronavirus consensus genomes, S94 (duck) and S92 (grey heron), among 43 NCBI reference genomes covering alpha-, beta-, gamma- and deltacoronaviruses. Both consensus genomes are N-rich (60.6% and 36.7% N), so the alignment is trimmed to the 7,590 columns that have a real base in all 45 sequences before IQ-TREE (GTR+F+I+R4, 1000 UFBoot and SH-aLRT). The tree is used to place each genome within its genus only. Deep branches between genera are saturated and the root is set by assumption, not by an outgroup.

**Start with `steps_whole_genome_tree.md`.**

## Prerequisites
MAFFT 7.526 and IQ-TREE 3.1.4 (`iqtree3`), plus trimAl, seqkit and Python 3. `conda env create -f environment.yml`.

## Quick run
```bash
md5sum -c inputs.md5
bash wg_tree.sh
```

## Contents
| path | what |
|---|---|
| `steps_whole_genome_tree.md` | full step-by-step protocol |
| `wg_tree.sh` | steps 5-8: MAFFT, N to gap, trimAl, IQ-TREE |
| `all_seqs.fasta` | input: 45 genomes (43 references + 2 consensus) |
| `wg.aln.fasta`, `wg.nogap.fasta`, `wg.all45.fasta` | published-run intermediates (`published_intermediates.md5`) |
| `results/` | `wg_all45.treefile`, run log, rooted tree |
| `root_tree.py`, `make_itol_files.py`, `make_labels.py`, `add_genus_bars.py`, `genome_genus.tsv` | rooting, iTOL files, labels, genus bars |
| `itol/` | iTOL annotation files used for the figure |
| `figures/` | final tree figure with genus bars |
| `SHEET_select_corona.xlsx` | curated reference sheet (source of labels) |
