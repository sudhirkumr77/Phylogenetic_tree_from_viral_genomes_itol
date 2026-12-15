#!/usr/bin/env bash
# Whole-genome alignment -> keep columns real in all 45 seqs -> ML tree
# Run from the repo folder:  bash wg_tree.sh   (needs: conda activate wgtree)
set -euo pipefail
THREADS=2          # fixed on purpose: IQ-TREE -T AUTO spent ~13 of 15 min choosing threads
SEED=984853        # seed of the published run (wg_all45.log)

# 0. input integrity (committed file, so NCBI record updates cannot change the result)
md5sum -c inputs.md5
test "$(grep -c '^>' all_seqs.fasta)" = 45 || { echo "expected 45 sequences"; exit 1; }

# 1. align
mafft --auto --thread "$THREADS" all_seqs.fasta > wg.aln.fasta

# 2. Ns and any non-ACGT symbol -> gaps (trimAl only counts '-' as a gap)
sed '/^>/! s/[^ACGTacgt-]/-/g' wg.aln.fasta > wg.nogap.fasta

# 3. keep columns with a real base in 100% of sequences
trimal -in wg.nogap.fasta -out wg.all45.fasta -gt 1 -keepheader
COLS=$(seqkit stats -T wg.all45.fasta | awk 'NR==2{print $5/$4}')
echo "kept columns: $COLS (published run: 7590)"
if [ "$COLS" != 7590 ]; then
  echo "WARNING: MAFFT output differs from the original run (thread/version dependent)."
  echo "To reproduce the published tree exactly, skip steps 1-3 and use the committed wg.all45.fasta."
fi

# 4. ML tree (fixed seed and threads)
iqtree3 -s wg.all45.fasta -m MFP -B 1000 -alrt 1000 -T "$THREADS" -seed "$SEED" --prefix wg_all45
echo "tree: wg_all45.treefile  (original: GTR+F+I+R4, logL -168283.508)"
grep -E "Best-fit model|Log-likelihood of the tree" wg_all45.iqtree
