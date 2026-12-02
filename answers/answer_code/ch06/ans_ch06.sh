#!/bin/bash
# Answer code for Chapter 6 review questions 10, 11 and 12 (shell + small R/Python helpers).
# Run from the data directory:
#   cd /home/claude/book/data && bash /home/claude/book/new/answer_code/ch06/ans_ch06.sh
# All work happens in a temporary directory; nothing is written to data/.
# Needs: muscle 5, mafft, iqtree2, R (ape, phangorn), Python (Biopython). Runtime ~1.5 min.
set -euo pipefail
W=$(mktemp -d)
cp vertebrate_globins.fasta human_proteins.fasta "$W"
cd "$W"

echo "== Q11: add human delta (NP_000510.1) and gamma-1 (NP_000550.2) globins"
awk '/^>/ {p = ($1 == ">NP_000510.1" || $1 == ">NP_000550.2")} p' human_proteins.fasta |
  sed -e 's/^>NP_000510.1.*/>Homo_sapiens_HBD NP_000510.1/' \
      -e 's/^>NP_000550.2.*/>Homo_sapiens_HBG1 NP_000550.2/' > extra.fasta
cat vertebrate_globins.fasta extra.fasta > q11.fasta
grep -c ">" q11.fasta
muscle -align q11.fasta -output q11_muscle.fa 2> /dev/null
iqtree2 -s q11_muscle.fa -m MFP -B 1000 --seed 1 -T 1 --prefix q11 -quiet
grep "Best-fit model" q11.iqtree
Rscript -e '
suppressMessages({library(ape); library(phangorn)})
tr <- read.tree("q11.treefile")
al <- grep("HBA$", tr$tip.label, value = TRUE)
r <- root(tr, al, resolve.root = TRUE, edgelabel = TRUE)
for (tip in c("Homo_sapiens_HBD", "Homo_sapiens_HBG1")) {
  n <- which(r$tip.label == tip)
  par <- Ancestors(r, n, "parent")
  sis <- setdiff(r$tip.label[Descendants(r, par, "tips")[[1]]], tip)
  cat(tip, "-> sister group:", paste(sis, collapse = ", "),
      "| UFBoot:", r$node.label[par - Ntip(r)], "\n")
}
betas <- grep("HBB$", tr$tip.label, value = TRUE)
mammal_betas <- setdiff(betas, c("Gallus_gallus_HBB", "Xenopus_tropicalis_HBB", "Danio_rerio_HBB"))
cat("mammal HBB + HBD + HBG1 monophyletic:",
    is.monophyletic(r, c(mammal_betas, "Homo_sapiens_HBD", "Homo_sapiens_HBG1")), "\n")
cat("primate HBB + HBD monophyletic:",
    is.monophyletic(r, c("Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB",
                         "Macaca_mulatta_HBB", "Homo_sapiens_HBD")), "\n")
r$node.label[r$node.label == "Root"] <- ""
cat(write.tree(ladderize(drop.tip(r, al))), "\n")
'

echo
echo "== Q10: 13 beta-globins + human alpha-globin alone as outgroup"
awk '/^>/ {p = ($1 ~ /_HBB$/ || $1 == ">Homo_sapiens_HBA")} p' vertebrate_globins.fasta > q10.fasta
grep -c ">" q10.fasta
muscle -align q10.fasta -output q10_muscle.fa 2> /dev/null
iqtree2 -s q10_muscle.fa -m LG+G4 -B 1000 --seed 1 -T 1 --prefix q10 -quiet
Rscript -e '
suppressMessages({library(ape); library(phangorn)})
tr <- read.tree("q10.treefile")
r <- root(tr, "Homo_sapiens_HBB")        # any ingroup tip, just to read the attachment point
n <- which(r$tip.label == "Homo_sapiens_HBA")
par <- Ancestors(r, n, "parent")
sis <- setdiff(r$tip.label[Descendants(r, par, "tips")[[1]]], "Homo_sapiens_HBA")
other <- setdiff(r$tip.label, c(sis, "Homo_sapiens_HBA"))
if (length(sis) > length(other)) sis <- other   # the branch splits the tree; report the smaller side
cat("HBA attaches to the branch leading to:", paste(sis, collapse = ", "), "\n")
'

echo
echo "== Q12: MUSCLE vs MAFFT"
muscle -align vertebrate_globins.fasta -output globins_muscle.fa 2> /dev/null
mafft --auto --quiet vertebrate_globins.fasta > globins_mafft.fa
python3 - <<'PY'
from Bio import AlignIO
def columns(path):
    """Each column as the tuple of residue indices (None for a gap), sequences in name order."""
    aln = sorted(AlignIO.read(path, "fasta"), key=lambda r: r.id)
    idx = [-1] * len(aln)
    out = []
    for j in range(len(aln[0])):
        col = []
        for k, rec in enumerate(aln):
            if rec.seq[j] != "-":
                idx[k] += 1
                col.append(idx[k])
            else:
                col.append(None)
        out.append(tuple(col))
    return out
a, b = columns("globins_muscle.fa"), columns("globins_mafft.fa")
print("MUSCLE columns:", len(a), " MAFFT columns:", len(b), " identical columns:", len(set(a) & set(b)))
PY
iqtree2 -s globins_muscle.fa -m MFP -B 1000 --seed 1 -T 1 --prefix muscle -quiet
iqtree2 -s globins_mafft.fa  -m MFP -B 1000 --seed 1 -T 1 --prefix mafft -quiet
grep -H "Best-fit model" muscle.iqtree mafft.iqtree
grep -H "Log-likelihood of the tree" muscle.iqtree mafft.iqtree
Rscript -e '
suppressMessages({library(ape); library(phangorn)})
t1 <- read.tree("muscle.treefile"); t2 <- read.tree("mafft.treefile")
cat("RF distance MUSCLE tree vs MAFFT tree:", RF.dist(t1, t2), "\n")
'
cd / && rm -rf "$W"
