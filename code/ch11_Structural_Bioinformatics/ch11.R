# Chapter 11: Structural Bioinformatics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch11_Structural_Bioinformatics/ch11.R

# ---- Section 11.5 Structural bioinformatics in R and Python ----
library(bio3d)
hb <- read.cif("2HBS.cif")   # local file; read.pdb("2hbs") downloads from the PDB
hb

# ---- Section 11.5 Structural bioinformatics in R and Python ----
table(hb$atom$chain[hb$calpha])     # residues per chain
hb$atom[hb$atom$resno == 6 & hb$atom$chain == "B" &
        hb$atom$elety == "CA", c("resid", "resno", "chain", "b")]

# ---- Section 11.6 Combining conservation with structure: the globin family ----
aln <- read.fasta("globin_alignment.fa")   # 15 human globin sequences
sim <- conserv(aln)                         # conservation score per column
plot(sim, typ = "h", xlab = "Alignment position", ylab = "Conservation")

inds <- order(sim, decreasing = TRUE)
positions <- data.frame(pos = 1:length(sim), aa = aln$ali[1, ], score = sim)
head(positions[inds, ])
aa123(positions[inds, ]$aa)[1:3]

# ---- Section 11.6 Combining conservation with structure: the globin family ----
ide <- seqidentity(aln)
round(ide[c("beta", "alpha", "myoglobin-1", "neuroglobin"),
          c("beta", "alpha", "myoglobin-1", "neuroglobin")], 2)
library(pheatmap)
pheatmap(1 - ide)

# ---- Section 11.7 Comparative structure analysis ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# ids <- c("1a3n_B", "2hbs_B", "4mpm_A", "1mbn_A")   # PDB IDs with chains
# files <- get.pdb(ids, split = TRUE)                 # download and split chains
# pdbs <- pdbaln(files)                               # align sequences (uses MUSCLE)
# core <- core.find(pdbs)                             # find the rigid core
# xyz <- pdbfit(pdbs, core)                           # superimpose on the core
# rmsd(xyz)                                           # pairwise RMSD matrix

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
library(bio3d)
aln <- read.fasta("globin_alignment.fa")
b <- aln$ali["beta", ]; n <- aln$ali["neuroglobin", ]
both  <- b != "-" & n != "-"
b_res <- (cumsum(b != "-") - 1)[both]      # beta: numbering without Met
n_res <- cumsum(n != "-")[both]            # neuroglobin: numbering with Met
hb  <- read.cif("2HBS.cif")
ngb <- read.cif("4MPM.cif")
hb_ca <- hb$atom[atom.select(hb, chain = "B", elety = "CA")$atom, ]
ng_ca <- ngb$atom[atom.select(ngb, chain = "A", elety = "CA")$atom, ]
ok <- b_res %in% hb_ca$resno & n_res %in% ng_ca$resno
xyz_b <- as.vector(t(as.matrix(hb_ca[match(b_res[ok], hb_ca$resno), c("x", "y", "z")])))
xyz_n <- as.vector(t(as.matrix(ng_ca[match(n_res[ok], ng_ca$resno), c("x", "y", "z")])))
sum(ok)
fitted <- fit.xyz(fixed = xyz_b, mobile = xyz_n)
round(rmsd(xyz_b, fitted), 2)

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
keep <- seq_len(sum(ok))
repeat {
  idx <- atom2xyz(keep)
  f <- fit.xyz(fixed = xyz_b, mobile = xyz_n, fixed.inds = idx, mobile.inds = idx)
  d <- sqrt(colSums((matrix(xyz_b[idx], 3) - matrix(f[idx], 3))^2))
  if (sqrt(mean(d^2)) <= 1.5) break
  keep <- keep[-which.max(d)]                # drop the worst-fitting pair
}
c(length(keep), round(sqrt(mean(d^2)), 2))

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
v6     <- atom.select(hb, chain = "H", resno = 6)
prot   <- atom.select(hb, "protein")
d <- dist.xyz(matrix(hb$xyz[v6$xyz], ncol = 3, byrow = TRUE),
              matrix(hb$xyz[prot$xyz], ncol = 3, byrow = TRUE))
close <- hb$atom[prot$atom, ][apply(d, 2, min) < 4.5, ]
contacts <- unique(close[close$chain != "H", c("chain", "resid", "resno")])
contacts[order(contacts$resno), ]
