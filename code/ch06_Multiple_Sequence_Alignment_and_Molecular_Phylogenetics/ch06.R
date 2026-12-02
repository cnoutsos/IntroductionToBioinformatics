# Chapter 6: Multiple Sequence Alignment and Molecular Phylogenetics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch06_Multiple_Sequence_Alignment_and_Molecular_Phylogenetics/ch06.R

# ---- Section 6.3 Reading phylogenetic trees ----
n_unrooted <- function(n) prod(seq(1, 2 * n - 5, by = 2))
n_rooted   <- function(n) prod(seq(1, 2 * n - 3, by = 2))
sapply(c(4, 5, 10, 19), n_unrooted)
n_rooted(10)

# ---- Section 6.4 Distances and the Jukes–Cantor correction ----
jc <- function(p) -3/4 * log(1 - 4/3 * p)
jc(60 / 300)
round(jc(c(0.1, 0.3, 0.5, 0.7)), 3)

# ---- Section 6.6 Character-based methods: parsimony, likelihood and Bayesian inference ----
library(ape)
library(phangorn)
seqs <- c(A = "ACGTAA", B = "ACGTTG", C = "ATGCTA", D = "ATACAG")
dat <- phyDat(do.call(rbind, strsplit(seqs, "")), type = "DNA")
trees <- c(T1 = "((A,B),(C,D));", T2 = "((A,C),(B,D));", T3 = "((A,D),(B,C));")
sapply(trees, function(s) parsimony(read.tree(text = s), dat))

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
aln <- read.phyDat("globins_muscle.fa", format = "fasta", type = "AA")
names(aln) <- sub(" .*", "", names(aln))
aln
alphas <- grep("HBA$", names(aln), value = TRUE)
alphas
m <- as.character(aln)                    # sequences x columns character matrix
gap_frac <- colMeans(m == "-")
c(columns = ncol(m), with_gaps = sum(gap_frac > 0), kept_if_trimmed = sum(gap_frac <= 0.2))

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
p_def  <- as.matrix(dist.hamming(aln))                          # default
p_pair <- as.matrix(dist.hamming(aln, exclude = "pairwise"))    # pairwise deletion
c(default = p_def["Homo_sapiens_HBB", "Homo_sapiens_HBA"],
  pairwise = p_pair["Homo_sapiens_HBB", "Homo_sapiens_HBA"])
sel <- c(human = "Homo_sapiens_HBB", gorilla = "Gorilla_gorilla_HBB",
         mouse = "Mus_musculus_HBB", chicken = "Gallus_gallus_HBB",
         zebrafish = "Danio_rerio_HBB", human_HBA = "Homo_sapiens_HBA")
x <- p_pair[sel, sel[1:4]]
dimnames(x) <- list(names(sel), names(sel)[1:4])
round(x, 3)

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
d <- -log(1 - dist.hamming(aln, exclude = "pairwise"))   # Poisson correction
tr_nj <- root(nj(d), outgroup = alphas, resolve.root = TRUE)
tr_upgma <- upgma(d)
c(nj = is.monophyletic(tr_nj, alphas), upgma = is.monophyletic(tr_upgma, alphas))
betas <- setdiff(names(aln), alphas)
tb <- drop.tip(tr_nj, alphas)                 # beta-globin part, topology only
tb$edge.length <- NULL
tb$tip.label <- sub("_HBB", "", tb$tip.label)
cat(write.tree(ladderize(tb)), "\n")

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
set.seed(1)
bs_trees <- bootstrap.phyDat(aln, bs = 100,
  function(x) nj(-log(1 - dist.hamming(x, exclude = "pairwise"))))
tr_nj <- addConfidences(tr_nj, bs_trees)    # proportion of replicates with each branch
tr_plot <- ladderize(tr_nj)
png("globin_nj_r.png", width = 1600, height = 1500, res = 200)
plot(tr_plot, cex = 0.7, label.offset = 0.01)
nodelabels(round(100 * tr_plot$node.label), frame = "none", cex = 0.55, adj = c(1.2, -0.4))
add.scale.bar()
invisible(dev.off())

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
fit <- pml(unroot(tr_nj), aln, model = "LG", k = 4)
fit <- optim.pml(fit, optNni = TRUE, optGamma = TRUE, control = pml.control(trace = 0))
round(c(logLik = fit$logLik, alpha = fit$shape), 3)
tr_ml <- root(fit$tree, alphas, resolve.root = TRUE)
write.tree(tr_ml, "globins_ml_r.nwk")

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
iq <- read.tree("globins.treefile")
ft <- read.tree("globins_fasttree.nwk")
iq_rooted <- ladderize(root(iq, alphas, resolve.root = TRUE, edgelabel = TRUE))
iq_rooted$node.label[iq_rooted$node.label == "Root"] <- ""     # ape labels the new root
png("globin_iqtree_r.png", width = 1600, height = 1500, res = 200)
plot(iq_rooted, cex = 0.7, label.offset = 0.01)
nodelabels(iq_rooted$node.label, frame = "none", cex = 0.55, adj = c(1.2, -0.4))
add.scale.bar()
invisible(dev.off())
iq_lnl <- grep("Log-likelihood of the tree", readLines("globins.iqtree"), value = TRUE)
iq_lnl

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
clade_support <- function(tr, taxa) {
  for (k in seq_len(tr$Nnode)) {
    tips <- tr$tip.label[Descendants(tr, Ntip(tr) + k, "tips")[[1]]]
    if (setequal(tips, taxa) || setequal(tips, setdiff(tr$tip.label, taxa)))
      return(as.numeric(tr$node.label[k]))
  }
  NA                                       # the group is not in the tree
}
groups <- list(
  "Great apes"       = c("Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB"),
  "Primates"         = c("Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB",
                         "Macaca_mulatta_HBB"),
  "Rodents"          = c("Mus_musculus_HBB", "Rattus_norvegicus_HBB"),
  "Primates+rodents" = c("Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB",
                         "Macaca_mulatta_HBB", "Mus_musculus_HBB", "Rattus_norvegicus_HBB"),
  "Cow+pig"          = c("Bos_taurus_HBB", "Sus_scrofa_HBB"),
  "Mammal HBB"       = setdiff(betas, c("Gallus_gallus_HBB", "Xenopus_tropicalis_HBB",
                                        "Danio_rerio_HBB")),
  "Mammal HBA"       = c("Homo_sapiens_HBA", "Mus_musculus_HBA", "Bos_taurus_HBA"),
  "Alpha-globins"    = alphas)
data.frame(NJ_boot = sapply(groups, function(g) round(100 * clade_support(tr_nj, g))),
           IQ_UFBoot = sapply(groups, function(g) clade_support(iq, g)),
           FastTree_SH = sapply(groups, function(g) round(100 * clade_support(ft, g))),
           in_R_ML = sapply(groups, function(g) is.monophyletic(tr_ml, g)))
RF.dist(unroot(tr_nj), iq)
RF.dist(iq, ft)
RF.dist(unroot(tr_ml), iq)
