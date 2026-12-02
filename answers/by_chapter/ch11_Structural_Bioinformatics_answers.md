# Chapter 11: Structural Bioinformatics

**1.** Primary — the amino acid sequence (covalent peptide bonds). Secondary — α-helices and β-sheets (backbone hydrogen bonds). Tertiary — the 3D fold of one chain (hydrophobic effect burying non-polar side chains, plus side-chain hydrogen bonds, salt bridges, van der Waals interactions and sometimes disulfide bonds). Quaternary — assembly of several chains (the same non-covalent interactions at interfaces, occasionally disulfides).

**2.** The 1.6 Å structure. At 1.6 Å individual atoms and side-chain orientations are well defined, so hydrogen-bond distances and geometry can be measured reliably (and water molecules seen); at 3.5 Å side-chain positions are uncertain and hydrogen bonds cannot be assigned with confidence. Also check R-free and the B-factors of the active-site residues.

**3.** The coordinates describe the crystal's asymmetric unit, which for 2HBS contains two α2β2 tetramers (chains A–D and E–H). The biological assembly is a single tetramer; the packing of the two tetramers in the crystal reproduces the Val6-mediated contact that forms sickle fibers.

**4.** Cryo-EM does not require crystals, which are very hard to obtain for large, flexible complexes and for membrane proteins; it needs only small amounts of sample; molecules are imaged in near-native, vitrified solution (membrane proteins in detergent or nanodiscs); it works best for large particles; and computational classification can separate several conformations or compositional states from one sample.

**5.** Residues that are invariant across a diverse family are likely to be essential for function or structure. Mapping conservation from a multiple alignment onto a 3D structure shows whether conserved residues cluster in a functional site. In the globins, two histidines are invariant in all 15 human globins (alignment positions 83 and 115 = His63 and His92 of beta-globin). In the structure, His92 (proximal, F8) binds the heme iron and His63 (distal, E7) sits on the other side of the heme and stabilizes bound O₂ — explaining their conservation.

**6.** The two proteins share the same core fold: about 115 residues (the helical core) superimpose closely (1.5 Å), but the remaining aligned residues — mostly loops, helix ends and termini — differ more, raising the overall RMSD to 3.8 Å. This is typical of distant homologs: the core is conserved while peripheral regions diverge; a single overall RMSD therefore understates their similarity.

**7.** After superposing many structures on their invariant core, PCA of the atomic coordinates finds the directions of largest variation among structures. PC1 (and PC2) typically correspond to concerted, functionally relevant motions (e.g., opening/closing of a binding cleft, domain rotation). Projecting each structure onto the PCs groups them by state (e.g., ligand-bound vs. free, active vs. inactive), and interpolating along a PC visualizes the motion.

**8.** A good drug target is causally involved in the disease (validated genetically or pharmacologically); has a well-defined, druggable binding pocket; can be modulated to give a therapeutic effect; is expressed in the relevant tissue or pathogen; lacks close human homologs (for pathogen targets) or has selectivity-determining differences from related human proteins, reducing side effects; and has an assay and, ideally, structures available.

**9. Try It — 1HSG.**

```r
library(bio3d)
pdb  <- read.pdb("1hsg")
table(pdb$atom$chain[pdb$calpha])     # A 99, B 99
prot <- atom.select(pdb, "protein"); lig <- atom.select(pdb, "ligand")
unique(pdb$atom$resid[lig$atom])      # "MK1"
write.pdb(trim.pdb(pdb, prot), file = "1hsg_protein.pdb")
write.pdb(trim.pdb(pdb, lig),  file = "1hsg_ligand.pdb")
```

HIV-1 protease has **two chains (A and B) of 99 residues each** — it is a homodimer whose active site is formed at the dimer interface. The ligand MK1 is the inhibitor indinavir (Crixivan). A Python version with Biopython is in `answers/answer_code/ch11`.
