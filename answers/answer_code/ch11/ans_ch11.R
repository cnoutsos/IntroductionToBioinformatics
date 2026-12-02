# Chapter 11, Q9: HIV-1 protease with inhibitor (PDB 1HSG)
library(bio3d)
pdb <- read.pdb("1hsg")
unique(pdb$atom$chain)                       # chains
table(pdb$atom$chain[pdb$calpha])            # residues per chain
prot <- atom.select(pdb, "protein")
lig  <- atom.select(pdb, "ligand")
unique(pdb$atom$resid[lig$atom])             # ligand name(s)
write.pdb(trim.pdb(pdb, prot), file = "1hsg_protein.pdb")
write.pdb(trim.pdb(pdb, lig),  file = "1hsg_ligand.pdb")
