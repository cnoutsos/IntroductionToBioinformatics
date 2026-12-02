# Chapter 11, Q9 in Python with Biopython
from Bio.PDB import PDBList, PDBParser, PDBIO, Select
fn = PDBList(verbose=False).retrieve_pdb_file("1HSG", file_format="pdb", pdir=".")
s = PDBParser(QUIET=True).get_structure("1HSG", fn)
for ch in s[0]:
    aa = [r for r in ch if r.id[0] == " "]
    het = sorted({r.get_resname() for r in ch if r.id[0].startswith("H_")})
    print("chain", ch.id, len(aa), "residues; hetero groups:", het)

class ProteinOnly(Select):
    def accept_residue(self, r): return r.id[0] == " "
class LigandOnly(Select):
    def accept_residue(self, r): return r.id[0].startswith("H_")
io = PDBIO(); io.set_structure(s)
io.save("1hsg_protein_py.pdb", ProteinOnly()); io.save("1hsg_ligand_py.pdb", LigandOnly())
