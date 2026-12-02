# Chapter 4, Q9 against NCBI's human RefSeq proteins (remote; may take several minutes)
import sys
from Bio.Blast import NCBIWWW, NCBIXML
evalue = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
handle = NCBIWWW.qblast("blastp", "refseq_protein", open("hbb_protein.fasta").read(),
                        entrez_query="txid9606[ORGN]", expect=evalue, hitlist_size=200)
record = NCBIXML.read(handle)
for aln in record.alignments:
    hsp = aln.hsps[0]
    print(f"{aln.accession:15s} {100 * hsp.identities / hsp.align_length:5.1f}% "
          f"E={hsp.expect:.2g}  {aln.hit_def[:70]}")
