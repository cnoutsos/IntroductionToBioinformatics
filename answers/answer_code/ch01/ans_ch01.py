# Chapter 1, Review Question 9: genes in the neighborhood of human HBB (NCBI Gene)
from Bio import Entrez
Entrez.email = "your.name@university.edu"
q = ('"Homo sapiens"[Organism] AND 11[Chromosome] AND 5200000:5300000[Base Position] '
     'AND alive[prop] AND genetype protein coding[Properties]')
ids = Entrez.read(Entrez.esearch(db="gene", term=q, retmax=50))["IdList"]
summ = Entrez.read(Entrez.esummary(db="gene", id=",".join(ids)))["DocumentSummarySet"]["DocumentSummary"]
rows = sorted((int(g["GenomicInfo"][0]["ChrStart"]), g["Name"], g["Description"], g["MapLocation"])
              for g in summ if g["GenomicInfo"])
for start, name, desc, loc in rows:
    print(f"{start:>9} {name:8s} {loc:10s} {desc}")
