# Chapter 18: Designing and Reporting a Bioinformatics Research Project
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch18_Designing_and_Reporting_a_Bioinformatics_Research_Project/ch18.py

# ---- Section 18.9 Hands-on: starting your project with code ----
from Bio import Entrez
Entrez.email = "your.name@university.edu"
ids = Entrez.read(Entrez.esearch(db="gene",
                  term="HBB[Gene Name] AND Homo sapiens[Organism]"))["IdList"]
g = Entrez.read(Entrez.esummary(db="gene", id=ids[0]))["DocumentSummarySet"]["DocumentSummary"][0]
print(g["Name"], "|", g["Description"], "|", g["MapLocation"])
res = Entrez.read(Entrez.esearch(db="pubmed",
                  term="HBB[Title/Abstract] AND sickle cell[Title/Abstract]"))
print(res["Count"])
