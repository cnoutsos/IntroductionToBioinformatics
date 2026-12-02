# Chapter 15: Functional Annotation and Interpretation of Gene Lists
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch15_Functional_Annotation_and_Interpretation_of_Gene_Lists/ch15.py

# ---- Section 15.3 Over-representation analysis ----
from scipy.stats import hypergeom, fisher_exact
# P(X >= 20): population 15000, 150 annotated, 500 drawn
print(hypergeom.sf(20 - 1, 15000, 150, 500))
print(fisher_exact([[20, 130], [480, 14370]], alternative="greater")[1])

# ---- Section 15.5 Tools ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# import gseapy as gp
# # Enrichr libraries use gene symbols: convert Ensembl IDs first (e.g. with g:Convert or mygene)
# # sig_symbols, universe_symbols: symbols; ranked_lfc_sym: pd.Series of log2FC indexed by symbol
# enr = gp.enrichr(gene_list=sig_symbols, gene_sets=["GO_Biological_Process_2023"],
#                  organism="human", background=universe_symbols)
# print(enr.results[["Term", "Overlap", "Adjusted P-value"]].head())
# pre = gp.prerank(rnk=ranked_lfc_sym, gene_sets="KEGG_2021_Human", permutation_num=1000)

# ---- Section 15.8 Hands-on: enrichment analysis through web APIs in R and Python ----
import json, urllib.request
import pandas as pd

genes = ["FKBP5", "TSC22D3", "PER1", "DUSP1", "KLF9", "ZBTB16",
         "SGK1", "CEBPD", "ERRFI1", "NFKBIA", "KLF15", "ZFP36"]
body = json.dumps({"organism": "hsapiens", "query": genes,
                   "sources": ["GO:BP", "KEGG", "REAC"],
                   "user_threshold": 0.05}).encode()
req = urllib.request.Request("https://biit.cs.ut.ee/gprofiler/api/gost/profile/",
                             data=body, headers={"Content-Type": "application/json"})
res = pd.DataFrame(json.load(urllib.request.urlopen(req))["result"])
res = res.sort_values("p_value")[["native", "name", "p_value",
                                  "intersection_size", "term_size"]]
print(res.head(4).to_string(index=False))
