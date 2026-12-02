# Chapter 15: Q2 (hypergeometric test) and Q7 (g:Profiler on dexamethasone-induced genes)
import json, urllib.request
import pandas as pd
from scipy.stats import hypergeom

M, n, N, k = 10000, 100, 200, 12
print("Q2: expected", N * n / M, " fold enrichment", k / (N * n / M),
      " p =", f"{hypergeom.sf(k - 1, M, n, N):.3g}")

res = pd.read_csv("airway_deseq2_results.csv", index_col=0)      # from ans_ch14.R
tested = res.dropna(subset=["padj"])
up = tested[(tested.padj < 0.05) & (tested.log2FoldChange > 1)]
print("Q7:", len(up), "up-regulated genes; background", len(tested), "tested genes")
body = json.dumps({"organism": "hsapiens", "query": list(up.index), "sources": ["GO:BP"],
                   "domain_scope": "custom", "background": list(tested.index),
                   "user_threshold": 0.05}).encode()
req = urllib.request.Request("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", data=body,
                             headers={"Content-Type": "application/json"})
go = pd.DataFrame(json.load(urllib.request.urlopen(req, timeout=300))["result"])
go = go.sort_values("p_value")[["native", "name", "p_value", "intersection_size", "term_size"]]
print(go.head(12).to_string(index=False))
go.to_csv("ch15_q7_gprofiler_GO_BP.csv", index=False)

# terms directly related to steroid hormones among the significant results
print(go[go.name.str.contains("hormone|steroid|glucocorticoid|corticosteroid", regex=True)].to_string(index=False))
