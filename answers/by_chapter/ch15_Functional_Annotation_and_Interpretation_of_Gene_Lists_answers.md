# Chapter 15: Functional Annotation and Interpretation of Gene Lists

**1.** Over-representation compares the frequency of a term in the gene list with its frequency in the background; if the background contains genes that could never have appeared in the list, the expected frequency is wrong. For example, using the whole genome as background for a liver experiment inflates enrichment of liver functions, because non-expressed genes (e.g., neuronal genes) can never be significant. For RNA-seq in liver, use the genes that were **expressed and tested** in the experiment (e.g., genes passing the count filter and with a non-NA adjusted p-value).

**2.** Expected = 200 × 100 / 10,000 = **2**; fold enrichment = 12 / 2 = **6**.

```r
phyper(12 - 1, 100, 10000 - 100, 200, lower.tail = FALSE)
## [1] 6.625042e-07
```

```python
from scipy.stats import hypergeom
hypergeom.sf(12 - 1, 10000, 100, 200)      # 6.63e-07
```

**3.** Over-representation analysis needs a cutoff to define a gene list and treats listed genes equally, ignoring genes just below the cutoff. GSEA ranks all genes by a statistic (e.g., fold change or Wald statistic) and asks whether members of a gene set are concentrated at the top or bottom of the ranking, using a running enrichment score and permutations. GSEA can detect a pathway in which many genes change modestly and coordinately, none reaching significance individually — which ORA would miss because few or none of them pass the cutoff.

**4.** Annotation bias: well-studied genes (and processes such as immunity, signaling or cancer) have many more GO and pathway annotations than poorly studied genes, so enrichment tends to highlight familiar biology. Large, generic terms are also enriched in many lists. Genes without annotation cannot contribute, so novel functions are underrepresented.

**5.** Any four: tool and version; annotation databases and their release dates/versions (GO, KEGG, Reactome); the gene list and how it was defined (thresholds); the background/universe; the statistical test; the multiple-testing correction method and threshold; identifier types and mapping method; for GSEA, the ranking metric, permutation type and number.

**6.** Symbols change over time (renamed genes), are not unique across species, have aliases and historical synonyms (one symbol may refer to different genes), some genes lack official symbols, and spreadsheets can corrupt them (e.g., *SEPT2* → "2-Sep"). Stable database identifiers (Ensembl, Entrez Gene, UniProt) are unambiguous and versioned.

**7. Try It — enrichment of dexamethasone-induced genes.**

Using the 519 genes with padj < 0.05 and log2 FC > 1 from the airway analysis (Chapter 14, Q11) and the 17,165 tested genes as a custom background, g:Profiler (GO Biological Process; `answers/answer_code/ch15`) returned 38 significant terms. The most significant were broad terms — *multicellular organismal process* (221 genes, p = 1.2 × 10^−9), *response to stimulus* (254 genes, 1.3 × 10^−7), *tissue development*, *signaling*, *cell communication*, *cell adhesion* (72 genes, 8.9 × 10^−7) and several developmental and differentiation terms — together with *response to hormone* (46 genes, p = 0.004).

Interpretation: the results make biological sense — glucocorticoids are hormones that reprogram airway smooth-muscle cells, and adhesion, extracellular-matrix and signaling genes are known dexamethasone targets in this system — but the top terms are very general. A good answer notes (1) the value of using the tested genes as the background; (2) the redundancy and generality of top GO terms (use term-size filters or REVIGO/`simplify()` to reduce them); (3) that the classic glucocorticoid-response genes (FKBP5, TSC22D3, PER1, KLF15) are present in the list even though a specific "response to glucocorticoid" term does not reach the top; and (4) that separate analyses of down-regulated genes and a GSEA on the full ranked list are useful complements.
