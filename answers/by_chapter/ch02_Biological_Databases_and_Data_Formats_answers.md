# Chapter 2: Biological Databases and Data Formats

**1. Classify the databases.**

| Database | Class | Reason |
|---|---|---|
| GenBank | Primary | Sequences submitted directly by experimenters |
| RefSeq | Secondary | Curated, non-redundant set derived mainly from GenBank |
| PDB | Primary | Experimentally determined coordinates deposited by authors |
| Pfam | Secondary | Families and HMMs derived from UniProt sequences |
| OMIM | Composite | Integrates genes, disorders and literature |
| NCBI Gene | Composite | Integrates sequence, map, function, variation and literature links |
| SRA | Primary | Raw sequencing reads from experiments |

**2. RefSeq versus GenBank.**

RefSeq provides one curated, non-redundant, stable reference record per transcript or protein, with consistent annotation — ideal as a reference for comparison, primer design or annotation. GenBank is needed when you want every submitted sequence: variant or individual-specific sequences, sequences from species not covered by RefSeq, historical records cited in papers, raw submissions (for example, the sickle-cell mRNA M25079 used in Chapter 1), or environmental and patent sequences.

**3. Entrez query for mouse Trp53 RefSeq mRNAs.**

```
Trp53[Gene Name] AND "Mus musculus"[Organism] AND refseq[filter] AND mRNA[filter]
```

(In mouse, the official gene symbol is *Trp53*; `TP53[Gene Name]` also works because Entrez searches aliases.) In September 2026 this returned 5 records: two curated NM_ records (NM_011640, NM_001127233) and three predicted XM_ models. Adding `AND srcdb_refseq_known[prop]` restricts the results to curated NM_ records.

**4. Gene Ontology branches.**

The three branches are Molecular Function, Biological Process and Cellular Component. *Nucleus* — Cellular Component; *DNA binding* — Molecular Function; *apoptotic process* — Biological Process; *ATP hydrolysis activity* — Molecular Function.

**5. Why free-text annotation is difficult for computers.**

The same concept is described with different words, spellings, abbreviations and levels of detail by different annotators ("kinase," "phosphotransferase," "protein kinase activity"); text is ambiguous and may contain negations ("not involved in..."); quality varies among databases; and there are no explicit relationships between concepts, so a computer cannot infer that "mitochondrial membrane" is part of "mitochondrion." Ontologies solve these problems with controlled vocabularies, identifiers and defined relationships.

**6. Phred score of `5`.**

Q = 53 − 33 = **20**; P(error) = 10^(−20/10) = **0.01** (1 in 100).

**7. Resolution and B-factor.**

Resolution (Å) describes the level of detail in the experimental data: lower values mean more precise atomic positions (at ~1.5 Å individual atoms are resolved; at ~3.5 Å only the overall shape of side chains). The B-factor describes the apparent displacement (mobility or uncertainty) of each atom; high B-factors indicate flexible or poorly defined regions. 4MPM (1.74 Å) has higher resolution than 2HBS (2.05 Å).

**8. Try It — KRAS in UniProt.**

UniProt P01116 (RASK_HUMAN, canonical isoform 4B) is **189 amino acids** long. Its GTP-binding residues (UniProt "Binding site" features, September 2026) are **G13, V14, G15, K16, S17, A18** (the P-loop), **F28, V29, D30**, **N116, K117, D119** (the NKxD motif) and **S145, A146, K147** (the SAK motif). UniProt also lists S17 and D57 as Mg²⁺-binding residues. Students may list residue ranges (10–18, 28–35, 57–60, 116–119, 145–147) if they used an older release; accept any answer consistent with the release they consulted.
