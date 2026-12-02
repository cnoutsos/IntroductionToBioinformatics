# Chapter 18: Designing and Reporting a Bioinformatics Research Project

**1.** Example: "Which genes are differentially expressed in roots of *Arabidopsis thaliana* Col-0 seedlings after 6 h of 150 mM NaCl compared with untreated controls (public RNA-seq data, e.g., from GEO/SRA), and are genes of the abscisic acid biosynthesis and signaling pathways over-represented among the induced genes?" A good answer names the organism, tissue, treatment and time, the comparison, the data source and a testable hypothesis.

**2.** Any of: no or only one biological replicate per condition; conditions confounded with batch, date or sequencing run; missing or unclear metadata (sample labels, treatments, protocol); raw data not available (only processed tables) or restricted access; very low sequencing depth or poor-quality data (from FastQC or the paper); a design that does not match your question (wrong tissue, time point, genotype); samples whose PCA/QC reveals outliers or swaps; unclear consent or usage restrictions for human data.

**3.** Positive controls: a known homolog or ortholog that the search should find (e.g., myoglobin for a globin search); known functional residues that should appear conserved (e.g., the heme-binding histidines); a well-characterized family member with a solved structure. Negative controls: unrelated proteins (e.g., KRAS, lysozyme) or shuffled/reversed query sequences that should give no significant hits; searching a database lacking the family; checking that E-values of known non-homologs stay above the threshold.

**4.** Results report what was found — the data, statistics, figures and tables — objectively and without extended interpretation. The Discussion interprets the results: explains why they came out as they did, whether the hypothesis was supported, how they compare with previous studies, their limitations and alternative explanations, and what should be done next.

**5.** Results can change with software versions (algorithm changes, bug fixes, updated defaults) and database releases, and depend strongly on parameters (e.g., E-value thresholds, scoring matrices, filtering cutoffs). Reporting them allows others to reproduce, check and build on the work, and lets readers judge whether conclusions depend on specific choices.

**6. Try It — project proposal.** No single correct answer. Grading guide (one page):

| Element | What to look for |
|---|---|
| Question | Specific, answerable with public data |
| Hypothesis | Testable prediction |
| Background | 3–5 cited peer-reviewed sources on the gene |
| Data sources | Named databases with accession numbers |
| Analyses | Concrete tools/methods from the course (BLAST/HMMER, MSA and tree, structure/AlphaFold, DESeq2, enrichment) |
| Controls | At least one positive and one negative control |
| Expected results | What would support or refute the hypothesis |
| Feasibility | Achievable in the time and computing available |
