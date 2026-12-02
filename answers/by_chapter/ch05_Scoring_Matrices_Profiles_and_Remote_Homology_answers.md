# Chapter 5: Scoring Matrices, Profiles and Remote Homology

**1. Log-odds scores.**

A log-odds score is the logarithm of the ratio between how often a pair of residues is observed aligned in true alignments of related proteins and how often it would be expected by chance (the product of the background frequencies). Positive scores mean the pair occurs more often than chance in homologous alignments (a conservative, "acceptable" substitution or an identity); negative scores mean it occurs less often than chance (a substitution rarely tolerated). Because scores are logarithms, the scores of individual columns can be added to give the alignment score.

**2. PAM versus BLOSUM.**

PAM matrices (Dayhoff) were derived from substitutions observed in alignments of closely related proteins (≥ 85% identical); PAM1 corresponds to 1 accepted mutation per 100 residues, and matrices for greater distances (e.g., PAM250) were obtained by extrapolation (matrix multiplication). BLOSUM matrices (Henikoff and Henikoff) were derived directly from ungapped conserved blocks in multiple alignments of protein families, clustering sequences above a given identity (62% for BLOSUM62). For very distant proteins choose **BLOSUM45** (lower BLOSUM number = more distant) and **PAM250** (higher PAM number = more distant).

**3. Tryptophan versus alanine.**

W is rare and structurally/functionally distinctive, so observing a conserved W by chance is unlikely: the observed/expected ratio is high (BLOSUM62 W–W = +11). A is common, so an A–A match is expected much more often by chance and is weaker evidence of relationship (A–A = +4).

**4. Scoring TCAATTTTCAAAA.**

Using the rounded values in Figure 5.1: −0.8 + 1.3 + 0.8 + 1.3 + 0.6 + 1.3 + 1.2 − 0.2 − 0.8 + 0.2 + 1.3 + 1.1 + 1.3 = **8.6**. The threshold is 0.6 × 13.8 = 8.3, so the sequence is (narrowly) classified as a potential binding site. With unrounded values (`answers/answer_code/ch05`) the score is 8.75 against a threshold of 8.45 — the same conclusion.

**5. Why pseudocounts.**

With few sequences, a residue never observed at a position gets a count of 0 and a log-odds score of −∞, which would make any sequence containing it impossible to match — an unjustified conclusion from a small sample. Pseudocounts add a small prior count (often proportional to background frequencies) so that unobserved residues get a finite, low score, and estimates are smoothed toward background.

**6. PSI-BLAST and profile corruption.**

PSI-BLAST runs a BLAST search, builds a multiple alignment of significant hits, converts it into a position-specific scoring matrix, and searches the database again with the PSSM, repeating until no new hits are found (convergence). Because the PSSM captures which residues each position of the family tolerates, later rounds find more distant homologs. Profile corruption (drift) occurs when a false positive (e.g., one matching only a low-complexity region) is included; the PSSM then partly represents an unrelated family and attracts more unrelated sequences in later rounds. Guard against it by inspecting hits before each iteration and unchecking suspicious ones, using a stringent inclusion E-value, masking low-complexity regions, limiting the number of iterations, and checking that new hits share the family's conserved residues or domains.

**7. WEIRD/WEIQH.**

A PSSM assumes positions are independent. In the example, R is always followed by D and Q by H, but the PSSM multiplies independent position probabilities and gives the never-observed WEIRH a higher probability (0.24) than the observed WEIQH (0.16). Hidden Markov models can represent dependencies through their state topology and transition probabilities; profile HMMs also model insertions and deletions with position-specific probabilities, which PSSMs cannot.

**8. States of a profile HMM.**

**Match** states (one per alignment column) emit residues with that column's frequencies; **insert** states allow extra residues between columns (with their own emission probabilities); **delete** states are silent and allow a column to be skipped. Transition probabilities between states model where gaps are likely.

**9. Evidence that beta-globin and neuroglobin are homologous.**

Significant hits in sensitive profile searches (PSI-BLAST, HMMER with the Pfam Globin HMM: neuroglobin E ≈ 2 × 10^−21 in Section 5.8); conservation of key functional residues (the proximal and distal heme-binding histidines); the same function (heme-based O₂ binding); and, most convincingly, the same three-dimensional fold — the eight-helix globin fold — with a helical core of about 115 residues superimposing at 1.5 Å RMSD (Section 11.9) and a TM-score above 0.5. Similar exon–intron structure provides further support.

**10. Try It — build your own PSSM.**

Example (from `answers/answer_code/ch05`): five TATA-like sites TATAAT, TATAAA, TATATT, TAAAAT, TATGAT. With pseudocount 0.25 and natural logs, the maximum possible score is 6.67 and the 60% threshold is 4.00. The fitting sequence TATAAT scores **6.67** (the consensus), whereas GCGCGC scores **−10.75** and is rejected. A complete student answer shows the count matrix, the pseudocount formula, the PSSM and both scores, and explains why the consensus scores highest.
