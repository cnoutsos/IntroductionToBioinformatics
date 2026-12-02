# Chapter 4: Database Searching with BLAST

**1. Why BLAST is faster; the cost.**

BLAST first looks for short word matches (seeds) using a pre-indexed database and only performs (gapped) dynamic programming around those seeds, ignoring most of the search space. The cost is sensitivity: BLAST is not guaranteed to find the optimal alignment, and distant homologs that share no seed may be missed.

**2. The four phases.**

(1) Break the query into overlapping words of length *w*. (2) Expand each word into a list of neighborhood words that score at least *T* with a substitution matrix. (3) Scan the database for exact matches to any word in the list (hits/seeds). (4) Extend hits in both directions (ungapped, then gapped) to form high-scoring segment pairs and compute E-values. The neighborhood step allows BLAST to seed alignments with *similar* rather than only identical words (e.g., GVK can seed a match to GLK), greatly increasing sensitivity for proteins.

**3. Choice of program.**

(a) **blastn** (nucleotide query against a nucleotide database such as nt or 16S rRNA). (b) **tblastn** (protein query, the human insulin receptor, against the translated transcriptome assembly). (c) **blastx** (translate the genomic sequence in six frames and search a protein database).

**4. E-value and database size.**

E is proportional to database size: 1 × 10^−4 × (10^10 / 10^8) = **1 × 10^−2**.

**5. Max score versus total score.**

Max score is the bit score of the single best HSP between query and subject; total score is the sum of the scores of all HSPs with that subject. They differ when the query aligns to the subject in several separate regions — for example two shared domains separated by an unrelated insert, or repeated domains.

**6. 100% identity over 12% of the query, E = 0.5.**

Probably not a homolog. The alignment covers only about 60 residues and its E-value of 0.5 means a match this good would be expected by chance about once every two searches; short identical matches often arise from low-complexity or compositionally biased regions. The high percent identity is misleading because it refers only to the short aligned region.

**7. 22% identity over 180 residues.**

This is in the twilight zone: homology is possible but cannot be concluded from percent identity alone. Seek additional evidence: a significant E-value (statistical significance of the alignment); conservation of known functional residues or motifs; consistent hits in profile methods (PSI-BLAST, HMMER, same Pfam domain); reciprocal best hits; similar predicted or experimental structures (structural alignment with TM-score > 0.5); similar domain architecture and function.

**8. Low-complexity regions.**

Regions with a biased composition or short repeats (e.g., poly-Q, proline-rich or Ser/Gly-rich segments). Many unrelated proteins contain similar low-complexity segments, so they align with high scores that do not reflect common ancestry, producing numerous false-positive hits. For nucleotide searches BLAST masks them by default (DUST); for blastp the SEG filter is off by default (BLAST relies on composition-based statistics), so turn it on with `-seg yes` or the "Low complexity regions" option when a protein contains such regions.

**9. Try It — human beta-globin against human proteins at two E-value thresholds.**

Worked answer using the book's local database of 15 human proteins (`answers/answer_code/ch04/ans_ch04.sh`):

| Hit | Identity | E-value |
|---|---|---|
| Beta, delta, epsilon, gamma-2, gamma-1 | 100–73% | ≤ 1 × 10^−83 |
| Alpha, zeta, theta-1, mu | 43–35% | 10^−27 to 10^−37 |
| Cytoglobin | 29% | 2 × 10^−20 |
| Neuroglobin | 23% | 6 × 10^−8 |
| KRAS (non-globin) | 32% over 22 aa | 0.011 |
| Extra hits at E ≤ 10: a second, 16-residue neuroglobin HSP (E = 2.7) and a second KRAS HSP (E = 7.6) | | |

Myoglobin is not found at any threshold, and the only non-globin hit (KRAS, a 22-residue alignment) passes E ≤ 0.05 only because the database is tiny.

Against the full human RefSeq protein database (web BLAST, or `q9_remote_blast.py`), expect the following pattern; exact E-values and hit counts depend on the database release:

- With the default threshold, the hemoglobins (beta, delta, gamma, epsilon, alpha, zeta, theta, mu) are found (in `refseq_protein`, identical isoform and predicted XP_ records are merged into one hit; an October 2026 run of `q9_remote_blast.py` returned exactly these nine hits at E ≤ 0.05) with very small E-values. Because the database is millions of times larger than the 15-protein test set, the same alignments have correspondingly larger E-values, so the most distant globins (cytoglobin, neuroglobin, myoglobin) are marginal or missing.
- Raising the threshold to 10 adds few, if any, true globins but many unrelated proteins with E-values between about 0.1 and 10, typically short alignments over part of the query.

Grading: students should list the globins found at each threshold, report the E-values of the non-globin hits, and conclude that raising the E-value threshold adds mostly false positives rather than distant homologs — which motivates the profile methods of Chapter 5.

**10. Scoring GATLFK by hand.**

S = 6 + 4 + 5 + 4 + 6 + 5 = **30**. Bit score S′ = (0.318 × 30 − ln 0.134)/ln 2 = (9.54 + 2.01)/0.693 ≈ **16.7 bits** — a real but short match that is not significant on its own (with m = 109 and n = 2 × 10^8, E ≈ 2 × 10^5). A two-residue gap costs 11 + 2 × 1 = **13** points. Because E ∝ 2^(−S′), two extra bits make the E-value 2² = **4 times smaller**: the 26-bit alignment is four times less likely to occur by chance than the 24-bit one. (Computed in `answer_code/ch04/ans_ch04.sh`.)

**11. "45% homologous"; 100% identity over 6% of the query.**

Homology is qualitative: two sequences either share a common ancestor or they do not, so "45% homologous" is meaningless. Write "the proteins are homologs and share 45% identity" (or 45% similarity). A hit with 100% identity over only 6% of the query shows a short shared region — perhaps one motif or domain. The proteins may share that segment (and may be homologous over it), but they are almost certainly not the same protein and need not have the same overall function; low query cover is the warning sign.

**12. Try It — the unknown protein.**

blastp against `homolog_db.fasta` (with `-dbsize 300000000000` to mimic nr) gives:

| Hit | Organism | Identity | E-value | Relationship |
|---|---|---|---|---|
| P00334 ADH_DROME | *Drosophila melanogaster* | 100% over 256 aa | 0.0 | the query itself |
| Q24641 ADH_DROSI | *Drosophila simulans* | 99.2% | 0.0 | ortholog |
| P91615 ADHR_DROME | *Drosophila melanogaster* | 38.1% over 252 aa | 2 × 10^−52 | paralog |

The unknown is **alcohol dehydrogenase (Adh) of *D. melanogaster*** (a short-chain dehydrogenase/reductase). *D. simulans* Adh is an **ortholog**: the same gene in another species, separated by speciation. ADHR (alcohol dehydrogenase-related protein, gene *Adhr*) is a **paralog**: it is in the same genome and arose from an ancestral *Adh* by gene duplication. The paralog's E-value is much larger (less significant) than the ortholog's, and its identity only 38%, because after the duplication *Adhr* was free to diverge. Searching nr on the web gives the same picture with many more Drosophilid Adh orthologs; accept any correctly labelled ortholog and *Adhr* as the paralog.
