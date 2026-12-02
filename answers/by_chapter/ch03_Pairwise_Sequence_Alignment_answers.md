# Chapter 3: Pairwise Sequence Alignment

**1. Homology versus similarity.**

Homology is a qualitative, historical statement: two sequences either share a common ancestor or they do not. Similarity (or identity) is a measurable quantity describing how alike two aligned sequences are. Similarity is evidence for homology, but homology itself cannot be partial, so "70% homologous" is incorrect; say "70% identical" (or "70% similar").

**2. Dot plots.**

(a) A single, unbroken diagonal from top left to bottom right (plus any short off-diagonal lines from internal repeats). (b) A single diagonal running in the opposite direction (bottom left to top right). (c) The main diagonal is interrupted in the middle: the first half of the diagonal ends, and the second half resumes shifted by 10 positions along the axis of sequence 2 (a horizontal or vertical offset), with a 10-position gap between the two segments.

**3. Increasing the window size.**

Larger windows (with appropriate stringency) remove the many random single-residue matches, reducing noise and making real similarity along diagonals stand out. The trade-off is loss of sensitivity: short matching regions, and regions of similarity interrupted by frequent substitutions or small indels, may disappear; fine detail at the ends of matching regions is also lost.

**4. Needleman–Wunsch: TATAGC (top) versus GTTATC (side); match +2, mismatch −1, gap −2.**

| | - | T | A | T | A | G | C |
|---|---|---|---|---|---|---|---|
| **-** | 0 | −2 | −4 | −6 | −8 | −10 | −12 |
| **G** | −2 | −1 | −3 | −5 | −7 | −6 | −8 |
| **T** | −4 | 0 | −2 | −1 | −3 | −5 | −7 |
| **T** | −6 | −2 | −1 | 0 | −2 | −4 | −6 |
| **A** | −8 | −4 | 0 | −2 | 2 | 0 | −2 |
| **T** | −10 | −6 | −2 | 2 | 0 | 1 | −1 |
| **C** | −12 | −8 | −4 | 0 | 1 | −1 | 3 |

Optimal score **3**, reached by two alignments:

```
GTTATC      3 matches (+6), 3 mismatches (-3)            = 3
TATAGC

GT-TATC     4 matches (+8), 1 mismatch (-1), 2 gaps (-4) = 3
-TATAGC
```

Grading (10 points, following the course rubric): labeled matrix; initial gap row and column; all cells filled; correct scoring; arrows; multiple arrows where ties occur; correct final cell; score 3; traceback highlighted; both alignments listed.

**5. ATGC (side) versus AGTTC (top).**

| | - | A | G | T | T | C |
|---|---|---|---|---|---|---|
| **-** | 0 | −2 | −4 | −6 | −8 | −10 |
| **A** | −2 | 2 | 0 | −2 | −4 | −6 |
| **T** | −4 | 0 | 1 | 2 | 0 | −2 |
| **G** | −6 | −2 | 2 | 0 | 1 | −1 |
| **C** | −8 | −4 | 0 | 1 | −1 | 3 |

Optimal score **3**; one optimal alignment: `A-TGC` over `AGTTC` (3 matches, 1 mismatch, 1 gap).

**6. From Needleman–Wunsch to Smith–Waterman.**

(1) The first row and column are set to 0, so there is no penalty for unaligned residues before the local alignment starts. (2) Negative cell values are replaced by 0, meaning "start a new local alignment here" — a poorly matching prefix should not drag down a good match that follows. (3) Traceback starts from the highest-scoring cell anywhere in the matrix and stops at a 0, so the alignment covers only the best-matching region, with no penalty for unaligned residues after it.

**7. When local alignment is more appropriate.**

Examples: finding a shared domain in two multidomain proteins; searching a database with a query that may match only part of a subject (BLAST); locating a short motif or exon within a long genomic sequence; aligning a gene to a genome region containing flanking sequence; comparing distantly related proteins where only a conserved core is alignable.

**8. Affine gap penalties.**

A single insertion or deletion event often adds or removes several residues at once, so one long gap is biologically more plausible than several short ones. An affine penalty (large cost to open a gap, small cost to extend it) favors fewer, longer gaps, producing more realistic alignments; a constant per-position penalty would scatter many short gaps.

**9. Size of a database search.**

300 × (250 × 10^6 × 350) ≈ **2.6 × 10^13** matrix cells — tens of trillions of operations for one query, and far more for the thousands of queries a server receives each day. This is why heuristics such as BLAST, which only align regions with promising seeds, are needed.
