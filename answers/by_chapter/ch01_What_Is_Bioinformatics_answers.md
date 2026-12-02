# Chapter 1: What Is Bioinformatics?

**1. Define bioinformatics. How does it differ from computational biology?**

Bioinformatics is the application of computers to the collection, archiving, organization and analysis of biological data — "computer-aided biology," with the goal of turning data into knowledge. The terms overlap and are often used interchangeably. When a distinction is made, bioinformatics emphasizes the development and use of databases, software and analysis pipelines, whereas computational biology emphasizes mathematical and computational models used to answer biological questions.

**2. Three reasons computation has become essential.**

- **Data volume:** sequencing costs have fallen about a million-fold, and sequence, structure, expression and imaging data now far exceed what can be analyzed by hand.
- **Systems-level measurements:** genomics, transcriptomics and proteomics measure thousands of genes or proteins per sample.
- **Integration:** understanding a process requires combining sequence, structure, expression, interaction, pathway and literature data held in different databases and formats.

(Also acceptable: the need for statistics to separate signal from noise; the need for reproducible, automated analysis.)

**3. Three NCBI and three EBI databases.**

| Provider | Database | Contents |
|---|---|---|
| NCBI | GenBank | All publicly available nucleotide sequences |
| NCBI | RefSeq | Curated, non-redundant reference genomes, transcripts, proteins |
| NCBI | PubMed | Biomedical literature |
| NCBI | Gene / dbSNP / ClinVar | Gene-centered records / short variants / clinical significance of variants |
| EBI | ENA | Nucleotide sequences (mirrors GenBank/DDBJ) |
| EBI | UniProt | Protein sequences and functional annotation |
| EBI | Ensembl | Annotated genomes and genome browser |
| EBI | InterPro / Pfam | Protein families and domains |

Any three from each column with a correct description earn full credit.

**4. Web tools versus command-line tools.**

*Web tools* — advantages: no installation, graphical, easy for beginners, maintained by the provider, access to large central databases. Disadvantages: limits on data size and number of queries, fewer options, hard to automate or reproduce exactly, dependence on server availability, data privacy concerns.
*Command-line tools* — advantages: scale to large data, full control of parameters, scriptable and reproducible, can run on clusters. Disadvantages: installation and learning curve, local computing and storage requirements, the user is responsible for database versions.

**5. The "black box" problem.**

Using software without understanding what it does, what assumptions it makes, or how its parameters affect the result, and then accepting its output uncritically. Checks include: running a positive control (a sequence whose answer is known, e.g., BLAST beta-globin should return hemoglobins); a negative control (shuffled or random sequences should give no significant hits); checking that results are biologically plausible (e.g., a predicted protein with no start codon); changing parameters to test robustness; comparing two independent tools.

**6. Why one difference causes disease and the other does not.**

The A→T change in codon 7 of the CDS (Glu6 of the mature protein) converts GAG (Glu) to GTG (Val): a **non-synonymous** (missense) change that alters the protein. The T→A change in codon 54 of the CDS (Ala53 of the mature protein; GCT→GCA) is at a third codon position and both codons encode alanine: a **synonymous** (silent) change that does not alter the protein, because the genetic code is degenerate.

**7. Why the surface location of Val6 matters.**

On the surface, the hydrophobic valine is exposed to solvent and to neighboring hemoglobin molecules. It fits into a hydrophobic pocket (formed by Phe85 and Leu88; see Section 11.9) on an adjacent deoxy-HbS tetramer, so the molecules polymerize into fibers that distort red cells. If the same Glu→Val substitution occurred in the protein interior, it would not create an intermolecular sticky patch; a hydrophobic residue replacing a buried charged one might even be tolerated or might instead destabilize folding — but it would not cause polymerization by this mechanism.

**8. Glu6Val versus p.Glu7Val.**

Both describe the same change. The initiator methionine is removed from mature beta-globin, so traditional numbering starts at the following valine and calls the residue Glu6. Modern HGVS nomenclature numbers from the initiator methionine (Met = 1), so the same residue is Glu7.

**9. Try It — the HBB neighborhood.**

*HBB* lies on chromosome 11p15.4 (GRCh38 chr11:5,225,464–5,227,071, minus strand). A query of NCBI Gene for protein-coding genes between 5.20 and 5.30 Mb (`answers/answer_code/ch01`) returns, in genomic order:

| Gene | 5′ end (GRCh38) | Product | Developmental stage |
|---|---|---|---|
| OR51V1 | 5,200,681 | Olfactory receptor | (not a globin) |
| **HBB** | 5,227,070 | Beta-globin | Adult (HbA, α2β2) |
| HBD | 5,234,482 | Delta-globin | Adult minor (HbA2, α2δ2) |
| HBG1 | 5,249,856 | Gamma-globin (A-γ) | Fetal (HbF, α2γ2) |
| HBG2 | 5,254,780 | Gamma-globin (G-γ) | Fetal |
| HBE1 | 5,269,944 | Epsilon-globin | Embryonic (Hb Gower) |

Also in the cluster are the pseudogene *HBBP1* and the locus control region (LCR) upstream of *HBE1*. Students should note that the genes are arranged on the chromosome in the order in which they are expressed during development (ε → γ → δ/β), and that the whole cluster is embedded among olfactory receptor genes.
