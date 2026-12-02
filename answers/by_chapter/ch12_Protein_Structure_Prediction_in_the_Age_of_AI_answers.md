# Chapter 12: Protein Structure Prediction in the Age of AI

**1.** Anfinsen showed that denatured ribonuclease A refolds spontaneously into its active structure when denaturant and reductant are removed, so the information needed to specify the native structure is contained in the amino acid sequence (the native state is the thermodynamically most stable state). Therefore it should, in principle, be possible to compute the structure from the sequence alone.

**2.** When a template of known structure shares high sequence identity with the target (above ~30%, better > 50%) over most of its length, and the target–template alignment is accurate. The main source of error is misalignment between target and template; other errors come from regions not covered by the template (insertions, loops) and side-chain placement.

**3.** Residues in contact must remain physically and chemically compatible. When a mutation at one position disrupts the contact (e.g., a small residue becomes large), it is often compensated by a mutation at the contacting position, otherwise the protein is selected against. Over evolution this leaves correlated changes between the two columns of the alignment; after separating direct from indirect correlations, the most strongly coupled column pairs are likely to be in 3D contact.

**4.** The **MSA representation** (sequences × positions) captures what the aligned homologs say about each residue position — conservation and variation in evolutionary context. The **pair representation** (positions × positions) captures relationships between every pair of residues — co-variation, predicted distances and orientations. The Evoformer repeatedly exchanges information between the two.

**5.** Each domain is predicted confidently and is probably correct internally, but their relative position and orientation are uncertain (expected error ~25 Å). Do not interpret the inter-domain arrangement — for example interfaces or distances between domains — as reliable; it may be flexible in reality or simply unknown. Analyze the domains separately.

**6.** (1) The region is intrinsically disordered and has no single fixed structure (the most common reason; low pLDDT is a good disorder predictor). (2) The region is ordered but the model lacks information — e.g., few homologs in the MSA, a novel sequence, or a region that folds only in a complex or when bound to a partner or ligand.

**7.** ESMFold uses a protein language model trained on hundreds of millions of sequences; the model has implicitly learned the evolutionary and co-variation information that AlphaFold2 extracts from an explicit MSA, so a single sequence suffices. It may outperform AlphaFold2 in practice for proteins with few or no detectable homologs (orphan or rapidly evolving proteins, some viral and designed proteins), where MSAs are shallow, and when speed matters (large-scale prediction).

**8.** Any three: predicts a single static conformation rather than dynamics or alternative states; lower accuracy for complexes, protein–ligand and protein–nucleic-acid interactions, antibodies and designed proteins; cannot reliably predict effects of point mutations or stability; bias toward structures similar to the PDB training set; disordered regions may be modeled as spurious structure; ignores the cellular environment (membranes, post-translational modifications, cofactors unless specified).

**9.** Sickling results from contacts *between* hemoglobin tetramers — Val6 of one tetramer binding the Phe85/Leu88 pocket of another in the deoxy state — not from a change in the fold of the beta chain itself. A single-chain prediction of HbS beta is essentially identical to normal beta-globin and contains no neighboring molecule, so it cannot reveal the intermolecular interaction.

**10. Try It — worked example: human p53 (UniProt P04637).** From `answers/answer_code/ch12`:

- The AlphaFold model (AF-P04637-F1, 393 residues) has a mean pLDDT of 75: 207 residues very high (> 90), 28 confident, 41 low and 117 very low (< 50).
- Regions with pLDDT < 50 are residues 1–11, 29–65 (the N-terminal transactivation domain), 295–321 (the linker after the DNA-binding domain) and 358–383 (the C-terminal regulatory region) — the known intrinsically disordered regions of p53.
- The mean PAE within the DNA-binding domain (residues 95–292) is 3.5 Å, but 28.8 Å between that domain and the N-terminal region: the domain is confidently predicted, but its position relative to the disordered regions is not.
- The pLDDT profile also shows the confidently predicted tetramerization domain (about residues 325–356) between the two C-terminal disordered segments.

![Answer Figure 12.1: pLDDT along the AlphaFold model of human p53. The DNA-binding domain (about 95–290) and tetramerization domain (about 325–356) are confidently predicted; the N-terminal transactivation region and C-terminal tail have pLDDT below 50.](../figures_and_results/ch12_q10_p53_plddt_R.png)

- Superimposing the DNA-binding domain on the crystal structure 2OCJ (chain A) gives an RMSD of **0.51 Å** over 194 Cα atoms.

Grading: students should report pLDDT (overall and by region), interpret low-pLDDT regions as likely disorder, interpret PAE between domains, and quantitatively compare with an experimental structure where one exists. (Note that the AlphaFold API may return several isoform models; use the canonical `-F1` entry.)
