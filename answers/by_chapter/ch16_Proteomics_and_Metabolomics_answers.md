# Chapter 16: Proteomics and Metabolomics

**1. Why protein abundance cannot be predicted from mRNA abundance.**
Any three of: (a) translation efficiency differs between mRNAs (codon usage, 5′ UTR structure, microRNAs, regulation of initiation), so equal mRNA levels can give very different synthesis rates; (b) protein half-lives range from minutes to days, so degradation (proteasome, autophagy) shapes the steady-state level independently of mRNA; (c) protein changes lag behind mRNA changes after a stimulus, so a snapshot at one time point compares different phases; (d) post-translational modifications, proteolytic processing and isoforms mean that the "protein" measured may be only one of several proteoforms; (e) secretion, transport and compartmentalization move proteins away from the cells that made them (for example plasma proteins made in the liver). Across genes, mRNA and protein levels are therefore only moderately correlated.

**2. m/z of a 3+ ion of a 1,500.70 Da peptide and isotope spacing.**
m/z = (M + 3 × 1.007276) / 3 = (1500.70 + 3.0218) / 3 = **501.2406**. The isotope peaks are separated by about 1.00336/3 ≈ **0.334** m/z units (one extra neutron shared among three charges); a 0.33 spacing is how the software recognizes a 3+ ion.

**3. ESI versus MALDI.**
ESI ionizes molecules from a liquid stream through a charged needle and produces multiply charged ions ([M+2H]²⁺, [M+3H]³⁺); MALDI ionizes molecules co-crystallized with a matrix on a plate by laser pulses and produces mainly singly charged ions. ESI is the usual choice for proteomics because it works continuously on a flowing liquid and can therefore be coupled online to liquid chromatography, so the thousands of peptides in a digest enter the instrument a few at a time as they elute. Multiple charging also brings peptides into the m/z range where mass analyzers are most accurate and where fragmentation is efficient. MALDI is preferred for rapid analysis of simple samples (bacterial identification, peptide mass fingerprinting) and for imaging tissue sections.

**4. DDA versus DIA.**
In DDA the instrument selects the most intense precursors from each MS1 scan (top-N) and fragments each in turn, then temporarily excludes them; in DIA it fragments all ions within consecutive, predefined m/z windows in every cycle. **DDA produces more missing values** because precursor selection depends on intensity and is partly stochastic: a low-abundance peptide co-eluting with abundant ones may be picked for fragmentation (and identified) in one run but not in another. DIA fragments everything in every run, so a peptide is recorded whenever it is above the detection limit; the price is complex, mixed MS/MS spectra that require spectral libraries and specialized software (DIA-NN, Spectronaut, Skyline).

**5. The target–decoy approach; 2,000 targets and 20 decoys.**
Spectra are searched against a database containing the real (target) protein sequences plus an equal number of decoy sequences (reversed or shuffled) that cannot be present in the sample. Incorrect matches are assumed equally likely to hit targets and decoys, so the number of decoy hits above a score threshold estimates the number of false target hits. Estimated FDR = 20 / 2,000 = **0.01 (1%)** — about 20 of the 2,000 target PSMs are expected to be wrong. (Some definitions use 2 × decoys / (targets + decoys) when targets and decoys compete in one search; the conclusion is the same, about 1%.)

**6. The protein inference problem; HSPA1A and HSPA1B.**
Bottom-up proteomics identifies peptides, not proteins. When a peptide sequence occurs in several proteins (isoforms, paralogs, gene families), it is impossible to know which of them it came from, so assembling a protein list requires inference — usually parsimony (the smallest set of proteins explaining all peptides), with proteins that cannot be distinguished reported together as a protein group, and unique (proteotypic) peptides as the strongest evidence. HSPA1A and HSPA1B are the extreme case: they are encoded by two different genes (both in the MHC class III region) but their canonical protein sequences in UniProt (P0DMV8 and P0DMV9) are identical, so every tryptic peptide is shared and no mass spectrometric measurement can separate them. Software therefore reports the group "P0DMV8;P0DMV9", as in the hands-on file. Distinguishing their contributions would require gene-level data such as RNA-seq reads that cover gene-specific UTRs.

**7. Choosing a quantification strategy.**
(a) **40 human plasma samples:** label-free quantification, ideally DIA — the number of samples is unlimited, tissue samples cannot be metabolically labeled (SILAC is impossible), and 40 samples exceed one TMT set (several TMT plexes with a common reference channel are an alternative). (b) **Two conditions of a yeast culture:** SILAC (yeast can be grown on heavy lysine/arginine, preferably in a lysine and arginine auxotrophic strain); light and heavy cells are mixed before any processing, giving the most precise ratios. (c) **Ten-condition time course in cultured cells:** TMT (a 10- to 18-plex set) — all ten conditions are measured in one LC-MS run, with few missing values between conditions; label-free DIA would also work if more replicates are planned. Accept other well-argued answers.

**8. Why left-shifted imputation is wrong for values missing at random (SERPINH1).**
Left-shifted imputation assumes a missing value means "below the detection limit" and replaces it with a low value (here each sample's mean − 1.8 SD, about 21.7–22 on the log2 scale). For a value missing at random the protein was abundant but not quantified, so the imputed value is far too low and creates an artificial difference (or hides a real one). In `proteomics_lfq.csv`, SERPINH1 has intensities of 2.8–3.6 × 10⁸ in the controls and 1.95–2.19 × 10⁹ in heat_2 and heat_3 (a ~6-fold induction), but heat_1 is 0. Imputing about 2²² ≈ 4 × 10⁶ for heat_1 makes the heat mean lower than the control mean: limma reports log2FC = −0.50 (not significant) instead of a strong increase. Without imputation (Question 12) SERPINH1 has log2FC = 2.46 and adjusted p = 9.2 × 10⁻²³. Better options: impute only values that are probably MNAR (e.g. when a protein is missing in most replicates of a group or has low intensity), use methods such as k-nearest-neighbor imputation for MAR values, or analyze with models that tolerate missing values.

**9. MSI level of a hexose annotated by accurate mass; how to reach level 1.**
An accurate-mass match identifies only the elemental formula (C₆H₁₂O₆ as [M+Na]⁺), shared by glucose, fructose, galactose, mannose and other hexoses. At best this is a **putatively characterized compound class** ("a hexose", MSI level 3; level 4, unequivocal molecular formula, in the Schymanski scheme) — it is not even a putative annotation of a specific compound (level 2). To reach **level 1**, analyze authentic standards of the candidate hexoses under identical conditions in the same laboratory and show that at least two orthogonal properties match — for example retention time (using chromatography that separates the isomers, such as HILIC or GC-MS after derivatization) and the MS/MS (or EI) fragmentation spectrum. Spiking the standard into the sample to show co-elution adds confidence.

**10. Why one metabolite gives several features.**
One compound produces several ions with different m/z (and sometimes slightly different peak shapes), each detected as a separate feature: (1) **adducts** — [M+H]⁺, [M+Na]⁺, [M+K]⁺, [M+NH₄]⁺ in positive mode; [M−H]⁻, [M+Cl]⁻, [M+HCOO]⁻ in negative mode (in the hands-on data, F01 and F21 are proline [M+H]⁺ and [M+Na]⁺ at the same retention time); (2) **isotope peaks** (M+1, M+2 from ¹³C, ³⁴S and others); (3) **in-source fragments**, e.g. loss of water or CO₂, or of the sugar from a glycoside such as rutin, which produces an ion at the m/z of protonated quercetin; (4) **multimers** such as [2M+H]⁺ and multiply charged ions; (5) the same compound measured in positive and negative mode. Tools such as CAMERA, MZmine and MS-DIAL group co-eluting, correlated features related by known mass differences.

**11. Try It — HbC and HbE in silico digests.**
Run `ans_ch16.R` / `ans_ch16.py`. With mature-chain numbering (initiator Met removed):

| Variant | Change | Peptide lost | New tryptic peptides | Monoisotopic mass (Da) | [M+2H]²⁺ m/z |
|---|---|---|---|---|---|
| HbS | Glu6Val | VHLTPEEK | VHLTPVEK | 921.5284 | 461.7715 |
| HbC | Glu6Lys | VHLTPEEK | VHLTPK | 693.4174 | 347.7160 |
| | | | EK | 275.1481 | 138.5813 |
| HbE | Glu26Lys | VNVDEVGGEALGR | VNVDEVGGK | 915.4662 | 458.7404 |
| | | | ALGR | 415.2543 | 208.6344 |

The HbC and HbE substitutions create a new lysine, i.e. a new trypsin cleavage site, so the original peptide is not simply shifted in mass: it is split into two new peptides. (Small dipeptides such as EK are hard to detect in practice; diagnostic assays monitor the larger variant peptide, e.g. VHLTPK for HbC.) For comparison, the normal β-T1 peptide VHLTPEEK has M = 951.5025 and [M+2H]²⁺ = 476.7585.

**12. Try It — limma without imputation.**
Keeping only proteins with at least two observed values in each group leaves **187** proteins (nine are dropped: AAGAB, AHCYL1, AHSA1, BLVRA, FKBP4, HSPA6, HSPH1, KLHL22, TMT1B). R limma fits each protein on its observed values only and finds **12** proteins with adjusted p < 0.05 and |log2FC| > 1:

| Protein | log2FC | adj. p |
|---|---|---|
| HSPA1A;HSPA1B | 3.03 | 6.7 × 10⁻³³ |
| DNAJB1 | 2.69 | 1.1 × 10⁻²⁶ |
| BAG3 | 2.25 | 1.4 × 10⁻²³ |
| SERPINH1 | 2.46 | 9.2 × 10⁻²³ |
| NOP56 | −2.03 | 1.2 × 10⁻¹⁹ |
| HSPB1 | 1.85 | 1.2 × 10⁻¹⁶ |
| CRYAB | 1.67 | 9.4 × 10⁻¹⁴ |
| CHORDC1 | 1.62 | 5.3 × 10⁻¹³ |
| HSPA4L | 1.58 | 1.9 × 10⁻¹² |
| FBL | −1.20 | 2.0 × 10⁻⁷ |
| DNAJA1 | 1.11 | 2.3 × 10⁻⁶ |
| NCL | −1.05 | 9.4 × 10⁻⁶ |

HSPA1A;HSPA1B and SERPINH1 are now correctly detected (their randomly missing values are no longer replaced by artificially low values). **HSPA6 disappears**: it has no value in any control sample (log2 heat mean 25.69, controls NA, NA, NA), so the control mean — and therefore a fold change — cannot be estimated at all; the same filter also drops HSPH1, which in this data set is likewise undetected in all three controls. Proteins that are "on/off" between conditions need either imputation (with the MNAR assumption made explicit) or a separate presence/absence report. The p-values are extraordinarily small because in this *simulated* data set every protein has the same noise level, so limma's empirical Bayes prior gets infinite degrees of freedom (all proteins share one variance); real data are never this tidy. (The Python port of limma in inmoose does not accept missing values, so `ans_ch16.py` uses ordinary t-tests on the observed values: 9 proteins pass, including HSPA1A;HSPA1B with adj. p = 0.021 and SERPINH1 with adj. p = 0.042.)

**13. Try It — univariate tests on the metabolite features.**
t-tests on log2 peak areas (dry vs. wet, 4 vs. 4) with Benjamini–Hochberg correction give **9 features** significant at FDR 5% (identical in R and Python):

| Feature | Candidate | log2FC (dry − wet) | adj. p |
|---|---|---|---|
| F09 | raffinose [M+Na]⁺ | 2.46 | 1.9 × 10⁻⁷ |
| F26 | unknown (disaccharide m/z, RT 3.96) | 1.62 | 5.9 × 10⁻⁵ |
| F01 | proline [M+H]⁺ | 3.28 | 6.8 × 10⁻⁵ |
| F21 | proline [M+Na]⁺ | 3.39 | 7.4 × 10⁻⁵ |
| F08 | sucrose/trehalose [M+Na]⁺ | 1.36 | 0.0011 |
| F19 | abscisic acid [M+H]⁺ | 2.05 | 0.0011 |
| F24 | unknown | −1.52 | 0.0079 |
| F02 | GABA [M+H]⁺ | 1.27 | 0.0094 |
| F07 | hexose [M+Na]⁺ | 1.19 | 0.0116 |

These are exactly the features with the largest absolute PC1 loadings (F09, F21, F01, F08, F26, F19, F24, F07, F02 occupy nine of the ten largest |loadings|; the tenth, theanine F12, decreases but does not reach significance). PC1 is therefore essentially the "drought response" axis: positive loadings for the accumulating osmolytes and ABA, negative for the one decreasing unknown. Note that F01 and F21 are the same metabolite and should be counted once.

*Note on the in-text Try It (annotation at 10 ppm):* with 10 ppm tolerance, F11 (theobromine [M+H]⁺, 0.54 ppm) also matches glucose and fructose [M+H]⁺ at 7.93 ppm, and F07 (hexose [M+Na]⁺) also matches theobromine [M+Na]⁺ at −5.89 ppm. Theobromine (C₇H₈N₄O₂, 180.0647) and hexoses (C₆H₁₂O₆, 180.0634) have the same nominal mass and differ by only about 7 ppm, so a tolerance wider than the instrument's actual mass accuracy adds false candidates; the tolerance should be set from the observed mass error of known compounds (here all true matches were within 3.5 ppm).

**In-text Try It (HbC).** See Question 11: the Glu6Lys change creates a new trypsin site, so β-T1 becomes VHLTPK + EK rather than a shifted VHLTPxEK peptide.
