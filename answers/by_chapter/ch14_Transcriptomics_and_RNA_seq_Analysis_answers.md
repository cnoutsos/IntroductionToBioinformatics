# Chapter 14: Transcriptomics and RNA-seq Analysis

**1.** Differential expression tests compare the difference between conditions with the natural variability *between independent biological samples*; without biological replicates that variability cannot be estimated, so no valid test (p-value) is possible, and results cannot be generalized beyond the individual samples. Technical replicates (re-sequencing or re-preparing the same RNA) measure only technical noise, which is much smaller than biological variation, so using them would greatly underestimate variance and produce many false positives.

**2.** Treatment is completely **confounded** with sequencing run (batch): any run-to-run technical difference is indistinguishable from a treatment effect. It **cannot** be fixed computationally — including batch in the model is impossible because batch and treatment carry the same information, and batch-correction methods would remove the treatment effect too. The experiment must be redesigned with conditions balanced across runs (or at least some samples of each condition in each run).

**3.** RNA-seq reads derive from spliced transcripts, so many reads span exon–exon junctions that are separated by introns in the genome; the aligner must split such reads across the intron. Genomic DNA reads come from contiguous genome sequence, so no splicing needs to be modeled (large gaps in DNA alignments indicate structural variants instead).

**4.** Any two: annotation (GTF) from a different genome build or with different chromosome names than the alignment (e.g., "chr10" vs "10"); wrong strandedness setting (`-s`); paired-end options mismatched (e.g., not using `-p --countReadPairs` for paired data, so reads rather than fragments are counted); many reads from rRNA or intronic/intergenic regions (poor poly(A) selection, genomic DNA contamination, degraded RNA, nuclear RNA); many multi-mapping reads discarded; counting features other than exons by mistake.

**5.** DESeq2 models the raw counts with a negative binomial distribution whose variance depends on the count scale, and performs its own normalization (size factors). TPMs are already normalized (and length-scaled) continuous values that no longer reflect the number of reads measured, so the mean–variance relationship and the statistical model would be wrong; the resulting p-values would be invalid.

**6.** Overdispersion means that the variance of counts between biological replicates is larger than the mean, whereas a Poisson distribution assumes variance = mean (appropriate only for pure technical sampling). The negative binomial adds a gene-specific dispersion parameter (variance = μ + αμ²), capturing the extra biological variability; using Poisson would underestimate the variance and give far too many false positives.

**7.** With only a few replicates, the variance (dispersion) of each gene is estimated very imprecisely: some genes will by chance look extremely consistent (tiny dispersion → false positives) and others very variable (→ loss of power). Because genes with similar expression levels have similar dispersions, DESeq2 fits a trend of dispersion vs. mean across thousands of genes and shrinks each gene's estimate toward it — borrowing information across genes to obtain stable estimates. The fewer the replicates, the noisier the gene-wise estimates and the more the shrinkage helps.

**8.** Gene 1 (LFC = 0.15, padj = 10⁻⁸): statistically very convincing, but the effect is tiny (about an 11% increase, 2^0.15 = 1.11) and may be of little biological importance; small effects become significant with high expression and precise estimates. Gene 2 (LFC = 3.2, padj = 0.08): a large, ~9-fold change that is not significant at FDR 5% — probably a low-count or highly variable gene with little power; it is a candidate for follow-up with more replicates or qPCR, but should not be reported as differentially expressed. Always consider effect size and significance together (e.g., padj < 0.05 and |LFC| > 1).

**9.** GENE016's replicates are highly variable (control counts 1171, 1059 and 702; treated 850, 850 and 819), so the between-replicate variance is large relative to the small (≈ 1.3-fold, LFC −0.39) difference in means. The test compares the difference with the uncertainty, and here the uncertainty dominates (p = 0.15, padj = 0.41). High counts alone do not guarantee significance.

**10.** Extraction date (a technical batch) is a larger source of variation than the treatment. Check whether batch is confounded with treatment; if the design is balanced, include batch in the model (`design = ~ batch + condition`), inspect whether the treatment effect becomes visible after accounting for batch (e.g., PCA after `limma::removeBatchEffect`), and investigate the cause (RNA quality, protocol changes). If batch and treatment are confounded, the effect of treatment cannot be estimated reliably.

**11. Try It — dexamethasone RNA-seq.**

The full FASTQ → QC → trimming → STAR → featureCounts pipeline for the A549 chromosome 10 data set is in `answers/answer_code/ch14/ch14_a549_pipeline.sh`; it requires downloading several hundred megabytes and about 8 GB of memory for STAR. The worked results below use the published *airway* data set (Bioconductor package `airway`; GEO GSE52778), in which four primary human airway smooth-muscle cell lines were each left untreated or treated with 1 µM dexamethasone for 18 h. Because each cell line was measured in both conditions, the design includes the cell line: `design = ~ cell + dex`.

Results (`ans_ch14.R`; DESeq2, genes with ≥ 10 reads, α = 0.05):

- 22,369 genes with ≥ 10 reads (17,165 retain an adjusted p-value after DESeq2's independent filtering of low-count genes); **4,030 genes significant at padj < 0.05** (2,208 up, 1,822 down). PyDESeq2 (`ans_ch14.py`) finds 3,923 (2,156 up, 1,767 down), with the same top genes.
- Top genes by adjusted p-value:

| Gene | Mean count | log2 FC | padj |
|---|---|---|---|
| SPARCL1 | 997 | 4.57 | 7 × 10^−132 |
| CACNB2 | 495 | 3.29 | 4 × 10^−131 |
| DUSP1 | 3,409 | 2.95 | 2 × 10^−125 |
| SAMHD1 | 12,703 | 3.77 | 3 × 10^−125 |
| MAOA | 2,342 | 3.35 | 2 × 10^−119 |
| GPX3 | 12,286 | 3.73 | 7 × 10^−108 |
| STEAP2 | 3,009 | 1.98 | 1 × 10^−102 |
| NEXN | 5,393 | 2.04 | 3 × 10^−99 |
| MT2A | 3,656 | 2.21 | 4 × 10^−93 |
| ADAMTS1 | 30,315 | 2.35 | 4 × 10^−87 |

- Classic glucocorticoid-response genes are strongly induced, which serves as a positive control: *FKBP5* (LFC 4.0), *TSC22D3*/GILZ (3.2), *PER1* (3.2), *KLF15* (4.5), *ZBTB16* (7.4), *DUSP1* (2.9) and *CRISPLD2* (2.6), all with padj < 10^−10.
- The volcano plot shows more induced than repressed genes, and the most significant genes are induced. The heat map of the top 20 genes shows 16 induced genes and 4 repressed genes (*CXCL12*, *ADAM12*, *VCAM1*, *KCTD12*); treated and untreated samples cluster separately, and every cell line responds in the same direction.

![Answer Figure 14.1: Volcano plot of the airway dexamethasone experiment (DESeq2, design ~ cell + dex). Red and blue: padj < 0.05 and |log2 FC| > 1.](../figures_and_results/ch14_q11_volcano_R.png)

![Answer Figure 14.2: Row-scaled expression (variance-stabilized) of the 20 most significant genes; columns are annotated by treatment and cell line.](../figures_and_results/ch14_q11_heatmap_R.png)

For the A549 chr10 subset itself, expect far fewer significant genes, because only one chromosome is analyzed and the 25-minute treatment is very short; immediate-early genes on chromosome 10 would be the first candidates.
