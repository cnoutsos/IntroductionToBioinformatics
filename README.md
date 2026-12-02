# Introduction to Bioinformatics: From Sequences and Structures to Artificial Intelligence

<img src="images/cover.jpg" alt="Book cover" width="260" align="right">

**Christos Noutsos** · Undergraduate textbook · *Hands-on in R, Python and the command line*

ISBN 9798234257796 · Author website: <https://cnoutsos.github.io>

This repository holds the companion materials for the book: every code example from the 18 chapters, the data sets from Appendix C, and the answer key to the end-of-chapter Review Questions.

<br clear="right">

## Contents

| Folder | Contents |
|---|---|
| [`datasets/`](datasets/) | All data sets from Appendix C, with a README and scripts to regenerate or download them |
| [`code/chNN_<title>/`](code/) | Every R, Python and shell example from each chapter (`chNN.R`, `chNN.py`, `chNN.sh`), plus helper scripts |
| [`code/appendixE_pseudocode/`](code/appendixE_pseudocode/) | Appendix E pseudocode tasks in R and Python |
| [`answers/`](answers/) | Answer key (Word, PDF and per-chapter Markdown), answer scripts and their figures |

## Chapters

| # | Chapter | Code |
|---|---|---|
| 1 | What Is Bioinformatics? | [ch01](code/ch01_What_Is_Bioinformatics/) |
| 2 | Biological Databases and Data Formats | [ch02](code/ch02_Biological_Databases_and_Data_Formats/) |
| 3 | Pairwise Sequence Alignment | [ch03](code/ch03_Pairwise_Sequence_Alignment/) |
| 4 | Database Searching with BLAST | [ch04](code/ch04_Database_Searching_with_BLAST/) |
| 5 | Scoring Matrices, Profiles and Remote Homology | [ch05](code/ch05_Scoring_Matrices_Profiles_and_Remote_Homology/) |
| 6 | Multiple Sequence Alignment and Molecular Phylogenetics | [ch06](code/ch06_Multiple_Sequence_Alignment_and_Molecular_Phylogenetics/) |
| 7 | R and Python for Bioinformatics | [ch07](code/ch07_R_and_Python_for_Bioinformatics/) |
| 8 | Data Visualization | [ch08](code/ch08_Data_Visualization/) |
| 9 | Writing Functions and Unsupervised Learning | [ch09](code/ch09_Writing_Functions_and_Unsupervised_Learning/) |
| 10 | Unix, Git and Reproducible Workflows | [ch10](code/ch10_Unix_Git_and_Reproducible_Workflows/) |
| 11 | Structural Bioinformatics | [ch11](code/ch11_Structural_Bioinformatics/) |
| 12 | Protein Structure Prediction in the Age of AI | [ch12](code/ch12_Protein_Structure_Prediction_in_the_Age_of_AI/) |
| 13 | Genome Informatics and High-Throughput Sequencing | [ch13](code/ch13_Genome_Informatics_and_High_Throughput_Sequencing/) |
| 14 | Transcriptomics and RNA-seq Analysis | [ch14](code/ch14_Transcriptomics_and_RNA_seq_Analysis/) |
| 15 | Functional Annotation and Interpretation of Gene Lists | [ch15](code/ch15_Functional_Annotation_and_Interpretation_of_Gene_Lists/) |
| 16 | Proteomics and Metabolomics | [ch16](code/ch16_Proteomics_and_Metabolomics/) |
| 17 | Introduction to Artificial Intelligence for Biology | [ch17](code/ch17_Introduction_to_Artificial_Intelligence_for_Biology/) |
| 18 | Designing and Reporting a Bioinformatics Research Project | [ch18](code/ch18_Designing_and_Reporting_a_Bioinformatics_Research_Project/) |

## Quick start

Run the examples from inside `datasets/`:

```bash
git clone https://github.com/cnoutsos/IntroductionToBioinformatics.git
cd IntroductionToBioinformatics/datasets
bash    ../code/ch04_Database_Searching_with_BLAST/ch04.sh
Rscript ../code/ch07_R_and_Python_for_Bioinformatics/ch07.R
python3 ../code/ch07_R_and_Python_for_Bioinformatics/ch07.py
```

## Software

R ≥ 4.3 (Biostrings, bio3d, DESeq2, limma, ape, phangorn, rentrez, ggplot2, pheatmap, randomForest, httr, jsonlite; airway and org.Hs.eg.db for the answer key), Python ≥ 3.10 (biopython, pandas, numpy, matplotlib, seaborn, scipy, statsmodels, scikit-learn, pydeseq2, pysam, pyteomics, inmoose), and BLAST+, HMMER, MUSCLE 5, MAFFT, FastTree, IQ-TREE 2, EMBOSS, bwa, samtools, bcftools and FastQC. Two commands install everything:

```bash
conda create -n bioinfo-book -c conda-forge -c bioconda python=3.11 r-base=4.3 \
    biopython pandas scikit-learn seaborn statsmodels pydeseq2 pysam pyteomics \
    blast hmmer muscle mafft fasttree iqtree emboss bwa samtools bcftools fastqc \
    bioconductor-biostrings bioconductor-deseq2 bioconductor-limma \
    bioconductor-airway bioconductor-org.hs.eg.db r-ape r-phangorn r-bio3d \
    r-rentrez r-ggplot2 r-pheatmap r-randomforest r-httr r-jsonlite
conda activate bioinfo-book && pip install inmoose
```

All non-illustrative code was run end to end in a clean copy of `datasets/` (R 4.3.3, Python 3.11, BLAST+ 2.12, HMMER 3.3, MUSCLE 5.2, MAFFT 7, IQ-TREE 2.0.7, FastTree 2.1).

## Notes

- Values that come from live databases (NCBI, UniProt, AlphaFold DB, g:Profiler) were obtained in September–October 2026 and will change over time.
- The synthetic data files are teaching examples and do not represent real measurements.
- Larger third-party data used in some examples is not redistributed here; `datasets/download_external_data.sh` fetches it.
