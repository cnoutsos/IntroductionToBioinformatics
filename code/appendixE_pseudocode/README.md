# Appendix E: Pseudocode for Common Bioinformatics Tasks

Files: pseudocode_tasks.R, pseudocode_tasks.py

R (base R only) and Python implementations of the sequence-level tasks E.1–E.9 in Appendix E — reading FASTA, GC content, reverse complement, translation, ORF finding on both strands, motif search on both strands, percent identity of aligned sequences, filtering lowly expressed genes and a simple differential-expression test with Benjamini–Hochberg correction. Each function follows the pseudocode step by step, and both scripts print identical results.

Run from inside the `datasets/` folder:

    Rscript ../code/appendixE_pseudocode/pseudocode_tasks.R
    python3 ../code/appendixE_pseudocode/pseudocode_tasks.py
