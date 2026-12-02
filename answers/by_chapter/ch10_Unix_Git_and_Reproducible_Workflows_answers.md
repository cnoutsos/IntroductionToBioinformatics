# Chapter 10: Unix, Git and Reproducible Workflows

**1.** An absolute path gives the full location from the root of the file system and works from anywhere, e.g. `/Users/maria/bioinfo/datasets/hbb_protein.fasta`. A relative path is interpreted from the current working directory, e.g. `datasets/hbb_protein.fasta` when you are in `/Users/maria/bioinfo`, or `../datasets/hbb_protein.fasta` from a sibling folder.

**2.** (a) Creates `project/` (and any missing parent directories, because of `-p`) with two subdirectories, `data` and `results`, using brace expansion. (b) Lists the files ending in `.fastq.gz` and counts them (the number of lines of output). (c) Removes the header lines, deletes newline characters and counts the remaining characters: the total number of residues in all sequences (2,243 for `human_proteins.fasta`).

**3.**

```bash
grep ">" proteins.fasta | grep -c "Homo sapiens"
```

(or `grep -c "^>.*Homo sapiens" proteins.fasta`). For `human_proteins.fasta` the answer is 15.

**4.** The shell uses spaces to separate a command's arguments, so `my file.txt` is read as two files, `my` and `file.txt`. Names with spaces must be quoted or escaped every time, which is error-prone in scripts and loops, and many bioinformatics tools do not handle them.

**5.** `>` redirects output to a file, creating it or **overwriting** its contents; `>>` **appends** output to the end of the file.

**6.** A conda environment records and isolates the exact versions of every tool and library an analysis uses, so different projects do not conflict and the same environment can be recreated on another computer or later (`conda env export > environment.yml`, then `conda env create -f environment.yml`), making results reproducible.

**7. Pseudocode.**

```
START
  Open the count table
  Read the header line; write it to the output
  FOR each remaining line (one gene):
      Split the line into the gene ID and the counts
      Set total = sum of the counts
      IF total >= 10:
          Write the line to the output
  Report how many genes were kept
END
Input: count table (genes x samples); Output: filtered count table
```

Implemented in awk, Python and R in `answers/answer_code/ch10`; for `rnaseq_counts.csv`, 16 of 20 genes are kept.

**8.** `git add` stages changes (selects what will go into the next snapshot); `git commit` records the staged snapshot permanently in the local repository's history with a message; `git push` uploads local commits to a remote repository such as GitHub.

**9.** Git is designed for text files that change in small increments; it stores every version of every file, so large binary data files make the repository huge, slow to clone and push, and may exceed hosting limits (GitHub warns at 50 MB and blocks files over 100 MB). Raw data belong in data archives (SRA, GEO, Zenodo) or institutional storage; record their location and checksums in the repository instead, and list data folders in `.gitignore`.

**10. Try It.** A model sequence of commands is in `answers/answer_code/ch10/q10_git_repository.sh`. A complete answer shows a public (or shared) GitHub repository with: a README describing the contents and how to run the code; a `.gitignore`; scripts organized by chapter; at least three commits with informative messages (e.g., "Add Chapter 7 script reading the count table" rather than "update"); and no large data files.
