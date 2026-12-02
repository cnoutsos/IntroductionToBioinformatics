# Chapter 7: R and Python for Bioinformatics

**1. Scripts versus spreadsheets.** Any three of: every step is recorded, so the analysis is reproducible and can be rerun after data change; scripts scale to millions of rows and many files; loops and functions automate repetitive tasks; access to statistical and bioinformatics packages (DESeq2, Biopython); spreadsheets silently alter data (e.g., gene names such as *SEPT2* converted to dates); code can be version-controlled, reviewed and shared.

**2. Outputs.**

(a) `2 4 6`; (b) `11 22 13 24` (recycling); (c) `"TRUE" "5" "A"` (coercion to character); (d) `10 12 14`; (e) `[1, 2, 3, 1, 2, 3]` (list repetition); (f) `[2 4 6]` (element-wise multiplication).

**3. Indexing.**

R: `x[1]` returns **10** (1-based) and `x[-1]` returns **20 30** (all except the first). Python: `x[1]` returns **20** (0-based) and `x[-1]` returns **30** (the last element).

**4. Longest protein.**

```r
len <- c(alpha = 142, beta = 147, myoglobin = 154, neuroglobin = 151)
names(which.max(len))
## [1] "myoglobin"
```

```python
lengths = {"alpha": 142, "beta": 147, "myoglobin": 154, "neuroglobin": 151}
print(max(lengths, key=lengths.get))
## myoglobin
```

**5. Data frame versus matrix.** Both are two-dimensional. A matrix holds a single data type (all numeric or all character). A data frame is a list of equal-length columns, each of which can have a different type (e.g., gene names as character, counts as integers, p-values as numeric); it is the standard structure for tables, statistics and ggplot2/seaborn.

**6. Workspaces.** A saved workspace can silently carry objects from earlier analyses into a new session, so results may depend on hidden state rather than on the script; this undermines reproducibility. Start from a clean session and regenerate everything from the script. In Jupyter, the equivalent practice is *Restart Kernel and Run All Cells* before sharing a notebook, and avoiding out-of-order cell execution.

**7. Highest mean in control samples.**

```r
names(which.max(rowMeans(counts[, 1:3])))
## [1] "GENE016"
```

```python
print(counts.iloc[:, :3].mean(axis=1).idxmax())
## GENE016
```

**8. Try It — calculations.** (a) 1 + 2 × (3 + 4) = **15**; (b) ln(4³ + 3² + 1) = ln(74) = **4.3041**; (c) √(7 × 3) = √21 = **4.5826**; (d) (3/7)² = **0.1837**. In R use `log()` and `sqrt()`; in Python `math.log()` and `math.sqrt()` (and `**` rather than `^` for powers).
