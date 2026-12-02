# Chapter 7 answers (R)
c(1, 2, 3) * 2                         # Q2a
c(1, 2, 3, 4) + c(10, 20)              # Q2b (recycling)
c(TRUE, 5, "A")                        # Q2c (coercion to character)
x <- 10:15; x[x %% 2 == 0]             # Q2d
x <- c(10, 20, 30); x[1]; x[-1]        # Q3
len <- c(alpha = 142, beta = 147, myoglobin = 154, neuroglobin = 151)   # Q4
names(which.max(len))
counts <- read.csv("rnaseq_counts.csv", row.names = 1)                  # Q7
names(which.max(rowMeans(counts[, 1:3])))
1 + 2 * (3 + 4)                        # Q8a
log(4^3 + 3^2 + 1)                     # Q8b
sqrt((4 + 3) * (2 + 1))                # Q8c
((1 + 2) / (3 + 4))^2                  # Q8d
