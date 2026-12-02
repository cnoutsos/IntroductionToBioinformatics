# Chapter 5: Q4 and Q10 in R
build_pssm <- function(sites, p = 0.25) {
  m <- do.call(rbind, strsplit(sites, ""))
  counts <- sapply(1:ncol(m), function(k) table(factor(m[, k], levels = c("A","C","G","T"))))
  log(((counts + p) / (length(sites) + 1)) / p)
}
score_seq <- function(s, pssm) {
  b <- strsplit(s, "")[[1]]
  sum(pssm[cbind(match(b, rownames(pssm)), seq_along(b))])
}
book_sites <- c("CCAAATTAGGAAA", "CCAAATTCGGATA", "CCCATTTCGAAAA", "CCTATTTAGTATA",
                "CCAAATTAGGAAA", "CCAAATTGGCAAA", "TCTATTTTGGAAA", "CCAATTTTCAAAA",
                "CCAAATTAGGAAA", "CCTATTAAGAAAA")
P <- build_pssm(book_sites)
cat("Q4: score", round(score_seq("TCAATTTTCAAAA", P), 2),
    " threshold", round(0.6 * sum(apply(P, 2, max)), 2), "\n")
P2 <- build_pssm(c("TATAAT", "TATAAA", "TATATT", "TAAAAT", "TATGAT"))
for (s in c("TATAAT", "GCGCGC"))
  cat("Q10:", s, round(score_seq(s, P2), 2), " threshold", round(0.6 * sum(apply(P2, 2, max)), 2), "\n")
