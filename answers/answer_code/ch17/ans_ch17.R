# Chapter 17, Q11 and Q12 (R)
# The simulation reproduces the code of Section 17.9 exactly (same random-number calls in the
# same order, including the shuffled-label control of Step 5 before the neural network), so the
# baseline numbers match the book.
# Q11: effect of motif noise (p = 0.05) and sequence length (50 nt) on each model.
# Q12: random forest on k-mer counts + motif score, with mtry and ntree tuned on the training set
#      (out-of-bag AUC), compared with logistic regression on the motif score alone.
library(nnet); library(randomForest)
kmers <- apply(expand.grid(rep(list(c("A","C","G","T")), 3)), 1, paste, collapse = "")
auc <- function(prob, y) { r <- rank(prob); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

simulate <- function(p = 0.15, len = 100, n = 1000) {
  set.seed(123)
  random_dna <- function(n) paste(sample(c("A","C","G","T"), n, replace = TRUE), collapse = "")
  mutate_motif <- function(motif) {
    b <- strsplit(motif, "")[[1]]
    hit <- runif(length(b)) < p
    b[hit] <- sample(c("A","C","G","T"), sum(hit), replace = TRUE)
    paste(b, collapse = "")
  }
  make_seq <- function(has_site, motif = "TATAAT") {
    s <- random_dna(len)
    if (has_site) {
      pos <- sample(1:(len - nchar(motif)), 1)
      substr(s, pos, pos + nchar(motif) - 1) <- mutate_motif(motif)
    }
    s
  }
  labels <- rep(c(1, 0), each = n / 2)
  seqs <- sapply(labels, make_seq)
  X <- t(sapply(seqs, function(s) table(factor(substring(s, 1:(len - 2), 3:len), levels = kmers))))
  rownames(X) <- NULL
  best <- sapply(seqs, function(s) max(sapply(strsplit(substring(s, 1:(len - 5), 6:len), ""),
                                             function(w) sum(w == strsplit("TATAAT", "")[[1]]))))
  dat <- data.frame(X, site = labels); dat$motif_score <- unname(best)
  train_idx <- sample(1:n, 0.7 * n)
  list(train = dat[train_idx, ], test = dat[-train_idx, ])
}

experiment <- function(...) {
  d <- simulate(...); train <- d$train; test <- d$test
  f_k <- as.formula(paste("site ~", paste(kmers, collapse = " + ")))
  res <- list()
  m <- glm(f_k, data = train, family = binomial); pr <- predict(m, test, type = "response")
  res$logreg_kmers <- c(mean((pr > 0.5) == test$site), auc(pr, test$site))
  invisible(sample(train$site))                       # Step 5 shuffle (keeps the RNG in step with the book)
  m <- nnet(f_k, data = train, size = 5, decay = 0.1, maxit = 300, trace = FALSE); pr <- predict(m, test)
  res$nnet_kmers <- c(mean((pr > 0.5) == test$site), auc(pr, test$site))
  m <- glm(site ~ motif_score, data = train, family = binomial); pr <- predict(m, test, type = "response")
  res$logreg_motif <- c(mean((pr > 0.5) == test$site), auc(pr, test$site))
  train$site <- factor(train$site); test$site <- factor(test$site)
  set.seed(1)
  m <- randomForest(update(f_k, site ~ .), data = train, ntree = 500)
  pr <- predict(m, test, type = "prob")[, "1"]
  res$rf_kmers <- c(mean((pr > 0.5) == (test$site == "1")), auc(pr, test$site == "1"))
  out <- round(t(sapply(res, identity)), 3); colnames(out) <- c("accuracy", "AUC"); out
}

# ---- Q11 ----
for (cfg in list(list(), list(p = 0.05), list(len = 50))) {
  cat("\nQ11 settings:", if (length(cfg)) paste(names(cfg), cfg, sep = "=") else "baseline (p=0.15, 100 nt)", "\n")
  print(do.call(experiment, cfg))
}

# ---- Q12 ----
d <- simulate(); train <- d$train; test <- d$test
m <- glm(site ~ motif_score, data = train, family = binomial); pr <- predict(m, test, type = "response")
cat(sprintf("\nQ12: logreg, motif score alone        accuracy %.3f  AUC %.3f\n",
            mean((pr > 0.5) == test$site), auc(pr, test$site)))
train$site <- factor(train$site); test$site <- factor(test$site)
f_all <- as.formula(paste("site ~", paste(c(kmers, "motif_score"), collapse = " + ")))
fit_rf <- function(mtry, ntree) { set.seed(1); randomForest(f_all, data = train, mtry = mtry, ntree = ntree) }
rf0 <- fit_rf(8, 500)                                  # defaults: mtry = floor(sqrt(65)) = 8
pr <- predict(rf0, test, type = "prob")[, "1"]
cat(sprintf("Q12: RF k-mers + motif (default)      accuracy %.3f  AUC %.3f\n",
            mean((pr > 0.5) == (test$site == "1")), auc(pr, test$site == "1")))
grid <- expand.grid(mtry = c(2, 4, 8, 16, 32, 65), ntree = c(100, 500, 1000))
grid$oob_auc <- apply(grid, 1, function(g) {          # tuned on out-of-bag predictions: test set untouched
  rf <- fit_rf(g[["mtry"]], g[["ntree"]]); auc(rf$votes[, "1"], train$site == "1") })
print(xtabs(round(oob_auc, 3) ~ mtry + ntree, grid))
b <- grid[which.max(grid$oob_auc), ]
cat(sprintf("Q12: best by OOB AUC: mtry = %d, ntree = %d (OOB AUC %.3f)\n", b$mtry, b$ntree, b$oob_auc))
rf <- fit_rf(b$mtry, b$ntree); pr <- predict(rf, test, type = "prob")[, "1"]
cat(sprintf("Q12: tuned RF k-mers + motif         accuracy %.3f  AUC %.3f\n",
            mean((pr > 0.5) == (test$site == "1")), auc(pr, test$site == "1")))
print(round(head(sort(importance(rf)[, 1], decreasing = TRUE), 5), 2))
