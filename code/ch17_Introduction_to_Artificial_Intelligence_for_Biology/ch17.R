# Chapter 17: Introduction to Artificial Intelligence for Biology
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch17_Introduction_to_Artificial_Intelligence_for_Biology/ch17.R

# ---- Section 17.3 Representing biological data ----
one_hot <- function(s) {
  b <- strsplit(s, "")[[1]]
  t(sapply(b, function(x) as.integer(c("A", "C", "G", "T") == x)))
}
oh <- one_hot("TATA"); colnames(oh) <- c("A", "C", "G", "T"); oh

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
set.seed(123)
random_dna <- function(n) paste(sample(c("A","C","G","T"), n, replace = TRUE),
                                collapse = "")
mutate_motif <- function(motif, p = 0.15) {       # add noise to the site
  b <- strsplit(motif, "")[[1]]
  hit <- runif(length(b)) < p
  b[hit] <- sample(c("A","C","G","T"), sum(hit), replace = TRUE)
  paste(b, collapse = "")
}
make_seq <- function(has_site, len = 100, motif = "TATAAT") {
  s <- random_dna(len)
  if (has_site) {
    pos <- sample(1:(len - nchar(motif)), 1)
    substr(s, pos, pos + nchar(motif) - 1) <- mutate_motif(motif)
  }
  s
}
n <- 1000
labels <- rep(c(1, 0), each = n / 2)     # 1 = has site, 0 = no site
seqs <- sapply(labels, make_seq)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
kmers <- apply(expand.grid(rep(list(c("A","C","G","T")), 3)), 1,
               paste, collapse = "")
kmer_counts <- function(s, k = 3) {
  words <- substring(s, 1:(nchar(s) - k + 1), k:nchar(s))
  table(factor(words, levels = kmers))
}
X <- t(sapply(seqs, kmer_counts)); rownames(X) <- NULL
dat <- data.frame(X, site = labels)
dim(X)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
train_idx <- sample(1:n, 0.7 * n)
train <- dat[train_idx, ]
test  <- dat[-train_idx, ]

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
model <- glm(site ~ ., data = train, family = binomial)
prob  <- predict(model, newdata = test, type = "response")
pred  <- ifelse(prob > 0.5, 1, 0)
table(Predicted = pred, Actual = test$site)
mean(pred == test$site)          # test accuracy
mean(ifelse(predict(model, type = "response") > 0.5, 1, 0) == train$site)
auc <- function(prob, y) {               # AUC via the rank (Mann-Whitney) formula
  r <- rank(prob); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
round(auc(prob, test$site), 3)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
shuffled <- train
shuffled$site <- sample(shuffled$site)
m0 <- glm(site ~ ., data = shuffled, family = binomial)
mean(ifelse(predict(m0, newdata = test, type = "response") > 0.5, 1, 0)
     == test$site)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
library(nnet)
nn <- nnet(site ~ ., data = train, size = 5, decay = 0.1,
           maxit = 300, trace = FALSE)
mean(ifelse(predict(nn) > 0.5, 1, 0) == train$site)                # training
mean(ifelse(predict(nn, newdata = test) > 0.5, 1, 0) == test$site) # test

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
best_match <- function(s, motif = "TATAAT") {
  k <- nchar(motif); m <- strsplit(motif, "")[[1]]
  windows <- substring(s, 1:(nchar(s) - k + 1), k:nchar(s))
  max(sapply(strsplit(windows, ""), function(w) sum(w == m)))
}
dat$motif_score <- sapply(seqs, best_match)
train <- dat[train_idx, ]; test <- dat[-train_idx, ]

m2 <- glm(site ~ motif_score, data = train, family = binomial)
p2 <- predict(m2, newdata = test, type = "response")
mean(ifelse(p2 > 0.5, 1, 0) == test$site)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
library(randomForest)                     # install.packages("randomForest")
set.seed(1)
train$site <- factor(train$site); test$site <- factor(test$site)
rf <- randomForest(site ~ . - motif_score, data = train, ntree = 500)
rf_prob <- predict(rf, newdata = test, type = "prob")[, "1"]
mean(ifelse(rf_prob > 0.5, 1, 0) == test$site); round(auc(rf_prob, test$site == "1"), 3)
round(head(sort(importance(rf)[, 1], decreasing = TRUE), 5), 2)
