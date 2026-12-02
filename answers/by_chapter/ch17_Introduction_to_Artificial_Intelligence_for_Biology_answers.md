# Chapter 17: Introduction to Artificial Intelligence for Biology

**1.** AI is the broad goal of building systems that perform tasks associated with intelligence. Machine learning is the main approach to AI today: algorithms that learn patterns from data instead of following hand-written rules. Deep learning is a subset of machine learning using multi-layer neural networks that learn their own representations (features) from raw data such as sequences or images.

**2.** (a) Regression, supervised (continuous labeled target). (b) Clustering, unsupervised (no labels). (c) Classification, supervised (labeled pathogenic/benign examples).

**3.** One-hot encoding represents each position as a vector with a single 1 (an L × 4 matrix for DNA); it preserves the exact order and position of every residue but produces an input whose size depends on sequence length. k-mer counting counts every word of length k, producing a fixed-length vector (4^k features) for sequences of any length; it preserves local composition (short words) but discards the positions of the words and long-range order.

**4.** When classes are highly imbalanced, a trivial model can have high accuracy: if 99% of missense variants in a data set are benign, a model that always predicts "benign" is 99% accurate but never detects a pathogenic variant. Better metrics: recall (sensitivity) and precision for the rare class, the F1 score, balanced accuracy, or the area under the precision–recall curve (also Matthews correlation coefficient).

**5.** Homology leakage: with a random split, test proteins will often have close homologs (e.g., > 90% identity) in the training set, so the model can succeed by recognizing near-duplicates — just as BLAST would — and the 95% overestimates performance on genuinely new proteins. Better test: cluster sequences by identity (e.g., CD-HIT or MMseqs2 at 30–40%) and assign whole clusters to training or test sets (or split by protein family); compare with a baseline such as "transfer the label of the best BLAST hit"; report performance as a function of identity to the training set.

**6.** For a batch of training examples, the network makes predictions (forward pass); the loss function measures the error; backpropagation computes the gradient of the loss with respect to every weight (how much a small change in each weight changes the loss); each weight is then updated by a small step in the opposite direction of its gradient, scaled by the learning rate (w ← w − η ∂L/∂w). Repeating this over many batches and epochs reduces the loss.

**7.** A convolutional filter is a small matrix of weights (width × 4 for DNA) that slides along the one-hot-encoded sequence; at each position it computes the sum of the weights corresponding to the bases present — exactly how a PSSM scores a sequence window. High outputs indicate windows matching the filter's preferred pattern, so a trained filter acts as a learned motif (a learned PSSM).

**8.** Self-supervised learning creates training labels from the data themselves — for example by masking some residues and training the model to predict them from the context. It suits biological sequences because hundreds of millions of unlabeled sequences exist, whereas experimental labels (function, structure, fitness) are scarce; predicting masked residues forces the model to learn evolutionary constraints, co-variation and hence aspects of structure and function, which transfer to downstream tasks.

**9.** Any two: training data (population databases, clinical variant collections) come mainly from individuals of European ancestry, so variants and allele frequencies in other populations are under-represented; population allele frequency features are less informative or miscalibrated for under-represented groups (rare-in-reference variants may be common and benign in another population); different linkage-disequilibrium and genetic background affect predictions; labels (clinical classifications) themselves are biased toward well-studied populations.

**10.** The network overfitted: with 64 features, hidden units and only 700 training sequences, it memorized noise in the training data (97% training accuracy) and failed to generalize (56% test accuracy). Remedies (any two): more training data; a simpler model (fewer hidden units) or stronger regularization (weight decay, dropout); early stopping using a validation set; better, biologically informed features (e.g., the motif score); cross-validation to tune hyperparameters.

**11. Try It — effect of noise and sequence length.** Results from `answers/answer_code/ch17` (test accuracy / AUC; Python, using the simulation code of Section 17.9 unchanged, so the baseline column reproduces the book's numbers):

| Model | Baseline (p = 0.15, 100 nt) | Less noise (p = 0.05) | 50-nt sequences |
|---|---|---|---|
| Logistic regression, k-mers | 0.65 / 0.68 | 0.73 / 0.80 | 0.74 / 0.79 |
| Neural network, k-mers | 0.59 / 0.62 | 0.66 / 0.72 | 0.68 / 0.75 |
| Random forest, k-mers | 0.69 / 0.71 | 0.75 / 0.82 | 0.76 / 0.83 |
| Logistic regression, motif score | 0.77 / 0.85 | 0.89 / 0.95 | 0.86 / 0.90 |

The R version gives the same pattern (test accuracy, baseline → p = 0.05 → 50 nt: logistic regression on k-mers 0.64 → 0.73 → 0.76; neural network 0.56 → 0.69 → 0.73; random forest 0.66 → 0.74 → 0.79; motif score 0.74 → 0.90 → 0.87).

Both changes improve every model. With less noise, true sites match TATAAT more exactly, so positive and negative sequences overlap less (a perfect match is rare in random sequence). With shorter sequences, the one motif occurrence is a larger fraction of the sequence (a stronger k-mer signal against less random background), and random sequences have fewer chances to contain a 5-of-6 match by chance, so the motif score also separates the classes better. The biologically informed motif score remains the best feature in every setting, and the neural network remains the worst because it overfits.

**12. Try It — random forest with the motif score added.** Results from `answers/answer_code/ch17` (same data as Section 17.9; hyperparameters tuned on the training set only — 5-fold cross-validation in Python, out-of-bag AUC in R — never on the test set):

| Model (test set) | Python accuracy / AUC | R accuracy / AUC |
|---|---|---|
| Logistic regression, motif score alone (Step 7) | 0.773 / 0.852 | 0.740 / 0.827 |
| Random forest, 64 k-mers + motif score, default settings (500 trees, mtry = 8) | 0.780 / 0.847 | 0.707 / 0.818 |
| Same, tuned (Python: `max_features` = 16, `n_estimators` = 100; R: `mtry` = 16, `ntree` = 1000) | 0.777 / 0.854 | 0.717 / 0.819 |

Tuning: in both languages intermediate values of `mtry`/`max_features` (8–32 variables per split) worked best (Python cross-validated AUC 0.85–0.86, R out-of-bag AUC 0.86–0.88), very small values were worse (Python, 2 variables: 0.81–0.83), and beyond about 500 trees performance no longer changed; all tuned settings differ only slightly. Adding the motif score transforms the forest (test AUC 0.71 → about 0.85 in Python, 0.70 → 0.82 in R), and the motif score becomes by far its most important feature, followed by ATA, AAT, TAA and TAT. But the tuned forest does **not** clearly beat logistic regression on the motif score alone: in Python the two are essentially tied (accuracy 0.78 vs 0.77, AUC 0.854 vs 0.852), and in R the forest is slightly worse (0.72 vs 0.74, AUC 0.82 vs 0.83). The 64 k-mer counts add mostly noise once the motif score is available. Lesson: a single biologically informed feature captures nearly all the signal; a more flexible model and hyperparameter tuning cannot add information that is not in the features, and differences of this size are within the variation between random seeds.
