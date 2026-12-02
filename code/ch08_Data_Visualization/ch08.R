# Chapter 8: Data Visualization
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch08_Data_Visualization/ch08.R

# ---- Section 8.4 Base R graphics ----
x <- 1:50
plot(x, sin(x), type = "l", col = "blue", lwd = 3,
     xlab = "x = 1:50", ylab = "sin(x)")

hist(rnorm(1000), breaks = 30, main = "1000 random normal values")
boxplot(len ~ supp, data = ToothGrowth, ylab = "Tooth length")
barplot(c(A = 3, B = 7, C = 5))

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
library(ggplot2)
ggplot(cars)                           # 1. data: a blank canvas
ggplot(cars) + aes(x = speed, y = dist)  # 2. mappings: axes appear
ggplot(cars) + aes(x = speed, y = dist) + geom_point()   # 3. points

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
ggplot(cars) +
  aes(x = speed, y = dist) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "Speed and Stopping Distances of Cars",
       x = "Speed (MPH)", y = "Stopping Distance (ft)",
       caption = "Dataset: 'cars'") +
  theme_bw()

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
url <- "https://bioboot.github.io/bimm143_S20/class-material/up_down_expression.txt"
genes <- read.delim(url)
head(genes, 3)
table(genes$State)

p <- ggplot(genes) +
  aes(x = Condition1, y = Condition2, col = State) +
  geom_point()
p + scale_colour_manual(values = c("blue", "gray", "red")) +
  labs(title = "Gene Expression Changes Upon Drug Treatment",
       x = "Control (no drug)", y = "Drug treatment")

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
library(dplyr)
url <- "https://raw.githubusercontent.com/jennybc/gapminder/master/inst/extdata/gapminder.tsv"
gapminder <- read.delim(url)
gap <- gapminder %>% filter(year == 1957 | year == 2007)

ggplot(gap) +
  geom_point(aes(x = gdpPercap, y = lifeExp, color = continent, size = pop),
             alpha = 0.7) +
  scale_size_area(max_size = 10) +
  facet_wrap(~year) +
  theme_bw()

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# geom_line()       # line graphs
# geom_col()        # bar charts of values you supply (geom_bar() counts rows)
# geom_histogram()  # histograms
# geom_boxplot()    # box plots
# geom_violin()     # violin plots
# geom_jitter()     # points spread slightly to avoid overplotting
# geom_tile()       # heat maps
# geom_text()       # text labels

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
top5 <- gapminder %>% filter(year == 2007) %>% arrange(desc(pop)) %>% head(5)
ggplot(top5) +
  aes(x = reorder(country, pop), y = pop / 1e6, fill = continent) +
  geom_col() +
  coord_flip() +
  labs(x = NULL, y = "Population (millions)")

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
library(pheatmap)
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
pheatmap(log2(counts + 1), scale = "row")

# ---- Section 8.6 Saving figures ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# ggsave("cars_plot.png", width = 6, height = 4, dpi = 300)
# ggsave("cars_plot.pdf", width = 6, height = 4)

# ---- Section 8.7 Hands-on: exploring an RNA-seq count table visually ----
library(ggplot2)
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
long <- data.frame(gene   = rep(rownames(counts), times = ncol(counts)),
                   sample = rep(colnames(counts), each = nrow(counts)),
                   count  = unlist(counts, use.names = FALSE))
long$condition <- ifelse(grepl("^ctrl", long$sample), "control", "treated")
head(long, 3)

p1 <- ggplot(long, aes(sample, log2(count + 1), fill = condition)) +
  geom_boxplot() + geom_jitter(width = 0.1, size = 0.8) +
  labs(y = "log2(count + 1)") + theme_bw()
ggsave("count_boxplots.png", p1, width = 6, height = 4)

means <- data.frame(gene = rownames(counts),
                    ctrl = rowMeans(counts[, 1:3]),
                    trt  = rowMeans(counts[, 4:6]))
p2 <- ggplot(means, aes(log2(ctrl + 1), log2(trt + 1), label = gene)) +
  geom_abline(linetype = "dashed", color = "gray") +
  geom_point() +
  geom_text(data = subset(means, abs(log2((trt + 1) / (ctrl + 1))) > 1),
            vjust = -0.8, size = 3, color = "red") +
  labs(x = "Control, log2(mean + 1)", y = "Treated, log2(mean + 1)") + theme_bw()
ggsave("ctrl_vs_trt.png", p2, width = 5, height = 5)
