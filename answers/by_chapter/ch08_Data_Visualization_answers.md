# Chapter 8: Data Visualization

**1. Phases.** Exploratory data analysis (e.g., scatter plot of expression in two conditions reveals an unexpected cluster); quality control and outlier detection (e.g., PCA or box plots reveal a failed sample or batch effect); formal analysis (e.g., checking residuals or p-value histograms); communication (e.g., a volcano plot in a paper).

**2.** **Network graphs** are not used to compare distributions of numeric variables; density plots, histograms, violin plots and box plots are.

**3.** (a) **False** — it must be installed with `install.packages("ggplot2")`. (b) **False** — base R graphics, lattice and others also exist. (c) **True** — plots are built declaratively from data, aesthetic mappings and layers combined with `+`.

**4.** In the first plot, point color is an *aesthetic mapping*: each point is colored according to its value in the `group` column and a legend is created. In the second, color is a *fixed parameter*: every point is red and no legend is produced.

**5.** (a) `geom_point()`; (b) `geom_col()` (`geom_bar()` counts rows instead); (c) `geom_smooth()` (e.g., `method = "lm"`).

**6.** Viewers perceive the *area* of a symbol, not its radius. If radius were proportional to population, a country with twice the population would appear four times as large, exaggerating differences. Making area proportional (`scale_size_area()`, or `sizes=` in seaborn) keeps visual size honest.

**7.** Red–green deficiency is the most common form of color-vision deficiency (≈ 1 in 12 men), so red and green values can look identical; red-green schemes also print poorly in grayscale. Use colorblind-safe palettes such as viridis (sequential) or blue–white–red / RdBu (diverging), or the Okabe–Ito palette for categories.

**8. Try It — life expectancy by continent in 2007.** The box plots (code in `answers/answer_code/ch08`, figures `ch08_q8_*`) show:

| Continent | Countries | IQR (years) | Range (years) |
|---|---|---|---|
| Africa | 52 | 11.6 | 36.8 |
| Americas | 25 | 4.6 | 19.7 |
| Asia | 33 | 10.2 | 38.8 |
| Europe | 30 | 4.8 | 10.0 |
| Oceania | 2 | 0.5 | 1.0 |

**Africa** has the widest interquartile spread (11.6 years) and **Asia** the widest total range (38.8 years, from Afghanistan to Japan); Europe and Oceania are the most uniform.

![Answer Figure 8.1: Life expectancy in 2007 by continent; box plots with individual countries overlaid.](../figures_and_results/ch08_q8_lifeexp_boxplot_R.png)

A good answer notes that Oceania has only two countries, so its box plot is not meaningful, and that jittered points reveal this where a box plot alone would not.
