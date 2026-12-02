# Chapter 8, Q8: life expectancy by continent in 2007
library(ggplot2)
gapminder <- read.delim("https://raw.githubusercontent.com/jennybc/gapminder/master/inst/extdata/gapminder.tsv")
g07 <- subset(gapminder, year == 2007)
p <- ggplot(g07, aes(continent, lifeExp)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, alpha = 0.6) +
  labs(y = "Life expectancy (years)", title = "2007") + theme_bw()
ggsave("ch08_q8_lifeexp_boxplot_R.png", p, width = 6, height = 4)
spread <- aggregate(lifeExp ~ continent, g07, function(v) c(n = length(v), IQR = IQR(v), range = diff(range(v))))
do.call(data.frame, spread)
