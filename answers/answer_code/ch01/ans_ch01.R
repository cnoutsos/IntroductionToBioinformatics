# Chapter 1, Review Question 9: genes in the neighborhood of human HBB (NCBI Gene)
library(rentrez)
q <- paste('"Homo sapiens"[Organism] AND 11[Chromosome] AND 5200000:5300000[Base Position]',
           'AND alive[prop] AND genetype protein coding[Properties]')
ids <- entrez_search(db = "gene", term = q, retmax = 50)$ids
Sys.sleep(1)   # NCBI allows 3 requests per second without an API key
summ <- entrez_summary(db = "gene", id = ids)
tab <- data.frame(start = sapply(summ, function(g) as.numeric(g$genomicinfo$chrstart[1])),
                  name  = sapply(summ, function(g) g$name),
                  description = sapply(summ, function(g) g$description))
tab[order(tab$start), ]
