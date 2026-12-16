# Does host expression follow genetic distance among the 12 oysters?
#   Rscript code/raven/14-relatedness-expression.R <repo> <work dir>/host-expression/host_expression.rds
suppressPackageStartupMessages({library(DESeq2); library(vegan)}); a <- commandArgs(TRUE); set.seed(1)
m <- read.delim(file.path(a[1], "metadata/samples.tsv")); s <- m$sample
g <- as.matrix(read.delim(file.path(a[1], "analyses/11-relatedness/genetic_distance.tsv"), row.names = 1, check.names = FALSE))[s, s]
E <- readRDS(a[2])$vst_batch_removed[, s]; gd <- as.dist(g); ed <- dist(t(E))
top <- dist(t(E[order(-apply(E, 1, var))[1:2000], ])); D <- function(x) as.dist(outer(x, x, "!=") * 1)
row <- function(n, t) data.frame(test = n, r = round(t$statistic, 3), p = signif(t$signif, 3))
o <- rbind(row("expression v genetic distance, all genes", mantel(ed, gd, permutations = 9999)),
  row("expression v genetic distance, 2,000 most variable genes", mantel(top, gd, permutations = 9999)),
  row("same, controlling for treatment", mantel.partial(top, gd, D(m$treatment), permutations = 9999)),
  row("genetic distance v different treatment", mantel(gd, D(m$treatment), permutations = 9999)),
  row("genetic distance v different bucket", mantel(gd, D(m$bucket), permutations = 9999)),
  row("genetic distance v different RNA batch", mantel(gd, D(m$rna_batch), permutations = 9999)))
write.table(o, file.path(a[1], "analyses/11-relatedness/expression_mantel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p <- prcomp(t(E[order(-apply(E, 1, var))[1:2000], ])); gc <- cmdscale(gd, 2)
print(o); print(data.frame(s, batch = m$rna_batch, PC1 = round(p$x[, 1], 1), g1 = round(gc[, 1], 3), g2 = round(gc[, 2], 3), mass = m$mass_g))
cat("top PC1 loadings\n"); l <- p$rotation[, 1]; pr <- read.delim(file.path(dirname(a[2]), "products.tsv"), header = FALSE, quote = "")
for (z in list(head(sort(l), 12), tail(sort(l), 12))) print(data.frame(round(z, 3), product = substr(pr$V2[match(names(z), pr$V1)], 1, 70)))
