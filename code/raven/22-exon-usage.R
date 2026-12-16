# Differential exon usage and its link to methylation, called by 22-exon-usage.sh.
#   Rscript 22-exon-usage.R <repo> <work dir>
suppressPackageStartupMessages({library(limma); library(edgeR)})
a <- commandArgs(TRUE); R <- a[1]; W <- a[2]; X <- file.path(W, "exon-usage"); OUT <- file.path(R, "analyses/18-exon-usage")
w <- function(x, f, d = OUT) write.table(x, file.path(d, f), sep = "\t", quote = FALSE, row.names = FALSE)
m <- read.delim(file.path(R, "metadata/samples.tsv")); s <- m$sample; bt <- as.numeric(m$rna_batch == "NS")
x <- read.delim(file.path(X, "bins.tsv"), comment.char = "#", check.names = FALSE); y <- as.matrix(x[, -(1:6)]); colnames(y) <- basename(dirname(colnames(y))); y <- y[, s]
gene <- sub(":[0-9]+$", "", x$Geneid); k <- rowSums(y >= 10) >= 6; k <- k & gene %in% names(which(table(gene[k]) >= 2)); y <- y[k, ]; gene <- gene[k]; bin <- x$Geneid[k]
d <- calcNormFactors(DGEList(y)); pr <- read.delim(file.path(W, "host-expression/products.tsv"), header = FALSE, quote = "")
run <- function(t, cv = NULL) { D <- cbind(int = 1, batch = bt, test = t, cv); v <- voom(d, D); diffSplice(lmFit(v, D), geneid = gene, exonid = bin, verbose = FALSE) }
n <- function(q, co, test) sum(topSplice(q, coef = co, test = test, number = Inf)$FDR < .05)
sp <- list("7+9 v 11+12 (treatment)" = c(11, 12), "7+11 v 9+12" = c(9, 12), "7+12 v 9+11" = c(9, 11))
comp <- read.delim(file.path(R, "analyses/17-host-models/tissue_scores.tsv")); comp <- comp$composition_PC1[match(s, comp$sample)]
q <- lapply(sp, function(b) run(as.numeric(m$bucket %in% b))); qc <- lapply(sp, function(b) run(as.numeric(m$bucket %in% b), comp))
o <- data.frame(split = names(sp), genes_tested = length(unique(gene)), bins_tested = nrow(y), genes_F_test = sapply(q, n, "test", "F"), genes_simes = sapply(q, n, "test", "simes"), genes_simes_composition = sapply(qc, n, "test", "simes"))
o <- rbind(o, data.frame(split = "sequencing batch (NS v DB)", genes_tested = o$genes_tested[1], bins_tested = nrow(y), genes_F_test = n(q[[1]], "batch", "F"), genes_simes = n(q[[1]], "batch", "simes"), genes_simes_composition = n(qc[[1]], "batch", "simes")))
w(o, "usage_by_split.tsv"); print(o)
t1 <- topSplice(q[[1]], coef = "test", test = "simes", number = Inf); g1 <- if ("GeneID" %in% names(t1)) t1$GeneID else t1[[1]]
w(head(data.frame(gene = g1, product = pr$V2[match(g1, pr$V1)], bins = t1$NExons, pvalue = signif(t1$P.Value, 3), fdr = signif(t1$FDR, 3)), 25), "usage_top25.tsv"); print(head(t1))
# Variability of usage: SD of each bin's log share of its gene, batch removed, averaged per gene
u <- rowSums(y >= 10) == 12; u <- u & gene %in% names(which(table(gene[u]) >= 2)); l <- cpm(d, log = TRUE, prior.count = 2)[u, ]; gu <- gene[u]
l <- removeBatchEffect(l - apply(l, 2, function(v) ave(v, gu)), bt); sdg <- tapply(apply(l, 1, sd), gu, mean); lv <- tapply(rowMeans(cpm(d, log = TRUE)[u, ]), gu, mean); nb <- table(gu)[names(sdg)]
gm <- read.delim(file.path(W, "methylation/gene_methylation.tsv"), row.names = 1, check.names = FALSE); mb <- rowMeans(gm, na.rm = TRUE); i <- intersect(names(mb), names(sdg))
rs <- resid(loess(sdg[i] ~ lv[i] + log(as.numeric(nb[i])))); c1 <- cor.test(mb[i], rs, method = "spearman", exact = FALSE); c0 <- cor.test(mb[i], sdg[i], method = "spearman", exact = FALSE)
dq <- cut(mb[i], quantile(mb[i], 0:10 / 10), include.lowest = TRUE, labels = 1:10)
w(data.frame(methylation_decile = 1:10, genes = as.vector(table(dq)), mean_methylation = round(100 * tapply(mb[i], dq, mean), 1), usage_sd = round(tapply(sdg[i], dq, mean), 3), residual_usage_sd = round(tapply(rs, dq, mean), 4)), "usage_by_methylation.tsv")
z <- rbind(c("genes with methylation and usage variability", length(i)), c("Spearman rho, methylation v usage variability", round(c0$estimate, 3)), c("  with expression level and bin number removed", round(c1$estimate, 3)), c("  p", signif(c1$p.value, 2)))
w(data.frame(measure = z[, 1], value = z[, 2]), "usage_methylation.tsv"); print(z, quote = FALSE)
