# Gene-level methylation, called by 12-methylation.sh:
#   Rscript 12-methylation.R <samples.tsv> <work dir> <output dir> <snp mask yes|no> <host expression dir>
#
# The question to settle first: captured reads are less methylated in enriched oysters. Is
# that (a) the same genes being less methylated, or (b) the capture pulling down a different
# mix of genes? MBD libraries HPB1-6 are all control and HPB7-12 all enriched, so (b) is what
# a less specific capture batch would do. Split the difference into those two parts.
a <- commandArgs(TRUE); meta <- read.delim(a[1]); M <- a[2]; OUT <- a[3]; masked <- a[4]; HX <- a[5]
w <- function(x, f, d = OUT) write.table(x, file.path(d, f), sep = "\t", quote = FALSE, row.names = FALSE)
cl <- read.delim(file.path(M, "classes.tsv")); cl$pct_meth <- round(100 * cl$meth / (cl$meth + cl$unmeth), 2)
cl <- merge(meta[, c("sample", "treatment", "bucket")], cl, sort = FALSE); cl$calls <- cl$meth + cl$unmeth
nuc <- cl[cl$class != "mitochondrion", ]; nuc$pct_calls <- round(100 * nuc$calls / ave(nuc$calls, nuc$sample, FUN = sum), 2)
cl$pct_calls <- NA; cl$pct_calls[cl$class != "mitochondrion"] <- nuc$pct_calls
w(cl[, c("sample", "treatment", "bucket", "class", "sites", "calls", "pct_calls", "pct_meth")], "feature_classes.tsv")

g <- read.delim(file.path(M, "genes.tsv")); g$sample <- factor(g$sample, meta$sample)
me <- xtabs(meth ~ gene + sample, g); un <- xtabs(unmeth ~ gene + sample, g); n <- me + un
class(me) <- class(n) <- "matrix"; tr <- meta$treatment == "enriched"
ok <- rowSums(n >= 20) >= 10; b <- me / n; b[n < 20] <- NA
w(data.frame(gene = rownames(b)[ok], round(b[ok, ], 4), check.names = FALSE), "gene_methylation.tsv", M)
w(data.frame(gene = rownames(b)[ok], n[ok, ], check.names = FALSE), "gene_methylation_calls.tsv", M)

# split of the arm difference over genes with calls in both arms
Mc <- rowSums(me[, !tr]); Nc <- rowSums(n[, !tr]); Me <- rowSums(me[, tr]); Ne <- rowSums(n[, tr])
k <- Nc >= 20 & Ne >= 20; pc <- (Mc / Nc)[k]; pe <- (Me / Ne)[k]; wc <- Nc[k] / sum(Nc[k]); we <- Ne[k] / sum(Ne[k])
all12 <- rowSums(n >= 20) == 12; per <- colMeans(me[all12, ] / n[all12, ])
sp <- rbind(
  c("SNP mask applied", masked),
  c("genes passing (20+ calls in 10+ oysters)", sum(ok)),
  c("genic calls, control: % methylated", round(100 * sum(wc * pc), 2)),
  c("genic calls, enriched: % methylated", round(100 * sum(we * pe), 2)),
  c("difference, points", round(100 * (sum(we * pe) - sum(wc * pc)), 2)),
  c("  from the same genes changing level", round(100 * sum((wc + we) / 2 * (pe - pc)), 2)),
  c("  from a different mix of genes captured", round(100 * sum((we - wc) * (pe + pc) / 2), 2)),
  c("equal-weight mean over genes callable in all 12, control", round(100 * mean(per[!tr]), 2)),
  c("equal-weight mean over genes callable in all 12, enriched", round(100 * mean(per[tr]), 2)),
  c("genes callable in all 12", sum(all12)))
colnames(sp) <- c("measure", "value")

# per gene, quasi-binomial, treatment only: descriptive, since library order = treatment
p <- d <- rep(NA_real_, nrow(me)); for (i in which(ok)) { y <- cbind(me[i, ], n[i, ] - me[i, ]); u <- n[i, ] > 0
  f <- suppressWarnings(glm(y[u, ] ~ tr[u], family = quasibinomial)); z <- summary(f); p[i] <- if (z$dispersion < 1) 2 * pt(-abs(coef(z)[2, 3] * sqrt(z$dispersion)), f$df.residual) else coef(z)[2, 4]
  d[i] <- mean(me[i, tr & u] / n[i, tr & u]) - mean(me[i, !tr & u] / n[i, !tr & u]) }
q <- p.adjust(p, "BH"); r <- data.frame(gene = rownames(me), diff_points = round(100 * d, 2), pvalue = signif(p, 3), padj = signif(q, 3))[ok, ]
f <- file.path(HX, "products.tsv"); if (file.exists(f)) { x <- read.delim(f, header = FALSE, quote = ""); r$product <- x$V2[match(r$gene, x$V1)] }
w(r[order(r$pvalue), ], "gene_methylation_treatment.tsv", M); w(head(r[order(r$pvalue), ], 50), "dm_top50.tsv")
sp <- rbind(sp, c("genes with padj < 0.05, enriched v control", sum(q < .05, na.rm = TRUE)), c("  of which lower in enriched", sum(q < .05 & d < 0, na.rm = TRUE)),
  c("median per-gene difference, points", round(100 * median(d, na.rm = TRUE), 2)))

# baseline for H3: methylation against expression level and variability
f <- file.path(HX, "host_expression.rds"); if (file.exists(f)) { suppressPackageStartupMessages(library(DESeq2)); E <- readRDS(f)$vst_batch_removed
  mb <- rowMeans(b[ok, ], na.rm = TRUE); i <- intersect(names(mb), rownames(E)); lv <- rowMeans(E[i, ]); sdv <- apply(E[i, ], 1, sd); rs <- resid(loess(sdv ~ lv))
  c1 <- cor.test(mb[i], lv, method = "spearman", exact = FALSE); c2 <- cor.test(mb[i], rs, method = "spearman", exact = FALSE)
  sp <- rbind(sp, c("genes with both methylation and expression", length(i)), c("Spearman rho, methylation v expression level", round(c1$estimate, 3)),
    c("Spearman rho, methylation v expression variability (level removed)", round(c2$estimate, 3)))
  dq <- cut(mb[i], quantile(mb[i], 0:10 / 10), include.lowest = TRUE, labels = 1:10)
  w(data.frame(methylation_decile = 1:10, genes = as.vector(table(dq)), mean_methylation = round(100 * tapply(mb[i], dq, mean), 1), mean_expression_vst = round(tapply(lv, dq, mean), 2), residual_sd = round(tapply(rs, dq, mean), 3)), "methylation_by_expression.tsv") }
w(as.data.frame(sp), "methylation_summary.tsv"); print(sp, quote = FALSE)
