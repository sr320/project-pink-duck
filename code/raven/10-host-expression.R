# Host differential expression, called by 10-host-expression.sh:
#   Rscript 10-host-expression.R <samples.tsv> <work dir with genes.s{0,1,2}.tsv> <output dir>
#
# Main model ~ rna_batch + treatment. Treatment is applied to buckets, and there are only
# two per arm, so every treatment result is also set against (a) a model with bucket as a
# random effect (limma duplicateCorrelation) and (b) the number of genes that differ
# between the two buckets WITHIN each arm, which is what bucket alone can produce.
suppressPackageStartupMessages({library(DESeq2); library(limma); library(edgeR)})
a <- commandArgs(TRUE); meta <- read.delim(a[1]); H <- a[2]; OUT <- a[3]
rownames(meta) <- meta$sample
meta$treatment <- factor(meta$treatment, c("control", "enriched"))
meta$rna_batch <- factor(meta$rna_batch); meta$bucket <- factor(meta$bucket)

rd <- function(s) { x <- read.delim(file.path(H, sprintf("genes.s%d.tsv", s)), comment.char = "#", check.names = FALSE)
  m <- as.matrix(x[, -(1:6)]); rownames(m) <- sub("^gene-", "", x$Geneid)
  colnames(m) <- basename(dirname(colnames(m))); m[, meta$sample] }
L <- lapply(0:2, rd); tot <- sapply(L, colSums)
# stranded if one direction holds over 80 % of the two directional totals
f2 <- sum(tot[, 3]) / sum(tot[, 2:3]); s <- if (f2 > .8) 2 else if (f2 < .2) 1 else 0
cts <- L[[s + 1]]
write.table(data.frame(sample = meta$sample, treatment = meta$treatment, bucket = meta$bucket, rna_batch = meta$rna_batch,
  assigned_unstranded = tot[, 1], assigned_forward = tot[, 2], assigned_reverse = tot[, 3], strand_used = s,
  genes_detected = colSums(cts >= 10)), file.path(OUT, "count_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene = rownames(cts), cts, check.names = FALSE), file.path(H, "gene_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

keep <- rowSums(cts >= 10) >= 6; cts <- cts[keep, ]
dds <- DESeq(DESeqDataSetFromMatrix(cts, meta, ~ rna_batch + treatment), quiet = TRUE)
res <- results(dds, contrast = c("treatment", "enriched", "control"))
shr <- lfcShrink(dds, coef = "treatment_enriched_vs_control", type = "apeglm", quiet = TRUE)

# bucket as a random effect
y <- calcNormFactors(DGEList(cts)); X <- model.matrix(~ rna_batch + treatment, meta)
v <- voom(y, X); dc <- duplicateCorrelation(v, X, block = meta$bucket)
v <- voom(y, X, block = meta$bucket, correlation = dc$consensus)
fit <- eBayes(lmFit(v, X, block = meta$bucket, correlation = dc$consensus))
lim <- topTable(fit, coef = "treatmentenriched", number = Inf, sort.by = "none")

# between the two buckets of one arm (n = 3 v 3, batch in the model)
within <- function(arm) { m <- droplevels(meta[meta$treatment == arm, ])
  d <- DESeq(DESeqDataSetFromMatrix(cts[, m$sample], m, ~ rna_batch + bucket), quiet = TRUE); sum(results(d)$padj < .05, na.rm = TRUE) }
# the same size of comparison across arms, every control bucket against every enriched one
across <- sapply(c(11, 12), function(e) sapply(c(7, 9), function(k) { m <- droplevels(meta[meta$bucket %in% c(e, k), ])
  d <- DESeq(DESeqDataSetFromMatrix(cts[, m$sample], m, ~ rna_batch + bucket), quiet = TRUE); sum(results(d)$padj < .05, na.rm = TRUE) }))
sm <- rbind(
  c("genes tested", nrow(cts)),
  c("DESeq2 batch + treatment, padj < 0.05", sum(res$padj < .05, na.rm = TRUE)),
  c("  of which higher in enriched", sum(res$padj < .05 & res$log2FoldChange > 0, na.rm = TRUE)),
  c("limma with bucket as random effect, padj < 0.05", sum(lim$adj.P.Val < .05)),
  c("consensus correlation within bucket", round(dc$consensus, 3)),
  c("bucket 7 v 9 (both control), padj < 0.05", within("control")),
  c("bucket 11 v 12 (both enriched), padj < 0.05", within("enriched")),
  c("control bucket v enriched bucket, padj < 0.05 (four pairs)", paste(sort(as.vector(across)), collapse = ", ")))
write.table(data.frame(measure = sm[, 1], value = sm[, 2]), file.path(OUT, "de_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pr <- read.delim(file.path(H, "products.tsv"), header = FALSE, quote = "", col.names = c("gene", "product")); product <- pr$product[match(rownames(cts), pr$gene)]
de <- data.frame(gene = rownames(cts), product, baseMean = round(res$baseMean, 1), log2FC = round(res$log2FoldChange, 3),
  log2FC_shrunk = round(shr$log2FoldChange, 3), pvalue = signif(res$pvalue, 3), padj = signif(res$padj, 3), padj_bucket_random = signif(lim$adj.P.Val, 3))
write.table(de[order(res$pvalue), ], file.path(H, "de_treatment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(head(de[order(res$pvalue), ], 50), file.path(OUT, "de_top50.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ordination
vs <- assay(vst(dds, blind = TRUE)); vb <- removeBatchEffect(vs, meta$rna_batch, design = model.matrix(~ treatment, meta))
p <- prcomp(t(vb[order(-apply(vb, 1, var))[1:2000], ])); ve <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
write.table(data.frame(sample = meta$sample, treatment = meta$treatment, bucket = meta$bucket, rna_batch = meta$rna_batch, round(p$x[, 1:4], 2),
  pct_PC1 = ve[1], pct_PC2 = ve[2]), file.path(OUT, "pca.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (requireNamespace("vegan", quietly = TRUE)) { set.seed(1)
  ad <- vegan::adonis2(dist(t(vs)) ~ rna_batch + treatment + bucket, meta, by = "terms", permutations = 9999)
  write.table(data.frame(term = rownames(ad), as.data.frame(ad), check.names = FALSE), file.path(OUT, "permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE) }

# Candidate host genes fixed in PLAN.md section 2, found by product name
pat <- c(
  "one-carbon" = "S-adenosylmethionine synth|methionine adenosyltransferase|adenosylhomocysteinase|methylenetetrahydrofolate reductase|^methionine synthase|betaine--homocysteine|serine hydroxymethyltransferase|glycine N-methyltransferase|dihydrofolate reductase",
  "DNA methylation" = "DNA \\(cytosine-5\\)-methyltransferase|methylcytosine dioxygenase|methyl-CpG-binding|tRNA \\(cytosine\\(38\\)",
  "histone deacetylation" = "^histone deacetylase|sirtuin",
  "histone methylation" = "lysine-specific demethylase|histone-lysine N-methyltransferase",
  "nitric oxide" = "nitric oxide synthase",
  "innate immunity" = "toll-like receptor|NF-kappa-B|myeloid differentiation primary response|big defensin|lysozyme|interleukin-17",
  "sex / gonad marker" = "vitellogenin|testis-specific serine|tektin|outer dense fiber",
  "digestive gland marker" = "trypsin|chymotrypsin|alpha-amylase|carboxypeptidase [AB]|cathepsin L")
pan <- do.call(rbind, lapply(names(pat), function(k) { i <- grepl(pat[k], de$product, ignore.case = TRUE) & !grepl("inhibitor|neurotrypsin", de$product, ignore.case = TRUE); if (any(i)) cbind(set = k, de[i, ]) }))
write.table(pan[order(pan$set, pan$pvalue), ], file.path(OUT, "candidate_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
idx <- split(match(pan$gene, rownames(cts)), pan$set)
cam <- camera(v, idx, X, contrast = "treatmentenriched")
write.table(data.frame(set = rownames(cam), cam), file.path(OUT, "candidate_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
z <- t(scale(t(vb))); sc <- sapply(idx, function(i) colMeans(z[i, , drop = FALSE], na.rm = TRUE))
write.table(data.frame(sample = rownames(sc), treatment = meta$treatment, bucket = meta$bucket, round(sc, 3), check.names = FALSE), file.path(OUT, "set_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(dds = dds, vst = vs, vst_batch_removed = vb), file.path(H, "host_expression.rds"))
print(sm, quote = FALSE); print(cam)
