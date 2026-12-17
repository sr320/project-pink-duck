# MBD read-density analysis, called by 12b-mbd-density.sh:
#   Rscript 12b-mbd-density.R <repo> <work dir> <density work dir> <output dir>
#
# Uses deduplicated MBD fragment counts per gene as an independent proxy for gene-body
# methylation (PLAN.md section 4.3). TMM normalization removes library-wide capture-depth
# shifts; bucket-split checks test whether any treatment signal exceeds bucket variation.
suppressPackageStartupMessages({library(edgeR); library(limma); library(DESeq2)})
a <- commandArgs(TRUE); R <- a[1]; W <- a[2]; D <- a[3]; OUT <- a[4]; set.seed(1)
w <- function(x, f, d = OUT) write.table(x, file.path(d, f), sep = "\t", quote = FALSE, row.names = FALSE)

m <- read.delim(file.path(R, "metadata/samples.tsv")); s <- m$sample
tr <- factor(m$treatment, c("control", "enriched")); bk <- factor(m$bucket)

gf <- read.delim(file.path(D, "gene_fragments.tsv"))
gf$sample <- factor(gf$sample, s)
# Deduplicate gene lengths (same gene appears once per sample)
len_df <- unique(gf[, c("gene", "length_bp")])
len <- setNames(len_df$length_bp, len_df$gene)
cnt <- xtabs(fragments ~ gene + sample, gf); class(cnt) <- "matrix"; cnt <- cnt[, s]
len <- len[rownames(cnt)]

keep <- rowSums(cnt >= 10) >= 6
cnt_k <- cnt[keep, ]; len_k <- len[keep]
dge <- calcNormFactors(DGEList(cnt_k))
log_rpkm <- rpkm(dge, gene.length = len_k, log = TRUE, prior.count = 1)
w(data.frame(gene = rownames(log_rpkm), round(log_rpkm, 4), check.names = FALSE), "mbd_density_logrpkm.tsv", D)

# Differential MBD read density across treatment and the two treatment-ignoring bucket splits
splits <- list("7+9 v 11+12 (treatment)" = c(11, 12), "7+11 v 9+12" = c(9, 12), "7+12 v 9+11" = c(9, 11))
run_split <- function(b_set) {
  t_arm <- as.numeric(m$bucket %in% b_set)
  X <- model.matrix(~ t_arm)
  v0 <- voom(dge, X)
  f0 <- eBayes(lmFit(v0, X))
  n0 <- sum(p.adjust(f0$p.value[, 2], "BH") < .05)
  n0_dn <- sum(p.adjust(f0$p.value[, 2], "BH") < .05 & f0$coefficients[, 2] < 0)
  dc <- duplicateCorrelation(v0, X, block = bk)
  v1 <- voom(dge, X, block = bk, correlation = dc$consensus)
  f1 <- eBayes(lmFit(v1, X, block = bk, correlation = dc$consensus))
  n1 <- sum(p.adjust(f1$p.value[, 2], "BH") < .05)
  c(genes_tested = nrow(cnt_k), limma_plain_fdr05 = n0, of_which_lower = n0_dn,
    limma_bucket_random_fdr05 = n1, within_bucket_cor = round(dc$consensus, 3))
}
sp_tbl <- do.call(rbind, lapply(names(splits), function(k) data.frame(split = k, as.list(run_split(splits[[k]])))))
w(sp_tbl, "mbd_density_by_split.tsv")

# Cross-gene comparisons: MBD density vs CpG % methylation, expression level, and variability
gm <- as.matrix(read.delim(file.path(W, "methylation/gene_methylation.tsv"), row.names = 1, check.names = FALSE))[, s]
mb <- rowMeans(gm, na.rm = TRUE)
md <- rowMeans(log_rpkm)
im <- intersect(names(mb), names(md))
c_meth <- cor.test(md[im], mb[im], method = "spearman", exact = FALSE)

hx <- readRDS(file.path(W, "host-expression/host_expression.rds"))
E <- hx$vst_batch_removed[, s]; E_raw <- hx$vst[, s]
ie <- intersect(names(md), rownames(E))
lv <- rowMeans(E[ie, ]); sdv <- apply(E[ie, ], 1, sd); rs <- resid(loess(sdv ~ lv))
c_lv <- cor.test(md[ie], lv, method = "spearman", exact = FALSE)
c_sd <- cor.test(md[ie], rs, method = "spearman", exact = FALSE)

# Capture stringency vs global CpG methylation
samp <- read.delim(file.path(OUT, "mbd_density_samples.tsv"))
samp <- samp[match(s, samp$sample), ]
full_m <- colMeans(gm[rowSums(is.na(gm)) == 0, ])
c_gen_m <- cor.test(samp$pct_genic, full_m, method = "spearman", exact = FALSE)
c_mt_m <- cor.test(samp$mt_per_million, full_m, method = "spearman", exact = FALSE)

# Across-oyster within-gene correlation between MBD density and expression (batch removed)
bt <- as.numeric(m$rna_batch == "NS")
X1 <- cbind(1, bt); X2 <- cbind(model.matrix(~ bk), bt)
res <- function(x, X) t(lm.fit(X, t(x))$residuals)
PA <- t(replicate(1000, { o <- 1:12; for (b in 0:1) o[bt == b] <- sample(which(bt == b)); o }))
P3 <- as.matrix(expand.grid(1:3, 1:3, 1:3)); P3 <- P3[apply(P3, 1, function(v) length(unique(v)) == 3), ]
ix <- as.matrix(expand.grid(1:6, 1:6, 1:6, 1:6))
PB <- t(apply(ix, 1, function(v) unlist(lapply(1:4, function(b) which(as.integer(bk) == b)[P3[v[b], ]]))))
PB[, unlist(lapply(1:4, function(b) which(as.integer(bk) == b)))] <- PB
permB <- PB[sample(nrow(PB), 1000), ]

cp_fn <- function(X, P, k) {
  B <- t(scale(t(res(E_raw[k, ], X))))
  f <- function(o) {
    A <- t(scale(t(res(log_rpkm[k, o], X))))
    r <- rowSums(B * A) / 11
    c(mean(r, na.rm = TRUE), mean(abs(r) > .7, na.rm = TRUE))
  }
  n <- apply(P, 1, f); o <- f(1:12)
  c(o[1], (1 + sum(n[1, ] >= o[1])) / (1 + ncol(n)), o[2], mean(n[2, ]), (1 + sum(n[2, ] >= o[2])) / (1 + ncol(n)))
}
ca <- cp_fn(X1, PA, ie); cw <- cp_fn(X2, permB, ie)

# Mantel: MBD read density vs CpG % methylation, host expression, and genetic distance (all oysters, batch-removed)
lo <- lower.tri(diag(12)); Dmat <- function(x) as.matrix(dist(t(x)))
gd <- as.matrix(read.delim(file.path(R, "analyses/11-relatedness/genetic_distance.tsv"), row.names = 1, check.names = FALSE))[s, s]
asn <- asin(sqrt(gm[rowSums(is.na(gm)) == 0, ]))
mant <- function(A, B, P) {
  x <- A[lo]; y <- B[lo]; r <- cor(x, y)
  n <- apply(P, 1, function(o) cor(x, B[o, o][lo]))
  c(round(r, 3), signif((1 + sum(n >= r - 1e-12)) / (1 + nrow(P)), 3))
}
D_den <- Dmat(res(log_rpkm, X1))
m_cpg <- mant(D_den, Dmat(res(asn, X1)), PA)
m_exp <- mant(D_den, Dmat(res(E_raw[order(-apply(E_raw, 1, var))[1:5000], ], X1)), PA)
m_gen <- mant(D_den, gd, PA)
m_tr  <- mant(D_den, as.matrix(dist(as.numeric(tr == "enriched"))), PA)

sm <- rbind(
  c("genes tested (>=10 fragments in >=6 oysters)", nrow(cnt_k)),
  c("median genic fragment share, control (%)", round(median(samp$pct_genic[tr == "control"]), 2)),
  c("median genic fragment share, enriched (%)", round(median(samp$pct_genic[tr == "enriched"]), 2)),
  c("Spearman rho, genic fragment share v mean CpG methylation", round(c_gen_m$estimate, 3)),
  c("  p", signif(c_gen_m$p.value, 2)),
  c("Spearman rho, mtDNA fragments/M v mean CpG methylation", round(c_mt_m$estimate, 3)),
  c("  p", signif(c_mt_m$p.value, 2)),
  c("genes overlapping CpG methylation table", length(im)),
  c("Spearman rho across genes, MBD density v CpG % methylation", round(c_meth$estimate, 3)),
  c("genes overlapping host expression", length(ie)),
  c("Spearman rho across genes, MBD density v expression level", round(c_lv$estimate, 3)),
  c("Spearman rho across genes, MBD density v expression variability (level removed)", round(c_sd$estimate, 3)),
  c("within-gene MBD density v expression, all oysters: mean r", round(ca[1], 3)),
  c("  share |r| > 0.7 (shuffled)", sprintf("%.3f (%.3f), p = %.3f", ca[3], ca[4], ca[5])),
  c("within-gene MBD density v expression, within buckets: mean r", round(cw[1], 3)),
  c("  share |r| > 0.7 (shuffled)", sprintf("%.3f (%.3f), p = %.3f", cw[3], cw[4], cw[5])),
  c("Mantel r (p), MBD density v CpG % methylation (all oysters)", sprintf("%s (%s)", m_cpg[1], m_cpg[2])),
  c("Mantel r (p), MBD density v host expression (all oysters)", sprintf("%s (%s)", m_exp[1], m_exp[2])),
  c("Mantel r (p), MBD density v genetic distance (all oysters)", sprintf("%s (%s)", m_gen[1], m_gen[2])),
  c("Mantel r (p), MBD density v treatment (all oysters)", sprintf("%s (%s)", m_tr[1], m_tr[2]))
)
w(data.frame(measure = sm[, 1], value = sm[, 2]), "mbd_density_summary.tsv")
print(sp_tbl, row.names = FALSE); print(sm, quote = FALSE)
