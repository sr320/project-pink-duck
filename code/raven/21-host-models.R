# Phase 1, host models (raven): tissue composition, relatedness, co-expression modules.
#   /usr/bin/Rscript code/raven/21-host-models.R <repo> <work dir>
#
# 1. Tissue composition: marker sets named here by product, each kept only if its genes
#    rise and fall together more than random genes of the same expression level do.
# 2. Expression ~ batch + treatment with kinship and bucket as random effects. One variance
#    share for all genes (REML summed over genes), then limma-trend on the whitened data.
# 3. WGCNA, with a leave-one-oyster-out check because n = 12 is below the 15 its authors advise.
# Every treatment test is repeated for the other two ways to split four buckets in pairs.
# If the real split does not stand out from those, the effect is no more than bucket can do.
suppressPackageStartupMessages({library(DESeq2); library(limma); library(edgeR); library(WGCNA)})
a <- commandArgs(TRUE); R <- a[1]; W <- a[2]; H <- file.path(W, "host-expression"); OUT <- file.path(R, "analyses/17-host-models"); dir.create(OUT, FALSE)
set.seed(1); options(stringsAsFactors = FALSE); invisible(disableWGCNAThreads())
w <- function(x, f, d = OUT) write.table(x, file.path(d, f), sep = "\t", quote = FALSE, row.names = FALSE)
m <- read.delim(file.path(R, "metadata/samples.tsv")); s <- m$sample; tr <- as.numeric(m$treatment == "enriched"); bt <- as.numeric(m$rna_batch == "NS")
x <- readRDS(file.path(H, "host_expression.rds")); cts <- counts(x$dds)[, s]; vs <- x$vst[, s]
lc <- cpm(calcNormFactors(DGEList(cts)), log = TRUE, prior.count = 2)
E <- removeBatchEffect(vs, bt)                     # treatment is NOT protected, unlike vst_batch_removed
pr <- read.delim(file.path(H, "products.tsv"), header = FALSE, quote = ""); prod <- pr$V2[match(rownames(E), pr$V1)]; prod[is.na(prod)] <- ""
splits <- list("7+9 v 11+12 (treatment)" = c(11, 12), "7+11 v 9+12" = c(9, 12), "7+12 v 9+11" = c(9, 11))

## 1. tissue composition
pat <- c("digestive" = "^trypsin|chymotrypsin|alpha-amylase|carboxypeptidase [AB]|cathepsin L|pancreatic|endoglucanase",
  "cilia and flagella" = "axonemal|cilia- and flagella|tektin|outer dense fiber", "testis" = "testis-specific|sperm-associated|spermatogenesis-associated|sperm flagellar",
  "muscle" = "striated muscle|paramyosin|troponin|tropomyosin|twitchin|calponin", "connective" = "collagen alpha", "mucous" = "mucin-", "hemocyte / immune" = "defensin|integrin beta|laccase|peroxidasin|hemocyt|lysozyme")
lev <- cut(rank(rowMeans(E)), 20, labels = FALSE); Z <- t(scale(t(E))); sdE <- apply(E, 1, sd)
mc <- function(i) { r <- cor(t(E[i, ])); mean(r[upper.tri(r)]) }
idx <- lapply(pat, function(p) which(grepl(p, prod, ignore.case = TRUE) & !grepl("inhibitor|neurotrypsin|LOW QUALITY", prod))); idx <- idx[lengths(idx) >= 5]
sc <- sapply(idx, function(i) { q <- prcomp(t(Z[i, ]))$x[, 1]; q <- q * as.vector(sign(cor(q, colMeans(Z[i, ])))); as.vector(scale(q)) }); rownames(sc) <- s
coh <- do.call(rbind, lapply(names(idx), function(k) { i <- idx[[k]]; o <- mc(i); n <- replicate(1000, mc(vapply(lev[i], function(l) sample(which(lev == l), 1), 1L)))
  data.frame(set = k, genes = length(i), mean_correlation = round(o, 3), random_sets = round(mean(n), 3), p = (1 + sum(n >= o)) / 1001, mean_control = round(mean(sc[tr == 0, k]), 2), mean_enriched = round(mean(sc[tr == 1, k]), 2),
    p_treatment = signif(summary(lm(sc[, k] ~ tr))$coef[2, 4], 2)) }))
good <- coh$set[coh$p < .05]; w(coh, "tissue_sets.tsv"); print(coh)
pc <- prcomp(sc[, good, drop = FALSE], scale. = TRUE); comp <- scale(pc$x[, 1])[, 1]; ve <- pc$sdev^2 / sum(pc$sdev^2)
w(data.frame(sample = s, treatment = m$treatment, bucket = m$bucket, round(sc, 2), composition_PC1 = round(comp, 2), check.names = FALSE), "tissue_scores.tsv")
cat("sets kept:", good, "\nPC1 share", round(ve[1], 2), "\n"); print(round(pc$rotation[, 1:min(2, length(good)), drop = FALSE], 2)); print(round(cor(sc, method = "spearman"), 2))
evp <- prcomp(t(E)); pve <- evp$sdev^2 / sum(evp$sdev^2); tot <- sum((E - rowMeans(E))^2)
r2 <- function(v) sum(apply(E, 1, function(y) sum(lm.fit(cbind(1, v), y)$effects[2]^2))) / tot
r2c <- r2(comp); r2n <- replicate(200, r2(sample(comp)))

## 2. relatedness and bucket as random effects
p <- read.delim(file.path(R, "analyses/11-relatedness/pairs.tsv")); K <- diag(12); dimnames(K) <- list(s, s)
for (i in seq_len(nrow(p))) K[p[i, 1], p[i, 2]] <- K[p[i, 2], p[i, 1]] <- p$pi_hat[i]
e <- eigen(K); cat("smallest kinship eigenvalue", round(min(e$values), 3), "\n"); K <- e$vectors %*% (pmax(e$values, 1e-4) * t(e$vectors)); K <- cov2cor(K)
B <- outer(m$bucket, m$bucket, "==") * 1
wh <- function(hk, hb, K.) { V <- hk * K. + hb * B + (1 - hk - hb) * diag(12); solve(t(chol(V))) }
reml <- function(hk, hb, X, K. = K) { P <- wh(hk, hb, K.); Xw <- P %*% X; rs <- colSums(lm.fit(Xw, P %*% t(lc))$residuals^2); n <- 12 - ncol(X)
  sum(-.5 * n * log(rs)) + nrow(lc) * (sum(log(diag(P))) - .5 * as.numeric(determinant(crossprod(Xw))$modulus)) }
gr <- expand.grid(hk = seq(0, .9, .05), hb = seq(0, .9, .05)); gr <- gr[gr$hk + gr$hb < .96, ]
best <- function(X, K. = K, g = gr) { l <- mapply(reml, g$hk, g$hb, MoreArgs = list(X = X, K. = K.)); c(g$hk[which.max(l)], g$hb[which.max(l)], (max(l) - max(l[g$hk == 0])) / nrow(lc)) }
X0 <- cbind(1, batch = bt, treatment = tr); h <- best(X0); Xc <- cbind(X0, comp = comp); hc <- best(Xc)
cat("variance shares kinship, bucket, gain per gene:", h, "| with composition:", hc, "\n")
pn <- replicate(200, { o <- 1:12; for (b in 0:1) o[bt == b] <- sample(which(bt == b)); best(X0, K[o, o], gr[gr$hb == h[2], ])[c(1, 3)] }) # permute oysters within batch
pk <- (1 + sum(pn[2, ] >= h[3])) / 201
fitw <- function(X, hh, y = lc) { P <- wh(hh[1], hh[2], K); Yw <- y %*% t(P); Xw <- P %*% X; colnames(Xw) <- colnames(X) <- c("int", colnames(X)[-1]); list(f = eBayes(lmFit(Yw, Xw), trend = nrow(y) > 100), Y = Yw, X = Xw) }
nsig <- function(X, hh) { f <- fitw(X, hh)$f; sum(p.adjust(f$p.value[, "treatment"], "BH") < .05) }
ds <- function(t, cv = FALSE) { d <- data.frame(b = factor(bt), t = factor(t), comp = comp); r <- results(DESeq(DESeqDataSetFromMatrix(cts, d, if (cv) ~ b + comp + t else ~ b + t), quiet = TRUE), contrast = c("t", "1", "0")); sum(r$padj < .05, na.rm = TRUE) }
de <- do.call(rbind, lapply(names(splits), function(k) { t <- as.numeric(m$bucket %in% splits[[k]]); X <- cbind(1, batch = bt, treatment = t); Y <- cbind(X, comp = comp)
  data.frame(split = k, deseq2 = ds(t), deseq2_composition = ds(t, TRUE), limma_plain = nsig(X, c(0, 0)), limma_related_bucket = nsig(X, best(X)), limma_related_bucket_composition = nsig(Y, best(Y))) }))
w(de, "de_by_split.tsv"); print(de)
f1 <- fitw(X0, h); f2 <- fitw(Xc, hc)
g <- data.frame(gene = rownames(lc), product = prod, log2FC = round(f1$f$coef[, "treatment"], 3), p_related = signif(f1$f$p.value[, "treatment"], 3), padj_related = signif(p.adjust(f1$f$p.value[, "treatment"], "BH"), 3),
  p_related_composition = signif(f2$f$p.value[, "treatment"], 3), padj_related_composition = signif(p.adjust(f2$f$p.value[, "treatment"], "BH"), 3))
w(g[order(g$p_related), ], "de_related.tsv", H); w(head(g[order(g$p_related), ], 25), "de_related_top25.tsv")
cand <- read.delim(file.path(R, "analyses/10-host-expression/candidate_genes.tsv")); ci <- split(match(cand$gene, rownames(lc)), cand$set)
cam <- do.call(rbind, lapply(names(splits), function(k) { t <- as.numeric(m$bucket %in% splits[[k]]); X <- cbind(1, batch = bt, treatment = t); Y <- cbind(X, comp = comp)
  q1 <- fitw(X, best(X)); q2 <- fitw(Y, best(Y)); c1 <- camera(q1$Y, ci, q1$X, contrast = 3, trend.var = TRUE); c2 <- camera(q2$Y, ci, q2$X, contrast = 3, trend.var = TRUE)[rownames(c1), ]
  data.frame(split = k, set = rownames(c1), genes = c1$NGenes, direction = c1$Direction, p = signif(c1$PValue, 3), fdr = signif(c1$FDR, 3), p_composition = signif(c2$PValue, 3), fdr_composition = signif(c2$FDR, 3)) }))
w(cam, "candidate_sets_by_split.tsv"); print(cam[cam$p < .05 | cam$p_composition < .05, ])

## 3. co-expression modules
keep <- order(-sdE)[1:8000]; D <- t(E[keep, ])
net <- function(D) { A <- adjacency(D, type = "signed", power = 18); d <- 1 - TOMsimilarity(A, TOMType = "signed", verbose = 0); hc <- fastcluster::hclust(as.dist(d), "average")
  c0 <- cutreeDynamic(hc, distM = d, deepSplit = 2, minClusterSize = 50, verbose = 0); mergeCloseModules(D, labels2colors(c0), cutHeight = .25, verbose = 0)$colors }
co <- net(D); sz <- sort(table(co[co != "grey"]), decreasing = TRUE); lab <- setNames(sprintf("M%02d", seq_along(sz)), names(sz)); mod <- unname(lab[co]); mod[is.na(mod)] <- "none"
loo <- do.call(cbind, lapply(1:12, function(i) { c1 <- net(D[-i, ]); sapply(lab, function(k) { u <- mod == k; max(sapply(setdiff(unique(c1), "grey"), function(z) sum(u & c1 == z) / sum(u | c1 == z))) }) }))
ME <- as.matrix(moduleEigengenes(D, mod, excludeGrey = FALSE)$eigengenes); colnames(ME) <- sub("^ME", "", colnames(ME)); ME <- ME[, unname(lab)]
com <- read.delim(file.path(R, "analyses/14-rrna-community/community.tsv")); com <- com[match(s, com$sample), ]
gm <- read.delim(file.path(W, "methylation/gene_methylation.tsv"), row.names = 1, check.names = FALSE)[, s]; gm <- colMeans(gm[rowSums(is.na(gm)) == 0, ])
tt <- sapply(splits, function(v) { t <- as.numeric(m$bucket %in% v); f <- fitw(cbind(1, batch = bt, treatment = t), h, t(scale(ME)))$f; f$p.value[, "treatment"] })
kme <- cor(D, ME); gx <- data.frame(gene = colnames(D), module = mod, product = prod[keep]); gx$kME <- round(sapply(seq_along(mod), function(i) if (mod[i] == "none") NA else kme[i, mod[i]]), 3); w(gx[order(gx$module, -gx$kME), ], "modules.tsv", H)
trait <- cbind(sc, composition_PC1 = comp, bacterial_rrna_log = log10(com$per_million_clean_pairs), Fusobacteriota = com$Fusobacteriota, Actinomycetota = com$Actinomycetota, mass_g = m$mass_g, mean_methylation = gm, RNA_batch = bt)
ct <- do.call(rbind, lapply(colnames(ME), function(k) do.call(rbind, lapply(colnames(trait), function(v) { z <- suppressWarnings(cor.test(ME[, k], trait[, v], method = "spearman", exact = FALSE)); data.frame(module = k, trait = v, rho = round(z$estimate, 2), p = signif(z$p.value, 2)) }))))
ct$fdr <- NA; tis <- ct$trait %in% c(colnames(sc), "composition_PC1"); oth <- !tis & ct$trait != "RNA_batch"; ct$fdr[tis] <- signif(p.adjust(ct$p[tis], "BH"), 2); ct$fdr[oth] <- signif(p.adjust(ct$p[oth], "BH"), 2)
w(ct, "module_traits.tsv")
mk <- unlist(idx[good]); hub <- function(k) { q <- gx[gx$module == k & !grepl("uncharacterized|^$", gx$product), ]; paste(head(unique(q$product[order(-q$kME)]), 5), collapse = "; ") }
bt1 <- sapply(colnames(ME), function(k) { q <- ct[ct$module == k & tis, ]; q <- q[which.max(abs(q$rho)), ]; sprintf("%s (%.2f)", q$trait, q$rho) })
mt <- data.frame(module = unname(lab), genes = as.vector(sz), loo_jaccard = round(rowMeans(loo), 2), diff_enriched_sd = round(apply(scale(ME), 2, function(v) mean(v[tr == 1]) - mean(v[tr == 0])), 2),
  p_treatment = signif(tt[, 1], 2), fdr_treatment = signif(p.adjust(tt[, 1], "BH"), 2), p_split_7_11 = signif(tt[, 2], 2), p_split_7_12 = signif(tt[, 3], 2), closest_tissue = bt1, named_hub_genes = sapply(colnames(ME), hub)); w(mt, "modules.tsv")
w(data.frame(sample = s, treatment = m$treatment, bucket = m$bucket, round(ME, 3)), "module_eigengenes.tsv"); print(mt, right = FALSE); print(ct[oth & ct$fdr < .1, ]); print(ct[ct$trait == "RNA_batch" & ct$p < .05, ])

sm <- rbind(c("expression variance on composition PC1 (one covariate)", round(r2c, 3)), c("  same for shuffled oysters, mean", round(mean(r2n), 3)), c("  p", signif((1 + sum(r2n >= r2c)) / 201, 2)),
  c("expression PC1 share", round(pve[1], 3)), c("Spearman rho, composition PC1 v expression PC1", round(abs(cor(comp, evp$x[, 1], method = "spearman")), 2)), c("p, composition PC1 v treatment", signif(t.test(comp ~ tr)$p.value, 2)),
  c("variance share, kinship (REML, all genes)", h[1]), c("variance share, bucket", h[2]), c("  p for kinship, oysters permuted within batch", signif(pk, 2)), c("variance share, kinship, composition in model", hc[1]), c("variance share, bucket, composition in model", hc[2]),
  c("Spearman rho, composition PC1 v mean gene methylation", round(cor(comp, gm, method = "spearman"), 2)), c("p", signif(cor.test(comp, gm, method = "spearman", exact = FALSE)$p.value, 2)),
  c("methylation difference, enriched - control, points", round(100 * coef(lm(gm ~ tr))[2], 2)), c("  adjusted for composition PC1", round(100 * coef(lm(gm ~ tr + comp))[2], 2)),
  c("co-expression modules", length(lab)), c("genes in modules, of 8,000", sum(mod != "none")))
w(data.frame(measure = sm[, 1], value = sm[, 2]), "summary.tsv"); print(sm, quote = FALSE)
