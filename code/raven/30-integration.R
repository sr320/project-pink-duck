# Phase 2, integration (raven): do gut bacteria, host expression and host methylation vary together?
#   /usr/bin/Rscript code/raven/30-integration.R <repo> <work dir> <16S genus table>
#
# Bacterial FUNCTION is not available (gate A fails), so the bacterial layer is composition:
# genera from rRNA reads (active) and from 16S V6 (present; code/30-16s-genera.py).
# 1. Mantel tests between layers. "all oysters": batch removed, oysters shuffled within batch.
#    "within buckets": batch and bucket means removed, oysters shuffled within buckets (1,296
#    ways, all done); treatment and bucket cannot produce this one. rRNA v 16S is the positive control.
# 2. Four bacterial measures against the candidate host gene sets of PLAN.md section 2 (camera),
#    with p values from shuffling oysters within batch.
# 3. Per gene, does methylation follow expression across oysters?
suppressPackageStartupMessages({library(DESeq2); library(limma); library(edgeR)})
a <- commandArgs(TRUE); R <- a[1]; W <- a[2]; OUT <- file.path(R, "analyses/30-integration"); dir.create(OUT, FALSE); set.seed(1)
w <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
m <- read.delim(file.path(R, "metadata/samples.tsv")); s <- m$sample; bt <- as.numeric(m$rna_batch == "NS"); tr <- as.numeric(m$treatment == "enriched"); bk <- factor(m$bucket)
comp <- read.delim(file.path(R, "analyses/17-host-models/tissue_scores.tsv")); comp <- comp$composition_PC1[match(s, comp$sample)]
clr <- function(x) { l <- log(x + .5); t(t(l) - colMeans(l)) }

## layers, features in rows
genus <- function(o) { x <- read.delim(file.path(W, "rrna-taxa", paste0(o, ".report")), header = FALSE, quote = "", strip.white = FALSE); n <- trimws(x$V6); d <- cumsum(x$V4 == "D"); i <- d == d[n == "Bacteria" & x$V4 == "D"] & x$V4 == "G"; setNames(x$V2[i], n[i]) }
g <- lapply(s, genus); u <- unique(unlist(lapply(g, names))); rr <- sapply(g, function(v) { z <- v[u]; z[is.na(z)] <- 0; z }); dimnames(rr) <- list(u, s)
rr <- rr[!u %in% c("Delftia", "Cutibacterium", "Cupriavidus", "Ralstonia", "Bradyrhizobium"), ]; rr <- rr[rowSums(rr >= 20) >= 6, ]
v6 <- as.matrix(read.delim(a[3], row.names = 1, check.names = FALSE))[, s]; v6 <- v6[rowSums(v6 >= 5) >= 6, ]
hx <- readRDS(file.path(W, "host-expression/host_expression.rds")); E <- hx$vst[, s]; cts <- counts(hx$dds)[, s]
gm <- as.matrix(read.delim(file.path(W, "methylation/gene_methylation.tsv"), row.names = 1, check.names = FALSE))[, s]
gn <- as.matrix(read.delim(file.path(W, "methylation/gene_methylation_calls.tsv"), row.names = 1, check.names = FALSE))[, s]
asn <- asin(sqrt(gm)); full <- rowSums(is.na(gm)) == 0
L <- list("bacteria (rRNA)" = clr(rr), "bacteria (16S)" = clr(v6), "host expression" = E[order(-apply(E, 1, var))[1:5000], ], "host methylation" = asn[full, ])
cat("features:", sapply(L, nrow), "\n")
gd <- as.matrix(read.delim(file.path(R, "analyses/11-relatedness/genetic_distance.tsv"), row.names = 1, check.names = FALSE))[s, s]

## 1. Mantel
lo <- lower.tri(diag(12)); D <- function(x) as.matrix(dist(t(x))); res <- function(x, X) t(lm.fit(X, t(x))$residuals)
X1 <- cbind(1, bt); X2 <- cbind(model.matrix(~ bk), bt); X3 <- cbind(X2, comp)
P3 <- as.matrix(expand.grid(1:3, 1:3, 1:3)); P3 <- P3[apply(P3, 1, function(v) length(unique(v)) == 3), ]
ix <- as.matrix(expand.grid(1:6, 1:6, 1:6, 1:6)); PB <- t(apply(ix, 1, function(v) unlist(lapply(1:4, function(b) which(as.integer(bk) == b)[P3[v[b], ]]))))
PB[, unlist(lapply(1:4, function(b) which(as.integer(bk) == b)))] <- PB
PA <- rbind(1:12, t(replicate(9999, { o <- 1:12; for (b in 0:1) o[bt == b] <- sample(which(bt == b)); o })))
mant <- function(A, B, P, C = NULL) { x <- A[lo]; y <- B[lo]; f <- function(y) cor(x, y)
  if (!is.null(C)) { z <- C[lo]; x <- resid(lm(x ~ z)); f <- function(y) cor(x, resid(lm(y ~ z))) }
  n <- apply(P, 1, function(o) f(B[o, o][lo])); r <- f(y); c(r, mean(n >= r - 1e-12)) }
# With covariates removed, some oysters have smaller residuals than others in EVERY layer, which
# alone makes unrelated layers look alike. So the raw profiles of one layer are shuffled within
# buckets and the covariates removed again after each shuffle, which is exact. Shuffling residuals
# (Freedman-Lane) gave 73 % false positives here. calibrate() checks the rate on noise.
# shape = TRUE compares oysters by correlation of their profiles, not distance, so an oyster that
# is merely noisy (far from all others in every layer) does not create a link.
gram <- function(x) crossprod(x - rowMeans(x))
dg <- function(G, shape) { d <- pmax(diag(G), 1e-12); if (shape) -(G / sqrt(outer(d, d)))[lo] else sqrt(pmax(outer(d, d, "+") - 2 * G, 0))[lo] }
fl <- function(A, B, X, P, C = NULL, shape = FALSE) { Q <- diag(12) - X %*% solve(crossprod(X), t(X)); H <- if (is.null(C)) NULL else qr(cbind(1, C)); k <- function(v) if (is.null(H)) v else qr.resid(H, v)
  x <- k(dg(Q %*% gram(A) %*% Q, shape)); G <- gram(B); f <- function(o) cor(x, k(dg(Q %*% G[o, o] %*% Q, shape))); r <- f(1:12); n <- apply(P, 1, f); c(r, mean(n >= r - 1e-12), mean(n)) }
calibrate <- function(X, P, shape, N = 300) mean(replicate(N, { i <- sample(4, 1); fl(L[[i]], matrix(rnorm(300 * 12), 300), X, P[sample(nrow(P), 200), ], shape = shape)[2] }) < .05)
noise <- list(1 / colSums(rr), 1 / colSums(v6), 1 / colSums(cts), colMeans(1 / gn[full, ])); nz <- function(i) sapply(i, function(j) sqrt(outer(noise[[j]], noise[[j]], "+"))[lo])
pairs <- list(c(1, 2), c(1, 3), c(2, 3), c(1, 4), c(2, 4), c(3, 4)); role <- c("positive control", rep("test", 5))
M <- do.call(rbind, lapply(seq_along(pairs), function(i) { A <- L[[pairs[[i]][1]]]; B <- L[[pairs[[i]][2]]]
q1 <- mant(D(res(A, X1)), D(res(B, X1)), PA); X0 <- model.matrix(~ bk)
  q <- list(fl(A, B, X0, PB), fl(A, B, X2, PB), fl(A, B, X3, PB), fl(A, B, X2, PB, gd[lo]), fl(A, B, X2, PB, nz(pairs[[i]])), fl(A, B, X2, PB, shape = TRUE), fl(A, B, X3, PB, shape = TRUE))
  z <- data.frame(layer_1 = names(L)[pairs[[i]][1]], layer_2 = names(L)[pairs[[i]][2]], role = role[i], r_all = q1[1], p_all = q1[2], r_within = q[[2]][1], r_within_shuffled = q[[2]][3])
  z[c("p_bucket", "p_bucket_batch", "p_bucket_batch_tissue", "p_bucket_batch_genetic", "p_bucket_batch_depth", "p_shape", "p_shape_tissue")] <- sapply(q, `[`, 2); z$r_shape <- q[[6]][1]; z$r_shape_shuffled <- q[[6]][3]; z }))
M[, -(1:3)] <- signif(M[, -(1:3)], 3); w(M, "layer_concordance.tsv"); print(M)
cal <- data.frame(model = c("bucket", "bucket + batch", "bucket + batch + tissue"), distance = sapply(list(model.matrix(~ bk), X2, X3), calibrate, PB, FALSE), shape = sapply(list(model.matrix(~ bk), X2, X3), calibrate, PB, TRUE)); w(cal, "calibration.tsv"); print(cal)
G <- do.call(rbind, lapply(names(L), function(k) { q <- mant(D(res(L[[k]], X1)), gd, PA); z <- mant(D(res(L[[k]], X1)), as.matrix(dist(tr)), PA); y <- mant(D(res(L[[k]], X1)), as.matrix(dist(comp)), PA)
  data.frame(layer = k, features = nrow(L[[k]]), r_genetic = q[1], p_genetic = q[2], r_tissue = y[1], p_tissue = y[2], r_treatment = z[1], p_treatment = z[2]) })); G[, -1] <- signif(G[, -1], 3); w(G, "layer_covariates.tsv"); print(G)

## 2. bacterial measures against candidate host sets
com <- read.delim(file.path(R, "analyses/14-rrna-community/community.tsv")); com <- com[match(s, com$sample), ]; pc <- prcomp(t(res(L[[1]], X1)))$x[, 1]
pred <- scale(cbind(bacterial_load = log(com$per_million_clean_pairs), Fusobacteriota = log(com$Fusobacteriota), Actinomycetota = log(com$Actinomycetota), community_PC1 = pc)); print(round(cor(cbind(pred, treatment = tr, tissue = comp)), 2))
lc <- cpm(calcNormFactors(DGEList(cts)), log = TRUE, prior.count = 2)
cand <- read.delim(file.path(R, "analyses/10-host-expression/candidate_genes.tsv")); ci <- split(match(cand$gene, rownames(lc)), cand$set)
tst <- function(v, Z) { X <- cbind(Z, v); f <- eBayes(lmFit(lc, X), trend = TRUE); cm <- cameraPR(zscoreT(f$t[, ncol(X)], f$df.total), ci, inter.gene.cor = .01, sort = FALSE); list(z = sapply(ci, function(i) mean(f$t[i, ncol(X)])), p = cm$PValue, n = sum(p.adjust(f$p.value[, ncol(X)], "BH") < .05)) }
sdz <- cbind(int = 1, bt); NP <- 1000; mods <- list(batch = sdz, "batch + treatment" = cbind(sdz, tr), "batch + tissue" = cbind(sdz, comp), "batch + bucket" = X2)
perm <- PA[2:(NP + 1), ]; permB <- PB[sample(nrow(PB), NP), ]
S <- N <- NULL; for (k in colnames(pred)) for (d in names(mods)) { Z <- mods[[d]]; v <- pred[, k]; o <- tst(v, Z); Q <- if (d == "batch + bucket") permB else perm
  n <- apply(Q, 1, function(i) { r <- tst(v[i], Z); c(r$n, r$z) })
  S <- rbind(S, data.frame(predictor = k, model = d, set = names(ci), genes = lengths(ci), mean_t = round(o$z, 2), p_shuffled = (1 + rowSums(abs(n[-1, ]) >= abs(o$z))) / (NP + 1)))
  N <- rbind(N, data.frame(predictor = k, model = d, genes_fdr05 = o$n, shuffled_median = median(n[1, ]), shuffled_95pct = quantile(n[1, ], .95), p_shuffled = (1 + sum(n[1, ] >= o$n)) / (NP + 1))) }
S$fdr <- ave(S$p_shuffled, S$model, FUN = function(p) p.adjust(p, "BH")); S[, 6:7] <- signif(S[, 6:7], 3); w(S, "bacteria_v_host_sets.tsv"); w(N, "bacteria_v_host_genes.tsv"); print(S[S$p_shuffled < .05, ], row.names = FALSE); print(N, row.names = FALSE)

## 3. methylation against expression, per gene across oysters; and against the bacterial measures
i <- intersect(rownames(asn)[full], rownames(E)); deep <- rowMeans(gn[i, ]) >= 60
cp <- function(X, P, k) { B <- t(scale(t(res(E[k, ], X)))); f <- function(o) { r <- rowSums(B * t(scale(t(res(asn[k, o], X))))) / 11; c(mean(r), mean(abs(r) > .7)) }; n <- apply(P, 1, f); o <- f(1:12); c(length(k), o[1], (1 + sum(n[1, ] <= o[1])) / (1 + ncol(n)), (1 + sum(n[1, ] >= o[1])) / (1 + ncol(n)), o[2], mean(n[2, ]), (1 + sum(n[2, ] >= o[2])) / (1 + ncol(n))) }
C <- rbind(cp(X1, perm, i), cp(X2, permB, i), cp(X1, perm, i[deep]), cp(X2, permB, i[deep])); C <- data.frame(genes = rep(c("all callable", "60+ calls per oyster"), each = 2), comparison = rep(c("all oysters", "within buckets"), 2), signif(C, 3))
names(C)[-(1:2)] <- c("n_genes", "mean_r", "p_negative", "p_positive", "share_abs_r_over_0.7", "share_shuffled", "p_share"); w(C, "methylation_v_expression.tsv"); print(C)
mt <- function(v, Z) { X <- cbind(Z, v); f <- eBayes(lmFit(asn[full, ], X, weights = gn[full, ])); c(sum(p.adjust(f$p.value[, ncol(X)], "BH") < .05), mean(f$coef[, ncol(X)])) }
B <- do.call(rbind, lapply(colnames(pred), function(k) do.call(rbind, lapply(c("batch", "batch + bucket"), function(d) { o <- mt(pred[, k], mods[[d]]); n <- apply((if (d == "batch") perm else permB)[1:500, ], 1, function(q) mt(pred[q, k], mods[[d]]))
  data.frame(predictor = k, model = d, genes_fdr05 = o[1], shuffled_95pct = quantile(n[1, ], .95), mean_effect = signif(o[2], 2), p_mean_effect = signif((1 + sum(abs(n[2, ]) >= abs(o[2]))) / 501, 2)) })))); w(B, "bacteria_v_methylation.tsv"); print(B, row.names = FALSE)
