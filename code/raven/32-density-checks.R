# Phase 4, MBD read density against the other layers (raven).
#   /usr/bin/Rscript code/raven/32-density-checks.R <repo> <work dir> <16S genus table>
#
# 12b-mbd-density.R added read density per gene as a second methylation readout. Here it goes
# through the tests of 30-integration.R (same layers, helpers and exact within-bucket shuffles):
# 1. Does density follow gut bacteria, host expression or CpG % methylation between oysters?
# 2. Within genes, does density follow expression, and is that spread over all genes or
#    concentrated in those whose density varies most? Copy number or haplotype mapping would
#    concentrate it; these data cannot tell those two from methylation.
a <- commandArgs(TRUE); src <- readLines(file.path(a[1], "code/raven/30-integration.R")); eval(parse(text = src[seq_len(grep("^pairs <- list", src) - 1)]))
OUT <- file.path(R, "analyses/32-density-checks"); dir.create(OUT, FALSE); set.seed(3)
den <- as.matrix(read.delim(file.path(W, "methylation/density/mbd_density_logrpkm.tsv"), row.names = 1, check.names = FALSE))[, s]; E0 <- hx$vst[, s]
stopifnot(sum(apply(PB, 1, function(o) all(o == 1:12))) == 1) # the observed order is one of the 1,296

## 1. layers
T1 <- do.call(rbind, lapply(names(L), function(n) { A <- L[[n]]; f <- function(X, ...) fl(A, den, X, PB, ...)[2]
  data.frame(layer = n, p_distance = f(X2), p_distance_tissue = f(X3), p_distance_genetic = f(X2, gd[lo]), p_shape = f(X2, shape = TRUE), p_shape_tissue = f(X3, shape = TRUE)) }))
T1[, -1] <- signif(T1[, -1], 3); w(T1, "density_layers.tsv"); print(T1, row.names = FALSE)
cal <- sapply(c(distance = FALSE, shape = TRUE), function(sh) mean(replicate(300, fl(den, matrix(rnorm(3600), 300), X2, PB[sample(nrow(PB), 200), ], shape = sh)[2]) < .05))
w(data.frame(test = names(cal), false_positive_rate = round(cal, 3)), "calibration.tsv"); print(cal)

## 2. within genes
p <- read.delim(file.path(R, "analyses/11-relatedness/pairs.tsv")); K <- diag(12); dimnames(K) <- list(s, s); for (i in seq_len(nrow(p))) K[p[i, 1], p[i, 2]] <- K[p[i, 2], p[i, 1]] <- p$pi_hat[i]
e <- eigen(K); K <- cov2cor(e$vectors %*% (pmax(e$values, 1e-4) * t(e$vectors))); WK <- solve(t(chol(.6 * K + .4 * diag(12)))) # kinship share from 21-host-models.R; bucket is a fixed effect here
wg <- function(M, N, X, lab, set, T = diag(12)) { k <- intersect(rownames(M), rownames(N)); X <- T %*% X; z <- function(Y) t(scale(t(res(Y %*% t(T), X)))); B <- z(N[k, ])
  f <- function(o) { r <- rowSums(z(M[k, o]) * B) / 11; c(mean(r), mean(r > .7), mean(r < -.7)) }; n <- apply(PB, 1, f); o <- f(1:12); P <- function(i) mean(n[i, ] >= o[i] - 1e-12)
  data.frame(comparison = lab, genes = set, n_genes = length(k), mean_r = round(o[1], 3), p_mean_r = signif(P(1), 3), share_r_over_0.7 = round(o[2], 3), share_shuffled = round(mean(n[2, ]), 3), p_share = signif(P(2), 3), share_r_under_minus_0.7 = round(o[3], 3), share_under_shuffled = round(mean(n[3, ]), 3)) }
k <- intersect(rownames(den), rownames(E0)); q <- cut(rank(apply(den[k, ], 1, sd)), 4, labels = FALSE); drop <- rowSums(den < apply(den, 1, median) - 3) > 0; cg <- gm[full, ]
T2 <- rbind(wg(den, E0, X2, "density v expression", "all"), wg(den, E0, X3, "density v expression, tissue in model", "all"), wg(den, E0, X2, "density v expression, relatedness in model", "all", WK),
  wg(den[!drop, ], E0, X2, "density v expression", "no oyster 8-fold below the median density"),
  do.call(rbind, lapply(1:4, function(i) wg(den[k[q == i], ], E0, X2, "density v expression", paste0("density variability quartile ", i)))),
  wg(cg, E0, X2, "CpG % v expression", "all"), wg(den, cg, X2, "density v CpG %", "all"))
w(T2, "density_within_genes.tsv"); print(T2, row.names = FALSE)
