# Phase 3, sensitivity checks (raven).
#   /usr/bin/Rscript code/raven/31-sensitivity.R <repo> <work dir> <16S genus table>
#
# 1. H5: do host immune genes follow Vibrio or bacterial load? With the Phase 2 bacterial measures,
#    against shuffled oysters AND against random gene sets matched for expression level, and with
#    relatedness in the model, which Phase 2 left out of its gene-set tests.
# 2. Leave one bucket out of every main result.
# 3. Do the layer tests depend on analysis choices (number of genes, rare genera)?
# 4. Power: plant a link of known strength in the real data and count how often it is found.
# Layers, helpers and shuffles are read from 30-integration.R, so they are the same objects.
a <- commandArgs(TRUE); src <- readLines(file.path(a[1], "code/raven/30-integration.R")); eval(parse(text = src[seq_len(grep("^pairs <- list", src) - 1)]))
OUT <- file.path(R, "analyses/31-sensitivity"); dir.create(OUT, FALSE); set.seed(2); NP <- 2000
lc <- cpm(calcNormFactors(DGEList(cts)), log = TRUE, prior.count = 2)
pr <- read.delim(file.path(W, "host-expression/products.tsv"), header = FALSE, quote = ""); prod <- pr$V2[match(rownames(lc), pr$V1)]; prod[is.na(prod)] <- ""
com <- read.delim(file.path(R, "analyses/14-rrna-community/community.tsv")); com <- com[match(s, com$sample), ]
vb_load <- com$per_million_clean_pairs * com$Vibrio / 100
vb_rrna_clr <- L[[1]]["Vibrio", ]
vb_16s_clr <- colMeans(L[[2]][grepl("g__Vibrio$", rownames(L[[2]])), , drop = FALSE])
pred <- scale(cbind(Vibrio_rRNA_load = log(vb_load), Vibrio_rRNA_CLR = vb_rrna_clr, Vibrio_16S_CLR = vb_16s_clr, bacterial_load = log(com$per_million_clean_pairs), Fusobacteriota = log(com$Fusobacteriota), Actinomycetota = log(com$Actinomycetota), community_PC1 = prcomp(t(res(L[[1]], X1)))$x[, 1]))
print(round(cor(cbind(pred, treatment = tr), method = "spearman"), 2))

## 1. gene sets
cand <- read.delim(file.path(R, "analyses/10-host-expression/candidate_genes.tsv")); ci <- split(match(cand$gene, rownames(lc)), cand$set)
ci[["immune, broad"]] <- which(grepl("toll-like|NF-kappa-B|myeloid differentiation|defensin|lysozyme|interleukin|complement C1q|tumor necrosis factor|TNF receptor-associated|GTPase IMAP|bactericidal permeability|macrophage-expressed|interferon|stimulator of interferon|caspase|inhibitor of apoptosis|galectin|peptidoglycan", prod, ignore.case = TRUE))
p <- read.delim(file.path(R, "analyses/11-relatedness/pairs.tsv")); K <- diag(12); dimnames(K) <- list(s, s); for (i in seq_len(nrow(p))) K[p[i, 1], p[i, 2]] <- K[p[i, 2], p[i, 1]] <- p$pi_hat[i]
e <- eigen(K); K <- cov2cor(e$vectors %*% (pmax(e$values, 1e-4) * t(e$vectors))) # match 21-host-models.R
hs <- read.delim(file.path(R, "analyses/17-host-models/summary.tsv"))
hk <- as.numeric(hs$value[hs$measure == "variance share, kinship (REML, all genes)"]); hb <- as.numeric(hs$value[hs$measure == "variance share, bucket"])
WK <- solve(t(chol(hk * K + hb * outer(m$bucket, m$bucket, "==") + (1 - hk - hb) * diag(12))))
lev <- cut(rank(rowMeans(lc)), 20, labels = FALSE); pool <- split(seq_along(lev), lev)
RS <- lapply(ci, function(i) replicate(1000, vapply(lev[i], function(l) sample(pool[[l]], 1), 1L)))
tm <- function(Y, V, Z, T = diag(12)) { Y <- Y %*% t(T); V <- T %*% V; Z <- T %*% Z; q <- qr(Z); Y <- t(qr.resid(q, t(Y))); V <- qr.resid(q, V); V <- sweep(V, 2, sqrt(colSums(V^2)), "/"); r <- Y %*% V; r / sqrt((rowSums(Y^2) - r^2) / (12 - ncol(Z) - 1)) }
mods <- list(batch = list(X1, PA), "batch + treatment" = list(cbind(X1, tr), PA), "batch + tissue" = list(cbind(X1, comp), PA), "batch + relatedness" = list(X1, PA, WK), "batch + bucket" = list(X2, PB))
S <- NULL; for (k in colnames(pred)) for (d in names(mods)) { q <- mods[[d]]; T <- if (length(q) > 2) q[[3]] else diag(12); P <- q[[2]][sample(2:nrow(q[[2]]), min(NP, nrow(q[[2]]) - 1)), ]
  t1 <- tm(lc, cbind(pred[, k], apply(P, 1, function(o) pred[o, k])), q[[1]], T); z <- sapply(ci, function(i) colMeans(t1[i, ])); o <- z[1, ]
  S <- rbind(S, data.frame(predictor = k, model = d, set = names(ci), genes = lengths(ci), mean_t = round(o, 2), p_shuffled_oysters = (1 + colSums(abs(z[-1, ]) >= rep(abs(o), each = nrow(P)))) / (nrow(P) + 1),
    p_random_sets = sapply(names(ci), function(g) { n <- colMeans(matrix(t1[RS[[g]], 1], nrow(RS[[g]]))); (1 + sum(abs(n - mean(n)) >= abs(o[[g]] - mean(n)))) / 1001 }))) }
fam <- ifelse(S$predictor %in% c("Vibrio_rRNA_load", "Vibrio_rRNA_CLR", "Vibrio_16S_CLR", "bacterial_load") & S$set %in% c("innate immunity", "immune, broad"), "H5", "other")
S$family <- fam; S$fdr <- ave(S$p_shuffled_oysters, S$model, fam, FUN = function(p) p.adjust(p, "BH")); S[, 6:7] <- signif(S[, 6:7], 3); S$fdr <- signif(S$fdr, 3); w(S, "gene_sets.tsv"); print(S[S$family == "H5", -8], row.names = FALSE); print(S[S$family != "H5" & S$p_shuffled_oysters < .02, ], row.names = FALSE)

## 2. leave one bucket out
perms <- function(b) { b <- droplevels(b); n <- nlevels(b); g <- as.matrix(expand.grid(rep(list(1:6), n))); t(apply(g, 1, function(v) { o <- seq_along(b); for (j in 1:n) { i <- which(as.integer(b) == j); o[i] <- i[P3[v[j], ]] }; o })) }
fl2 <- function(A, B, X, P, shape) { n <- ncol(A); lt <- lower.tri(diag(n)); Q <- diag(n) - X %*% solve(crossprod(X), t(X)); G <- gram(B)
  h <- function(G) { d <- pmax(diag(G), 1e-12); if (shape) -(G / sqrt(outer(d, d)))[lt] else sqrt(pmax(outer(d, d, "+") - 2 * G, 0))[lt] }; x <- h(Q %*% gram(A) %*% Q); f <- function(o) cor(x, h(Q %*% G[o, o] %*% Q)); r <- f(1:n); mean(apply(P, 1, f) >= r - 1e-12) }
prs <- list(c(1, 2), c(1, 3), c(2, 3), c(1, 4), c(2, 4), c(3, 4)); out <- c("none", levels(bk))
LB <- do.call(rbind, lapply(prs, function(q) do.call(rbind, lapply(out, function(b) { k <- which(bk != b); X <- cbind(model.matrix(~ droplevels(bk[k])), bt[k]); P <- perms(bk[k])
  data.frame(layer_1 = names(L)[q[1]], layer_2 = names(L)[q[2]], left_out = b, p_distance = signif(fl2(L[[q[1]]][, k], L[[q[2]]][, k], X, P, FALSE), 3), p_shape = signif(fl2(L[[q[1]]][, k], L[[q[2]]][, k], X, P, TRUE), 3)) })))); w(LB, "leave_bucket_out_layers.tsv"); print(LB, row.names = FALSE)
gl <- function(k) { f <- function(Y) { D1 <- D(res(Y, X1))[k, k]; lt <- lower.tri(D1); g <- gd[k, k]; r <- cor(D1[lt], g[lt]); n <- replicate(4999, { o <- seq_along(k); for (b in 0:1) { i <- which(bt[k] == b); o[i] <- i[sample.int(length(i))] }; cor(D1[lt], g[o, o][lt]) }); c(round(r, 2), signif((1 + sum(n >= r)) / 5000, 2)) }; c(f(L[[3]]), f(L[[4]])) }
rel <- list("none" = 1:12, "bucket 7" = which(bk != 7), "bucket 9" = which(bk != 9), "bucket 11" = which(bk != 11), "bucket 12" = which(bk != 12), "BC.11.1 (closest pair)" = which(s != "BC.11.1"), "BC.11.1 and BC.11.2" = which(!s %in% c("BC.11.1", "BC.11.2")))
GL <- data.frame(left_out = names(rel), t(sapply(rel, gl))); names(GL)[-1] <- c("r_expression", "p_expression", "r_methylation", "p_methylation"); w(GL, "leave_out_relatedness.tsv"); print(GL, row.names = FALSE)
mm <- 100 * colMeans(gm[full, ]); ph <- read.delim(file.path(R, "analyses/15-16s-check/phylum_shares_16s.tsv")); as1 <- 100 / (100 - ph$unassigned)
ev <- rowMeans(E); Ev <- hx$vst_batch_removed[, s]; gi <- intersect(rownames(gm), rownames(E))
coup <- function(k) { b <- rowMeans(gm[gi, k], na.rm = TRUE); l <- rowMeans(Ev[gi, k]); v <- apply(Ev[gi, k], 1, sd); z <- resid(loess(v ~ l)); round(c(cor(b, l, method = "spearman", use = "complete"), cor(b, z, method = "spearman", use = "complete")), 3) }
d2 <- function(v, g, k) mean(v[k & g]) - mean(v[k & !g]); rt <- function(v, g, k) log2(mean(v[k & g]) / mean(v[k & !g]))
T2 <- do.call(rbind, lapply(c("none", 7:12), function(b) { k <- m$bucket != b; kp <- ph$bucket != b; e <- tr == 1; ep <- ph$treatment == "enriched"; in12 <- !b %in% c("8", "10")
  data.frame(left_out = b, methylation_diff_points = if (in12) round(d2(mm, e, k), 2) else NA, rho_meth_expression = if (in12) coup(k)[1] else NA, rho_meth_variability = if (in12) coup(k)[2] else NA,
    Fuso_rRNA_log2 = if (in12) round(rt(com$Fusobacteriota, e, k), 2) else NA, Fuso_16S_log2 = round(rt(ph$Fusobacteriota * as1, ep, kp), 2), Actino_rRNA_log2 = if (in12) round(rt(com$Actinomycetota, e, k), 2) else NA, Actino_16S_log2 = round(rt(ph$Actinomycetota * as1, ep, kp), 2), load_rRNA_log2 = if (in12) round(rt(com$per_million_clean_pairs, e, k), 2) else NA) })); w(T2, "leave_bucket_out_effects.tsv"); print(T2, row.names = FALSE)
cat("methylation by oyster:", paste(s, round(mm, 1)), "\n")

## 3. analysis choices, bacteria v host, within buckets
ve <- apply(E, 1, var); ex <- function(n) E[order(-ve)[1:min(n, nrow(E))], ]; abund <- function(x, n) clr(x[order(-rowSums(x))[1:min(n, nrow(x))], ])
AC <- do.call(rbind, lapply(c(30, 100, 1000), function(g) do.call(rbind, lapply(c(500, 2000, 20000), function(h) do.call(rbind, lapply(1:2, function(j) { A <- abund(list(rr, v6)[[j]], g); B <- ex(h)
  data.frame(bacteria = names(L)[j], genera = nrow(A), host_genes = nrow(B), p_distance = signif(fl(A, B, X2, PB)[2], 3), p_shape = signif(fl(A, B, X2, PB, shape = TRUE)[2], 3)) })))))); w(AC, "analysis_choices.tsv"); print(AC, row.names = FALSE)

## 4. power. Host oysters are first shuffled within buckets to break any real link; then the main
## within-bucket bacterial axis is added to a share of genes so that it explains r2 of each.
Q2 <- diag(12) - X2 %*% solve(crossprod(X2), t(X2)); ax <- prcomp(t(L[[1]] %*% Q2))$x[, 1]; ax <- ax / sd(ax); H5k <- L[[3]]; set20 <- function(Y, i) rowMeans(Y[i, ])
pw <- do.call(rbind, lapply(c(.1, .3), function(sh) do.call(rbind, lapply(c(0, .3, .5, .7, .9), function(r2) { z <- replicate(200, { Y <- H5k[, PB[sample(nrow(PB), 1), ]]; n <- nrow(Y); hit <- sample(n, sh * n); sdr <- apply(Y[hit, ] %*% Q2, 1, sd)
    Y[hit, ] <- Y[hit, ] * sqrt(1 - r2) + outer(sdr * sqrt(r2) * sample(c(-1, 1), length(hit), TRUE), ax); P <- PB[sample(nrow(PB), 200), ]
    t0 <- tm(Y, cbind(ax, apply(P[1:100, ], 1, function(o) ax[o])), X2); g <- sample(hit, 20); sg <- sign(t0[g, 1]); u <- abs(colMeans(t0[g, ] * if (r2 > 0) sg else sample(c(-1, 1), 20, TRUE)))
    nf <- sum(p.adjust(2 * pt(-abs(t0[, 1]), 12 - 6), "BH") < .05); c(fl(L[[1]], Y, X2, P)[2] < .05, fl(L[[1]], Y, X2, P, shape = TRUE)[2] < .05, nf > 0, nf) })
  data.frame(share_of_genes = sh, r2_per_gene = r2, power_distance = mean(z[1, ]), power_shape = mean(z[2, ]), power_any_gene_fdr05 = mean(z[3, ]), median_genes_found = median(z[4, ])) })))); w(pw, "power.tsv"); print(pw, row.names = FALSE)
