# Reference fits of the dependent multiplex model (R sbm estimateMultiplexSBM(dependent = TRUE), i.e. blockmodels BM_bernoulli_multiplex for two Bernoulli
# layers and BM_gaussian_multivariate for Gaussian layers) for the tests of nwsbm.
# Run: Rscript dev/ref_multidep.R dev/ref   Writes md_<name>_L<l>_edges.csv, _missing.csv, _truth.csv, _fit.csv (Q, ICL), _membership.csv,
# _icl.csv (Q, ICL of every stored Q), Bernoulli: _pi00.csv ... _pi11.csv; Gaussian: _mu<l>.csv, _Sigma.csv.
suppressMessages(library(sbm))
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
sym <- function(A) { A[lower.tri(A)] <- t(A)[lower.tri(A)]; A }
wr <- function(A, name, l, dir, gauss) {
  diag(A) <- 0   # blockmodels' multivariate models do not accept NA; the diagonal is not part of the data
  idx <- which(gauss | A != 0, arr.ind = TRUE); idx <- idx[idx[, 1] != idx[, 2], , drop = FALSE]
  if (!dir) idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
  write.csv(data.frame(from = idx[, 1], to = idx[, 2], value = A[idx]), file.path(out, sprintf("md_%s_L%d_edges.csv", name, l)), row.names = FALSE)
  write.csv(data.frame(from = integer(0), to = integer(0)), file.path(out, sprintf("md_%s_L%d_missing.csv", name, l)), row.names = FALSE)
  A
}
fitit <- function(name, nets, dir, gauss, z, qmax) {
  n <- nrow(nets[[1]]); L <- length(nets)
  write.csv(data.frame(id = 1:n, truth = z), file.path(out, sprintf("md_%s_truth.csv", name)), row.names = FALSE)
  lst <- lapply(nets, function(A) defineSBM(A, if (gauss) "gaussian" else "bernoulli", directed = dir, dimLabels = "node"))
  fit <- estimateMultiplexSBM(lst, dependent = TRUE, estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1, nbBlocksRange = c(1, qmax)))
  Q <- fit$nbBlocks[[1]]
  write.csv(data.frame(Q = Q, ICL = fit$ICL, n = n, L = L), file.path(out, sprintf("md_%s_fit.csv", name)), row.names = FALSE)
  write.csv(data.frame(id = 1:n, block = apply(fit$probMemberships[[1]], 1, which.max)), file.path(out, sprintf("md_%s_membership.csv", name)), row.names = FALSE)
  write.csv(fit$storedModels, file.path(out, sprintf("md_%s_icl.csv", name)), row.names = FALSE)
  cp <- fit$connectParam
  if (gauss) {
    for (l in 1:L) write.csv(cp$mean[[l]], file.path(out, sprintf("md_%s_mu%d.csv", name, l)), row.names = FALSE)
    write.csv(cp$cov, file.path(out, sprintf("md_%s_Sigma.csv", name)), row.names = FALSE)
  } else {
    write.csv(cp$prob00, file.path(out, sprintf("md_%s_pi00.csv", name)), row.names = FALSE)
    write.csv(cp$prob01, file.path(out, sprintf("md_%s_pi01.csv", name)), row.names = FALSE)
    write.csv(cp$prob10, file.path(out, sprintf("md_%s_pi10.csv", name)), row.names = FALSE)
    write.csv(cp$prob11, file.path(out, sprintf("md_%s_pi11.csv", name)), row.names = FALSE)
  }
  cat(name, "Q =", Q, "ICL =", fit$ICL, "\n")
}
# two dependent Bernoulli layers: joint category probabilities per pair of blocks
bern <- function(name, n, z, dir, seed, qmax = 5) {
  set.seed(seed); Q <- max(z)
  p1 <- matrix(c(.45, .08, .08, .08, .35, .12, .08, .12, .40), 3)[1:Q, 1:Q]; p2 <- matrix(c(.12, .35, .10, .35, .12, .10, .10, .10, .45), 3)[1:Q, 1:Q]
  cc <- matrix(c(.10, .02, .04, .02, .08, .03, .04, .03, .12), 3)[1:Q, 1:Q]    # positive dependence between the layers
  p11 <- pmin(p1 * p2 + cc, pmin(p1, p2) - 0.005); p10 <- p1 - p11; p01 <- p2 - p11
  A1 <- A2 <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) if (i != j && (dir || i < j)) {
    q <- z[i]; l <- z[j]; u <- runif(1); pr <- c(p11[q, l], p10[q, l], p01[q, l])
    cat <- if (u < pr[1]) 1 else if (u < pr[1] + pr[2]) 2 else if (u < sum(pr)) 3 else 4
    A1[i, j] <- cat %in% c(1, 2); A2[i, j] <- cat %in% c(1, 3)
  }
  if (!dir) { A1 <- sym(A1 + t(A1)); A2 <- sym(A2 + t(A2)) }
  nets <- list(wr(A1, name, 1, dir, FALSE), wr(A2, name, 2, dir, FALSE))
  nets <- lapply(nets, function(A) { diag(A) <- 0; A })
  fitit(name, nets, dir, FALSE, z, qmax)
}
gaus <- function(name, n, z, dir, L, seed, qmax = 5) {
  set.seed(seed); Q <- max(z)
  mu <- lapply(1:L, function(k) { M <- matrix(c(0, 1.2, 0.3, 1.2, 2.0, 0.8, 0.3, 0.8, -1.0), 3)[1:Q, 1:Q] * (1 + 0.3 * (k - 1)) + (k - 1) * 0.4; M })
  Sg <- matrix(0.5, L, L); diag(Sg) <- 1.0 + 0.3 * (1:L - 1); Sg <- Sg * 0.8
  ch <- chol(Sg)
  nets <- lapply(1:L, function(k) matrix(0, n, n))
  for (i in 1:n) for (j in 1:n) if (i != j && (dir || i < j)) {
    e <- as.vector(t(ch) %*% rnorm(L))
    for (k in 1:L) nets[[k]][i, j] <- mu[[k]][z[i], z[j]] + e[k]
  }
  if (!dir) nets <- lapply(nets, function(A) sym(A + t(A)))
  nets <- lapply(1:L, function(k) wr(nets[[k]], name, k, dir, TRUE))
  fitit(name, nets, dir, TRUE, z, qmax)
}
bern("bu", 90, rep(1:2, c(45, 45)), FALSE, 31)
bern("bd", 80, rep(1:3, c(25, 30, 25)), TRUE, 32)
gaus("g2u", 80, rep(1:2, c(40, 40)), FALSE, 2, 33)
gaus("g2d", 70, rep(1:3, c(20, 25, 25)), TRUE, 2, 34)
gaus("g3u", 90, rep(1:3, c(30, 30, 30)), FALSE, 3, 35)
gaus("g3d", 60, rep(1:2, c(30, 30)), TRUE, 3, 36)
