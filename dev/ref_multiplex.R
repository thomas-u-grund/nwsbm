# Reference fits of the multiplex model (R sbm estimateMultiplexSBM, independent layers) for the tests of nwsbm.
# Run: Rscript dev/ref_multiplex.R dev/ref  (writes mx_<name>_L<l>_edges.csv, _truth.csv, _fit.csv (Q, ICL), _membership.csv, _pi<l>.csv, _icl.csv)
suppressMessages(library(sbm))
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
sym <- function(A) { A[lower.tri(A)] <- t(A)[lower.tri(A)]; diag(A) <- 0; A }
one <- function(name, n, z, Ps, models, dir, seed) {
  set.seed(seed); L <- length(Ps); nets <- list()
  for (l in 1:L) {
    mu <- Ps[[l]][z, z]
    A <- if (models[l] == "bernoulli") matrix(rbinom(n * n, 1, mu), n, n) else matrix(rpois(n * n, mu), n, n)
    if (!dir) A <- sym(A) else diag(A) <- 0
    nets[[l]] <- A
    idx <- which(A != 0, arr.ind = TRUE); if (!dir) idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
    write.csv(data.frame(from = idx[, 1], to = idx[, 2], value = A[idx]), file.path(out, sprintf("mx_%s_L%d_edges.csv", name, l)), row.names = FALSE)
    write.csv(data.frame(from = integer(0), to = integer(0)), file.path(out, sprintf("mx_%s_L%d_missing.csv", name, l)), row.names = FALSE)
  }
  write.csv(data.frame(id = 1:n, truth = z), file.path(out, sprintf("mx_%s_truth.csv", name)), row.names = FALSE)
  lst <- lapply(1:L, function(l) defineSBM(nets[[l]], models[l], directed = dir, dimLabels = "node"))
  fit <- estimateMultiplexSBM(lst, estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1, nbBlocksRange = list(node = c(1, 6))))
  Q <- fit$nbBlocks[[1]]
  write.csv(data.frame(Q = Q, ICL = fit$ICL, n = n, L = L), file.path(out, sprintf("mx_%s_fit.csv", name)), row.names = FALSE)
  write.csv(data.frame(id = 1:n, block = apply(fit$probMemberships[[1]], 1, which.max)), file.path(out, sprintf("mx_%s_membership.csv", name)), row.names = FALSE)
  for (l in 1:L) write.csv(fit$connectParam[[l]]$mean, file.path(out, sprintf("mx_%s_pi%d.csv", name, l)), row.names = FALSE)
  write.csv(fit$storedModels, file.path(out, sprintf("mx_%s_icl.csv", name)), row.names = FALSE)
  cat(name, "Q =", Q, "ICL =", fit$ICL, "\n")
}
P1 <- matrix(c(.5, .05, .05, .05, .4, .1, .05, .1, .45), 3); P2 <- matrix(c(.1, .4, .1, .4, .1, .1, .1, .1, .5), 3); P3 <- matrix(c(3, .3, .3, .3, 2, .6, .3, .6, 4), 3)
one("bb_u", 90, rep(1:3, c(30, 30, 30)), list(P1, P2), c("bernoulli", "bernoulli"), FALSE, 11)
one("bbp_u", 90, rep(1:3, c(25, 35, 30)), list(P1, P2, P3), c("bernoulli", "bernoulli", "poisson"), FALSE, 12)
one("bp_d", 100, rep(1:2, c(50, 50)), list(P1[1:2, 1:2], P3[1:2, 1:2]), c("bernoulli", "poisson"), TRUE, 13)
