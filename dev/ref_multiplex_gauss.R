# Reference fits of the multiplex model with Gaussian layers (R sbm estimateMultiplexSBM, independent layers, i.e. GREMLINS: one mean and one
# variance per block pair and layer) and of the pooled-variance variant (blockmodels BM_gaussian_multivariate_independent_homoscedastic).
# Run: Rscript dev/ref_multiplex_gauss.R dev/ref
# The diagonal is missing in every layer (no self loops). Writes mg_<name>_L<l>_edges.csv, _missing.csv, _truth.csv, _fit.csv (Q, ICL), _membership.csv, _pi<l>.csv, _var<l>.csv (sbm), _icl.csv;
# and mh_<name>_* (blockmodels homoscedastic: _fit.csv, _membership.csv, _pi<l>.csv, _sigma2.csv, _icl.csv) for the same data.
suppressMessages({library(sbm); library(blockmodels)})
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
sym <- function(A) { A[lower.tri(A)] <- t(A)[lower.tri(A)]; A }
one <- function(name, n, z, Ps, Ss, models, dir, seed, qmax = 6) {
  set.seed(seed); L <- length(Ps); nets <- list()
  for (l in 1:L) {
    mu <- Ps[[l]][z, z]
    if (models[l] == "gaussian") A <- matrix(rnorm(n * n, mu, Ss[[l]][z, z]), n, n)
    else A <- matrix(rbinom(n * n, 1, mu), n, n)
    if (!dir) A <- sym(A)
    diag(A) <- NA
    nets[[l]] <- A
    idx <- which(!is.na(A) & (A != 0 | models[l] == "gaussian"), arr.ind = TRUE); idx <- idx[idx[, 1] != idx[, 2], , drop = FALSE]
    if (!dir) idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
    write.csv(data.frame(from = idx[, 1], to = idx[, 2], value = A[idx]), file.path(out, sprintf("mg_%s_L%d_edges.csv", name, l)), row.names = FALSE)
    write.csv(data.frame(from = integer(0), to = integer(0)), file.path(out, sprintf("mg_%s_L%d_missing.csv", name, l)), row.names = FALSE)
  }
  write.csv(data.frame(id = 1:n, truth = z), file.path(out, sprintf("mg_%s_truth.csv", name)), row.names = FALSE)
  lst <- lapply(1:L, function(l) defineSBM(nets[[l]], models[l], directed = dir, dimLabels = "node"))
  fit <- estimateMultiplexSBM(lst, estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1, nbBlocksRange = list(node = c(1, qmax))))
  Q <- fit$nbBlocks[[1]]
  write.csv(data.frame(Q = Q, ICL = fit$ICL, n = n, L = L), file.path(out, sprintf("mg_%s_fit.csv", name)), row.names = FALSE)
  write.csv(data.frame(id = 1:n, block = apply(fit$probMemberships[[1]], 1, which.max)), file.path(out, sprintf("mg_%s_membership.csv", name)), row.names = FALSE)
  for (l in 1:L) {
    cp <- fit$connectParam[[l]]
    write.csv(cp$mean, file.path(out, sprintf("mg_%s_pi%d.csv", name, l)), row.names = FALSE)
    if (models[l] == "gaussian") write.csv(cp$var, file.path(out, sprintf("mg_%s_var%d.csv", name, l)), row.names = FALSE)
  }
  write.csv(fit$storedModels, file.path(out, sprintf("mg_%s_icl.csv", name)), row.names = FALSE)
  cat("sbm", name, "Q =", Q, "ICL =", fit$ICL, "\n")
  if (all(models == "gaussian")) {      # blockmodels, pooled variance; the diagonal is not part of the data
    adj <- lapply(nets, function(A) { A[is.na(A)] <- 0; A })
    bm <- BM_gaussian_multivariate_independent_homoscedastic(if (dir) "SBM" else "SBM_sym", adj, verbosity = 0, plotting = character(0), explore_min = qmax, explore_max = qmax, ncores = 1)
    bm$estimate()
    Qh <- which.max(bm$ICL)
    write.csv(data.frame(Q = Qh, ICL = bm$ICL[Qh]), file.path(out, sprintf("mh_%s_fit.csv", name)), row.names = FALSE)
    write.csv(data.frame(Q = seq_along(bm$ICL), ICL = bm$ICL), file.path(out, sprintf("mh_%s_icl.csv", name)), row.names = FALSE)
    write.csv(data.frame(id = 1:n, block = apply(bm$memberships[[Qh]]$Z, 1, which.max)), file.path(out, sprintf("mh_%s_membership.csv", name)), row.names = FALSE)
    write.csv(data.frame(sigma2 = bm$model_parameters[[Qh]]$sigma2), file.path(out, sprintf("mh_%s_sigma2.csv", name)), row.names = FALSE)
    for (l in 1:L) write.csv(bm$model_parameters[[Qh]]$mu[[l]], file.path(out, sprintf("mh_%s_pi%d.csv", name, l)), row.names = FALSE)
    cat("blockmodels homoscedastic", name, "Q =", Qh, "ICL =", bm$ICL[Qh], "\n")
  }
}
M1 <- matrix(c(2, 0, 0, 0, 3, 1, 0, 1, 4), 3) * 0.6; M2 <- matrix(c(0, 1.5, 0, 1.5, 0, 0.5, 0, 0.5, 2), 3)
S1 <- matrix(c(1, 0.5, 0.5, 0.5, 2, 0.8, 0.5, 0.8, 1.5), 3); S2 <- matrix(c(0.7, 1.2, 1.2, 1.2, 0.7, 0.9, 1.2, 0.9, 1.6), 3)
P1 <- matrix(c(.5, .05, .05, .05, .4, .1, .05, .1, .45), 3)
one("gg_u", 90, rep(1:3, c(30, 30, 30)), list(M1, M2), list(S1, S2), c("gaussian", "gaussian"), FALSE, 21)
one("gg_d", 90, rep(1:3, c(28, 32, 30)), list(M2, M1), list(S2, S1), c("gaussian", "gaussian"), TRUE, 22)
one("gb_u", 90, rep(1:3, c(25, 35, 30)), list(M1, P1), list(S1, S1), c("gaussian", "bernoulli"), FALSE, 23)
one("g3_u", 80, rep(1:2, c(40, 40)), list(M1[1:2, 1:2], M2[1:2, 1:2], M1[1:2, 1:2] + 1), list(S1[1:2, 1:2], S2[1:2, 1:2], S1[1:2, 1:2]), rep("gaussian", 3), FALSE, 24, qmax = 4)
