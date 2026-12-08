# Reference fits of the multiplex model with bipartite layers and of the multipartite model (R sbm 1.0.0 estimateMultiplexSBM / estimateMultipartiteSBM, via
# GREMLINS) for nwsbm. Run: Rscript dev/ref_multipartite.R dev/ref
# Per fixture <name>: <name>_net<m>.csv (data matrix of network m, no header), <name>_fit.csv (blocks of every group, ICL), <name>_icl.csv (visited models),
# <name>_mem<k>.csv (hard memberships of group k), <name>_truth<k>.csv, <name>_pi<m>.csv (block parameters of network m), <name>_spec.csv (group labels of the networks)
suppressMessages(library(sbm))
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sym <- function(A) { A[lower.tri(A)] <- t(A)[lower.tri(A)]; diag(A) <- 0; A }
draw <- function(model, mu, sd) { nn <- length(mu); y <- switch(model, bernoulli = rbinom(nn, 1, mu), poisson = rpois(nn, mu), gaussian = rnorm(nn, mu, sd)); matrix(y, nrow(mu), ncol(mu)) }
# spec: list of networks: list(model, rowgroup, colgroup (same = one-mode undirected), P (block parameter matrix)); sizes/blocks: named vectors by group
fixture <- function(name, seed, n, Qtrue, specs, sd = 0.7, qmax) {
  set.seed(seed)
  z <- lapply(names(n), function(g) sample(rep(seq_len(Qtrue[[g]]), length.out = n[[g]])))
  names(z) <- names(n)
  nets <- list(); lst <- list()
  for (m in seq_along(specs)) {
    s <- specs[[m]]; a <- s$rg; b <- s$cg
    mu <- s$P[z[[a]], z[[b]], drop = FALSE]
    A <- draw(s$model, mu, sd)
    isdir <- isTRUE(s$dir)
    if (a == b) { if (isdir) diag(A) <- 0 else A <- sym(A) }
    nets[[m]] <- A
    write.table(A, file.path(out, sprintf("%s_net%d.csv", name, m)), sep = ",", row.names = FALSE, col.names = FALSE)
    lst[[m]] <- if (a == b) defineSBM(A, s$model, type = "simple", directed = isdir, dimLabels = c(a)) else defineSBM(A, s$model, type = "bipartite", dimLabels = c(row = a, col = b))
  }
  for (g in names(n)) write.csv(data.frame(id = seq_along(z[[g]]), truth = z[[g]]), file.path(out, sprintf("%s_truth%d.csv", name, match(g, names(n)))), row.names = FALSE)
  est <- list(verbosity = 0, plot = FALSE, nbCores = 1, nbBlocksRange = lapply(n, function(x) c(1, qmax)))
  f <- if (length(unique(sapply(specs, function(s) c(s$rg, s$cg)))) <= 2 && all(sapply(specs, function(s) s$rg != s$cg))) estimateMultiplexSBM(lst, estimOptions = est) else estimateMultipartiteSBM(lst, estimOptions = est)
  Qh <- f$nbBlocks
  write.csv(as.data.frame(t(c(Qh, ICL = f$ICL))), file.path(out, paste0(name, "_fit.csv")), row.names = FALSE)
  write.csv(f$storedModels, file.path(out, paste0(name, "_icl.csv")), row.names = FALSE)
  for (g in names(n)) write.csv(data.frame(id = seq_len(n[[g]]), block = apply(f$probMemberships[[g]], 1, which.max)), file.path(out, sprintf("%s_mem%d.csv", name, match(g, names(n)))), row.names = FALSE)
  for (m in seq_along(specs)) write.table(f$connectParam[[m]]$mean, file.path(out, sprintf("%s_pi%d.csv", name, m)), sep = ",", row.names = FALSE, col.names = FALSE)
  # the model with the planted numbers of blocks, fitted at fixed Q (the search of R can stop at fewer blocks)
  estF <- list(verbosity = 0, plot = FALSE, nbCores = 1, nbBlocksRange = lapply(names(n), function(g) c(Qtrue[[g]], Qtrue[[g]])))
  names(estF$nbBlocksRange) <- names(n)
  ff <- if (all(sapply(specs, function(s) s$rg != s$cg))) estimateMultiplexSBM(lst, estimOptions = estF) else estimateMultipartiteSBM(lst, estimOptions = estF)
  write.csv(as.data.frame(t(c(ff$nbBlocks, ICL = ff$ICL))), file.path(out, paste0(name, "_fixfit.csv")), row.names = FALSE)
  for (g in names(n)) write.csv(data.frame(id = seq_len(n[[g]]), block = apply(ff$probMemberships[[g]], 1, which.max)), file.path(out, sprintf("%s_fixmem%d.csv", name, match(g, names(n)))), row.names = FALSE)
  for (m in seq_along(specs)) write.table(ff$connectParam[[m]]$mean, file.path(out, sprintf("%s_fixpi%d.csv", name, m)), sep = ",", row.names = FALSE, col.names = FALSE)
  cat(name, "fixed", ff$nbBlocks, "ICL", ff$ICL, "\n")
  write.csv(data.frame(net = seq_along(specs), model = sapply(specs, function(s) s$model), rg = sapply(specs, function(s) s$rg), cg = sapply(specs, function(s) s$cg), dir = sapply(specs, function(s) isTRUE(s$dir))), file.path(out, paste0(name, "_spec.csv")), row.names = FALSE)
  cat(name, "blocks", Qh, "ICL", f$ICL, "\n")
}
P1 <- matrix(c(.7,.1,.2,.1,.6,.1), 2, byrow = TRUE); P2 <- matrix(c(3,.5,1,.4,2.5,.6), 2, byrow = TRUE)
fixture("mpb_bp_40x50", 11, c(r = 40, c = 50), list(r = 2, c = 3),
  list(list(model = "bernoulli", rg = "r", cg = "c", P = P1), list(model = "poisson", rg = "r", cg = "c", P = P2)), qmax = 4)
fixture("mpb_gb_45x40", 12, c(r = 45, c = 40), list(r = 2, c = 2),
  list(list(model = "gaussian", rg = "r", cg = "c", P = matrix(c(2, 0, 0.3, 1.5), 2, byrow = TRUE)), list(model = "bernoulli", rg = "r", cg = "c", P = matrix(c(.8, .15, .1, .7), 2, byrow = TRUE))), qmax = 4)
PA <- matrix(c(.6, .1, .1, .5), 2); PAB <- matrix(c(.7, .1, .15, .6), 2, byrow = TRUE); PAC <- matrix(c(3, .5, 1, .4, 2.5, .6), 2, byrow = TRUE)
fixture("mpm_3g", 13, c(A = 40, B = 30, C = 35), list(A = 2, B = 2, C = 3),
  list(list(model = "bernoulli", rg = "A", cg = "B", P = PAB), list(model = "poisson", rg = "A", cg = "C", P = PAC), list(model = "bernoulli", rg = "A", cg = "A", P = PA)), qmax = 3)
PD <- matrix(c(2.5, .4, .3, 1.8), 2, byrow = TRUE); PG <- matrix(c(2, 0, 0.5, 1.5), 2, byrow = TRUE)
fixture("mpm_dir", 14, c(A = 40, B = 45), list(A = 2, B = 2),
  list(list(model = "poisson", rg = "A", cg = "A", P = PD, dir = TRUE), list(model = "gaussian", rg = "A", cg = "B", P = PG)), qmax = 3)
