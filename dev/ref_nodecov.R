# Reference fits with node covariates of the block memberships for nwsbm: R sbm 1.0.0 (blockmodels 1.2.1), estimateSimpleSBM / estimateBipartiteSBM with
# nodesCovariates (the design matrix, a constant column included: R does not add one). Run: Rscript dev/ref_nodecov.R dev/ref
# Writes <name>_edges.csv, _missing.csv, _truth.csv (_truth2.csv), _nodex.csv (design without the constant, no header; _nodex2.csv), _fit.csv, _membership.csv
# (_membership2.csv), _pi.csv, _icl.csv, _B.csv (coefficients, p x Q, last column 0; _G.csv for the columns of a two-mode network).
suppressMessages(library(sbm))
args <- commandArgs(TRUE); out <- args[1]; if (is.na(out)) out <- "dev/ref"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sym <- function(M) { M[lower.tri(M)] <- t(M)[lower.tri(M)]; M }
softmax <- function(Z) { Z <- Z - apply(Z, 1, max); E <- exp(Z); E / rowSums(E) }
draw_z <- function(X, B) apply(softmax(cbind(1, X) %*% B), 1, function(p) sample(seq_along(p), 1, prob = p))
gen <- function(model, eta, sd) { nn <- length(eta); y <- switch(model, bernoulli = rbinom(nn, 1, eta), poisson = rpois(nn, eta), gaussian = rnorm(nn, eta, sd)); matrix(y, nrow(eta), ncol(eta)) }
write_net <- function(name, A, directed, twomode) {
  idx <- which(A != 0, arr.ind = TRUE); if (!directed && !twomode) idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
  write.csv(data.frame(from = idx[, 1], to = idx[, 2], value = A[idx]), file.path(out, paste0(name, "_edges.csv")), row.names = FALSE)
  write.csv(data.frame(from = integer(0), to = integer(0)), file.path(out, paste0(name, "_missing.csv")), row.names = FALSE)
}
opt <- function(qmax) list(verbosity = 0, plot = FALSE, nbCores = 1, exploreMax = qmax)
one <- function(name, model, n, Pm, B, p, directed, seed, sd = 1, qmax = 5) {
  set.seed(seed); X <- matrix(rnorm(n * p), n, p); z <- draw_z(X, B)
  mu <- Pm[z, z]; A <- gen(model, mu, sd); if (!directed) A <- sym(A); diag(A) <- 0
  write_net(name, A, directed, FALSE)
  write.csv(data.frame(id = 1:n, truth = z), file.path(out, paste0(name, "_truth.csv")), row.names = FALSE)
  write.table(X, file.path(out, paste0(name, "_nodex.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  f <- estimateSimpleSBM(A, model, directed = directed, nodesCovariates = cbind(1, X), estimOptions = opt(qmax))
  write.csv(data.frame(Q = f$nbBlocks, ICL = f$ICL, n = n), file.path(out, paste0(name, "_fit.csv")), row.names = FALSE)
  write.csv(data.frame(id = 1:n, block = apply(f$probMemberships, 1, which.max)), file.path(out, paste0(name, "_membership.csv")), row.names = FALSE)
  write.csv(f$connectParam$mean, file.path(out, paste0(name, "_pi.csv")), row.names = FALSE)
  write.csv(f$storedModels, file.path(out, paste0(name, "_icl.csv")), row.names = FALSE)
  Bh <- f$nodesCovariatesParam; write.table(Bh, file.path(out, paste0(name, "_B.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  cat(name, "Q", f$nbBlocks, "ICL", f$ICL, "\n")
}
two <- function(name, model, n1, n2, Pm, B1, B2, p1, p2, seed, sd = 1, qmax = 4) {
  set.seed(seed); X1 <- matrix(rnorm(n1 * p1), n1, p1); X2 <- matrix(rnorm(n2 * p2), n2, p2)
  z1 <- draw_z(X1, B1); z2 <- if (!is.null(B2)) draw_z(X2, B2) else sample(1:ncol(Pm), n2, TRUE)
  A <- gen(model, Pm[z1, z2], sd)
  write_net(name, A, FALSE, TRUE)
  write.csv(data.frame(id = 1:n1, truth = z1), file.path(out, paste0(name, "_truth.csv")), row.names = FALSE)
  write.csv(data.frame(id = 1:n2, truth = z2), file.path(out, paste0(name, "_truth2.csv")), row.names = FALSE)
  write.table(X1, file.path(out, paste0(name, "_nodex.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  if (!is.null(B2)) write.table(X2, file.path(out, paste0(name, "_nodex2.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  nc <- list(cbind(1, X1), if (!is.null(B2)) cbind(1, X2) else NULL)
  f <- estimateBipartiteSBM(A, model, nodesCovariates = nc, estimOptions = opt(qmax))
  write.csv(data.frame(Q1 = f$nbBlocks[1], Q2 = f$nbBlocks[2], ICL = f$ICL, n1 = n1, n2 = n2), file.path(out, paste0(name, "_fit.csv")), row.names = FALSE)
  write.csv(data.frame(id = 1:n1, block = apply(f$probMemberships$row, 1, which.max)), file.path(out, paste0(name, "_membership.csv")), row.names = FALSE)
  write.csv(data.frame(id = 1:n2, block = apply(f$probMemberships$col, 1, which.max)), file.path(out, paste0(name, "_membership2.csv")), row.names = FALSE)
  write.csv(f$connectParam$mean, file.path(out, paste0(name, "_pi.csv")), row.names = FALSE)
  write.csv(f$storedModels, file.path(out, paste0(name, "_icl.csv")), row.names = FALSE)
  print(str(f$nodesCovariatesParam))
  cat(name, "Q", f$nbBlocks, "ICL", f$ICL, "\n")
}
# memberships driven by two covariates: B has the constant in row 1, coefficients of the covariates after; last column 0 (reference block)
B3 <- cbind(c(0.2, 1.8, -0.5), c(-0.3, -1.6, 0.9), c(0, 0, 0))
B2 <- cbind(c(0.3, 2.2, -0.6), c(0, 0, 0))
one("nc_b_u_n150_Q3", "bernoulli", 150, matrix(c(.35,.05,.08,.05,.30,.07,.08,.07,.28), 3), B3, 2, FALSE, 71)
one("nc_p_d_n120_Q2", "poisson", 120, matrix(c(2.5,.4,.5,2.0), 2), B2[1:2, ], 1, TRUE, 72)
one("nc_g_u_n120_Q2", "gaussian", 120, matrix(c(1.5,0,0.2,1.0), 2), B2[1:2, ], 1, FALSE, 73, sd = 0.7)
Bc <- cbind(c(0.2, 2.0), c(0, 0))
two("nc_b_lbm_70x80", "bernoulli", 70, 80, matrix(c(.45,.08,.10,.40), 2, byrow = TRUE), Bc, Bc, 1, 1, 74)
two("nc_g_lbm_60x70_row", "gaussian", 60, 70, matrix(c(2,0,0.3,1.5), 2, byrow = TRUE), Bc, NULL, 1, 0, 75, sd = 0.6)
# node covariates together with a dyadic covariate (Poisson, undirected)
{
  name <- "nc_pc_u_n100_Q2"; n <- 100; set.seed(76); X <- matrix(rnorm(n), n, 1); z <- draw_z(X, B2[1:2, ])
  w <- runif(n); cv <- abs(outer(w, w, "-")); Pm <- matrix(c(2.2, .4, .4, 1.8), 2)
  A <- gen("poisson", exp(log(Pm[z, z]) - 1.0 * cv), 1); A <- sym(A); diag(A) <- 0
  write_net(name, A, FALSE, FALSE)
  write.csv(data.frame(id = 1:n, truth = z), file.path(out, paste0(name, "_truth.csv")), row.names = FALSE)
  write.table(X, file.path(out, paste0(name, "_nodex.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  write.table(cv, file.path(out, paste0(name, "_cov1.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  f <- estimateSimpleSBM(A, "poisson", directed = FALSE, covariates = list(cv), nodesCovariates = cbind(1, X), estimOptions = opt(4))
  write.csv(data.frame(Q = f$nbBlocks, ICL = f$ICL, n = n, beta = as.vector(f$covarParam)), file.path(out, paste0(name, "_fit.csv")), row.names = FALSE)
  write.csv(data.frame(id = 1:n, block = apply(f$probMemberships, 1, which.max)), file.path(out, paste0(name, "_membership.csv")), row.names = FALSE)
  write.csv(f$storedModels, file.path(out, paste0(name, "_icl.csv")), row.names = FALSE)
  write.table(f$nodesCovariatesParam, file.path(out, paste0(name, "_B.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
  cat(name, "Q", f$nbBlocks, "ICL", f$ICL, "beta", f$covarParam, "\n")
}
