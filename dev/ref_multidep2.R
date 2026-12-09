# Reference fits of the dependent multiplex model with two-mode layers (R sbm estimateMultiplexSBM(dependent = TRUE) on bipartite layers, i.e. blockmodels
# LBM versions of BM_bernoulli_multiplex and BM_gaussian_multivariate) for nwsbm. Run: Rscript dev/ref_multidep2.R dev/ref
# Writes md2_<name>_net<l>.csv (matrix, rows = R rows, no header), _fit.csv (Q rows, Q cols, ICL of the selected model), _icl.csv (all stored models), _memrow.csv, _memcol.csv,
# parameters of the selected model: _pi00.. _pi11.csv or _mu<l>.csv and _Sigma.csv
suppressMessages(library(sbm))
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
wr <- function(x, f) write.table(x, file.path(out, f), sep = ",", row.names = FALSE, col.names = FALSE)
run <- function(name, seed, nr, nc, Qr, Qc, gauss, qmax = 4) {
  set.seed(seed)
  zr <- sample(rep(1:Qr, length.out = nr)); zc <- sample(rep(1:Qc, length.out = nc))
  if (!gauss) {
    p1 <- matrix(runif(Qr * Qc, .1, .6), Qr); p2 <- matrix(runif(Qr * Qc, .1, .6), Qr)
    d <- matrix(runif(Qr * Qc, .0, .08), Qr); p11 <- pmin(p1 * p2 + d, pmin(p1, p2) - 0.01)
    A <- matrix(0, nr, nc); B <- A
    for (i in 1:nr) for (j in 1:nc) { q <- zr[i]; l <- zc[j]; u <- runif(1)
      c11 <- p11[q, l]; c10 <- p1[q, l] - c11; c01 <- p2[q, l] - c11
      cat <- if (u < c11) 1 else if (u < c11 + c10) 2 else if (u < c11 + c10 + c01) 3 else 4
      A[i, j] <- cat %in% c(1, 2); B[i, j] <- cat %in% c(1, 3) }
    fam <- "bernoulli"
  } else {
    m1 <- matrix(rnorm(Qr * Qc, 0, 1.5), Qr); m2 <- matrix(rnorm(Qr * Qc, 0, 1.5), Qr)
    e1 <- matrix(rnorm(nr * nc), nr); e2 <- 0.6 * e1 + 0.8 * matrix(rnorm(nr * nc), nr)
    A <- m1[zr, zc] + e1; B <- m2[zr, zc] + e2; fam <- "gaussian"
  }
  wr(A, sprintf("md2_%s_net1.csv", name)); wr(B, sprintf("md2_%s_net2.csv", name))
  write.csv(data.frame(truth = zr), file.path(out, sprintf("md2_%s_truthrow.csv", name)), row.names = FALSE)
  lst <- list(defineSBM(A, fam, type = "bipartite", dimLabels = c(row = "r", col = "c")), defineSBM(B, fam, type = "bipartite", dimLabels = c(row = "r", col = "c")))
  f <- estimateMultiplexSBM(lst, dependent = TRUE, estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1, nbBlocksRange = c(1, qmax)))
  write.csv(data.frame(Qr = f$nbBlocks[["r"]], Qc = f$nbBlocks[["c"]], ICL = f$ICL), file.path(out, sprintf("md2_%s_fit.csv", name)), row.names = FALSE)
  write.csv(data.frame(id = seq_len(nr), block = apply(f$probMemberships[["r"]], 1, which.max)), file.path(out, sprintf("md2_%s_memrow.csv", name)), row.names = FALSE)
  write.csv(data.frame(id = seq_len(nc), block = apply(f$probMemberships[["c"]], 1, which.max)), file.path(out, sprintf("md2_%s_memcol.csv", name)), row.names = FALSE)
  write.csv(f$storedModels, file.path(out, sprintf("md2_%s_icl.csv", name)), row.names = FALSE)
  cp <- f$connectParam
  if (gauss) { for (l in 1:2) wr(cp$mean[[l]], sprintf("md2_%s_mu%d.csv", name, l)); wr(cp$cov, sprintf("md2_%s_Sigma.csv", name)) }
  else for (c in c("00", "01", "10", "11")) wr(cp[[paste0("prob", c)]], sprintf("md2_%s_pi%s.csv", name, c))
  cat(name, unlist(f$nbBlocks), "ICL", f$ICL, "\n")
}
run("bb", 21, 45, 40, 2, 3, FALSE)
run("gg", 22, 40, 45, 2, 2, TRUE)
