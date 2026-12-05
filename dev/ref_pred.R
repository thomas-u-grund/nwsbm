# Reference fitted values (R sbm 1.0.0 predict()) for the tests of nwsbm estat fitted.
# Run: Rscript dev/ref_pred.R dev/ref   (writes <name>_pred.csv: n x n matrix of expected tie values from tau %*% pi %*% t(tau); reads <name>_edges.csv)
suppressMessages(library(sbm))
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
fix <- list(list("pp_u_n60_Q3", 60, FALSE, "bernoulli"), list("pp_d_n100_Q3", 100, TRUE, "bernoulli"), list("po_u_n100_Q3", 100, FALSE, "poisson"),
            list("ga_u_n100_Q3", 100, FALSE, "gaussian"), list("ga_d_n100_Q2", 100, TRUE, "gaussian"))
for (f in fix) {
  nm <- f[[1]]; n <- f[[2]]; dir <- f[[3]]; mod <- f[[4]]
  e <- read.csv(file.path(out, paste0(nm, "_edges.csv")))
  A <- matrix(0, n, n)
  v <- if ("value" %in% names(e)) e$value else rep(1, nrow(e))
  A[cbind(e$from, e$to)] <- v
  if (!dir) A[cbind(e$to, e$from)] <- v
  qs <- read.csv(file.path(out, paste0(nm, "_fit.csv")))$Q
  fit <- estimateSimpleSBM(A, mod, directed = dir, estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1, exploreMax = qs + 1))
  P <- predict(fit); diag(P) <- 0
  write.csv(P, file.path(out, paste0(nm, "_pred.csv")), row.names = FALSE)
  cat(nm, "Q =", fit$nbBlocks, "\n")
}
