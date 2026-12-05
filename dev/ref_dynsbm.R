# Reference fits of R dynsbm (select.dynsbm) on simulated dynamic networks; writes edge lists per wave and the selected fit.
args <- commandArgs(TRUE); out <- ifelse(length(args) > 0, args[1], "dev/ref")
suppressMessages(library(dynsbm))
sim <- function(name, n, T, directed, seed) {
  set.seed(seed); Q <- 3
  P <- matrix(c(.45,.05,.05, .05,.4,.08, .05,.08,.35), 3)
  trans <- matrix(c(.85,.1,.05, .1,.8,.1, .05,.1,.85), 3, byrow = TRUE)
  z <- matrix(0, n, T); z[,1] <- sample(1:Q, n, TRUE)
  for (t in 2:T) for (i in 1:n) z[i,t] <- sample(1:Q, 1, prob = trans[z[i,t-1],])
  Y <- array(0, c(T, n, n))
  for (t in 1:T) { M <- matrix(rbinom(n*n, 1, P[z[,t], z[,t]]), n, n); diag(M) <- 0
    if (!directed) { M[lower.tri(M)] <- t(M)[lower.tri(M)] }; Y[t,,] <- M }
  list(Y = Y, z = z)
}
for (spec in list(list("u", 60, 4, FALSE, 11), list("d", 50, 3, TRUE, 12))) {
  nm <- spec[[1]]; n <- spec[[2]]; T <- spec[[3]]; dir <- spec[[4]]
  s <- sim(nm, n, T, dir, spec[[5]])
  for (t in 1:T) { w <- which(s$Y[t,,] > 0, arr.ind = TRUE); if (!dir) w <- w[w[,1] < w[,2], , drop = FALSE]
    write.csv(data.frame(from = w[,1], to = w[,2], value = 1), sprintf("%s/dyn_%s_T%d_edges.csv", out, nm, t), row.names = FALSE); file.create(sprintf("%s/dyn_%s_T%d_missing.csv", out, nm, t)) }
  fits <- select.dynsbm(s$Y, Qmin = 2, Qmax = 4, edge.type = "binary", directed = dir, nstart = 25, plot = FALSE)
  icl <- sapply(fits, dynsbm:::compute.icl); k <- which.max(icl); f <- fits[[k]]; Q <- k + 1
  cat(nm, "Q =", Q, "ICL =", icl, "loglik =", f$loglikelihood, "\n")
  write.csv(data.frame(Q = 2:4, icl = icl, loglik = sapply(fits, function(x) x$loglikelihood)), sprintf("%s/dyn_%s_fit.csv", out, nm), row.names = FALSE)
  write.csv(f$membership, sprintf("%s/dyn_%s_membership.csv", out, nm), row.names = FALSE)
  write.csv(f$trans, sprintf("%s/dyn_%s_trans.csv", out, nm), row.names = FALSE)
  write.csv(data.frame(truth = as.vector(s$z)), sprintf("%s/dyn_%s_truth.csv", out, nm), row.names = FALSE)
}
