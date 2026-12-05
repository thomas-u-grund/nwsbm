# Independent check of the exact ICL of the Gaussian covariate model (one common variance): for a given partition, the regression coefficients and block means are integrated
# analytically as a multivariate normal marginal, the variance numerically (log scale), with the prior of the help file: m_c ~ N(m0, s2), beta_k ~ N(0, s2 r_k),
# r_k = mean of x_k^2, s2 ~ inverse-gamma(2, v). Writes dev/ref/exact_gcov_ref.csv (fixture, value of log p(y | z) + log p(z)).
args <- commandArgs(TRUE); out <- ifelse(length(args) > 0, args[1], "dev/ref")
fx <- list(list("cg_u_n80_Q2", 80, 1))
res <- data.frame()
for (f in fx) {
  nm <- f[[1]]; n <- f[[2]]; np <- f[[3]]
  E <- read.csv(sprintf("%s/%s_edges.csv", out, nm)); Z <- read.csv(sprintf("%s/%s_membership.csv", out, nm))$block
  A <- matrix(0, n, n); A[cbind(E$from, E$to)] <- E$value; A <- A + t(A)
  Xs <- lapply(1:np, function(k) as.matrix(read.csv(sprintf("%s/%s_cov%d.csv", out, nm, k), header = FALSE)))
  idx <- which(upper.tri(A), arr.ind = TRUE)
  y <- A[idx]; N <- length(y)
  za <- pmin(Z[idx[,1]], Z[idx[,2]]); zb <- pmax(Z[idx[,1]], Z[idx[,2]])
  cellid <- paste(za, zb); cells <- sort(unique(cellid))
  D <- sapply(cells, function(cc) as.numeric(cellid == cc))
  X <- sapply(Xs, function(M) M[idx])
  Dm <- cbind(D, X); K <- ncol(D)
  m0 <- mean(y); v <- mean(y^2) - m0^2
  r <- colMeans(X^2)
  mu0 <- c(rep(m0, K), rep(0, np)); lam0 <- c(rep(1, K), r)
  # y | s2 ~ N(Dm mu0, s2 (I + Dm Lam0^-1 Dm')) : s2 factors out, so only a scale: use the quadratic form once
  M <- diag(N) + Dm %*% (t(Dm) / lam0)
  L <- chol(M); w <- backsolve(L, y - Dm %*% mu0, transpose = TRUE)
  q <- sum(w^2); ld <- 2 * sum(log(diag(L)))
  a0 <- 2; b0 <- v
  logint <- function(ls2) { s2 <- exp(ls2); -0.5 * N * log(2 * pi * s2) - 0.5 * ld - 0.5 * q / s2 + a0 * log(b0) - lgamma(a0) - (a0 + 1) * log(s2) - b0 / s2 + ls2 }
  mx <- optimize(logint, c(-15, 10), maximum = TRUE)$objective
  val <- mx + log(integrate(function(ls2) exp(logint(ls2) - mx), -30, 30, subdivisions = 2000, rel.tol = 1e-10)$value)
  cnt <- as.vector(table(Z)); Kz <- length(cnt)
  icl <- val + lgamma(Kz) + sum(lgamma(cnt + 1)) - lgamma(n + Kz)
  res <- rbind(res, data.frame(fixture = nm, icl = icl, ly = val))
  cat(nm, "exact ICL", icl, "\n")
}
write.csv(res, sprintf("%s/exact_gcov_ref.csv", out), row.names = FALSE)
