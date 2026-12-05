# Exact ICL of a given hard partition for the plain Poisson and the Gaussian (common variance) models of nwsbm, by NUMERICAL INTEGRATION
# (no R package has these models). Run: Rscript dev/ref_exact_valued.R dev/ref
# Poisson: rate of each block pair ~ Gamma(shape 1, rate 1/p), p = mean tie value over the ordered pairs; Gaussian: block means N(m0, s2 / 1),
# m0 = overall mean, s2 ~ inverse-gamma(2, v), v = sample variance (1/n) of the ties; Dirichlet(1) on the block proportions; diagonal is no tie.
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "dev/ref"
lbeta_prop <- function(cnt, n) { K <- length(cnt); lgamma(K) + sum(lgamma(cnt + 1)) - lgamma(n + K) }
cells <- function(A, z, directed) {
  K <- max(z); res <- list()
  for (k in 1:K) for (l in 1:K) {
    if (!directed && l < k) next
    I <- which(z == k); J <- which(z == l)
    if (directed) v <- as.vector(A[I, J][outer(I, J, "!=")]) else if (k == l) v <- A[I, I][upper.tri(A[I, I])] else v <- as.vector(A[I, J])
    if (length(v) > 0) res[[length(res) + 1]] <- v
  }
  res
}
icl_pois <- function(A, z, directed) {
  n <- nrow(A); cl <- cells(A, z, directed)
  allv <- unlist(cl); p <- sum(A[row(A) != col(A)]) / (n * (n - 1))
  s <- 0
  for (v in cl) {
    lg <- function(lam) dgamma(lam, shape = 1, rate = 1 / p, log = TRUE) + sapply(lam, function(x) sum(dpois(v, x, log = TRUE)))
    up <- 50 * (1 + mean(v)) + 50
    mode <- optimize(lg, c(1e-8, up), maximum = TRUE)$maximum; mx <- lg(mode)
    I <- integrate(function(x) exp(lg(x) - mx), 1e-12, up, subdivisions = 4000, rel.tol = 1e-12)$value
    s <- s + log(I) + mx
  }
  s + lbeta_prop(tabulate(z), n)
}
icl_gauss <- function(A, z, directed) {
  n <- nrow(A); cl <- cells(A, z, directed)
  allv <- unlist(cl); m0 <- mean(allv); v0 <- mean(allv^2) - m0^2; a0 <- 2; b0 <- v0
  lcell <- function(v, s2) { N <- length(v); S <- s2 * (diag(N) + matrix(1, N, N)); R <- chol(S); y <- backsolve(R, v - m0, transpose = TRUE); -0.5 * N * log(2 * pi) - sum(log(diag(R))) - 0.5 * sum(y^2) }
  lf <- function(s2) sapply(s2, function(x) { r <- sum(sapply(cl, lcell, s2 = x)) + a0 * log(b0) - lgamma(a0) - (a0 + 1) * log(x) - b0 / x; r })
  g <- optimize(lf, c(1e-6, 100 * (1 + v0)), maximum = TRUE); mx <- g$objective
  I <- integrate(function(x) exp(lf(x) - mx), 0, g$maximum * 20, subdivisions = 5000, rel.tol = 1e-12)$value
  log(I) + mx + lbeta_prop(tabulate(z), n)
}
set.seed(20261205)
res <- data.frame()
for (cfg in list(c("poisson", 0), c("poisson", 1), c("gaussian", 0), c("gaussian", 1))) {
  mod <- cfg[1]; dir <- as.integer(cfg[2]) == 1
  n <- 16; z <- rep(1:2, each = 8)
  mu <- matrix(c(8, 1, 1, 6), 2)[z, z]
  A <- if (mod == "poisson") matrix(rpois(n * n, mu), n, n) else matrix(rnorm(n * n, mu * 2, 1), n, n)
  if (!dir) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0
  nm <- paste0("ex_", substr(mod, 1, 2), "_", if (dir) "d" else "u")
  idx <- which(A != 0, arr.ind = TRUE); if (!dir) idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
  write.csv(data.frame(from = idx[, 1], to = idx[, 2], value = A[idx]), file.path(out, paste0(nm, "_edges.csv")), row.names = FALSE)
  write.csv(data.frame(from = integer(0), to = integer(0)), file.path(out, paste0(nm, "_missing.csv")), row.names = FALSE)
  write.csv(data.frame(id = 1:n, truth = z), file.path(out, paste0(nm, "_truth.csv")), row.names = FALSE)
  ic <- if (mod == "poisson") icl_pois(A, z, dir) else icl_gauss(A, z, dir)
  res <- rbind(res, data.frame(name = nm, model = mod, directed = dir, n = n, icl_exact = ic))
}
write.csv(res, file.path(out, "exact_valued_ref.csv"), row.names = FALSE)
print(res, digits = 12)
