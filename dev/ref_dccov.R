# Reference for degree-corrected Poisson blocks with covariates (no R package has this model): planted networks and, for the one-block model, the independent maximum likelihood
# fit by glm with actor fixed effects (sender + receiver indicators), mean_ij = exp(a_i + a_j + x_ij' beta).
args <- commandArgs(TRUE); out <- ifelse(length(args) > 0, args[1], "dev/ref")
make <- function(name, n, Q, dir, seed, beta, planted = TRUE) {
  set.seed(seed); z <- sample(rep(1:Q, length.out = n)); th <- exp(rnorm(n, 0, 0.5)); th <- th / mean(th)
  P <- matrix(0.25, Q, Q); diag(P) <- 0.9; if (Q == 1) P <- matrix(0.6)
  X <- matrix(rnorm(n * n), n, n); if (!dir) X <- (X + t(X)) / sqrt(2); diag(X) <- 0
  A <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) if (i != j && (dir || i < j)) A[i,j] <- rpois(1, th[i] * th[j] * P[z[i], z[j]] * exp(beta * X[i,j]))
  if (!dir) A <- A + t(A)
  w <- which(A > 0, arr.ind = TRUE); if (!dir) w <- w[w[,1] < w[,2], , drop = FALSE]
  write.csv(data.frame(from = w[,1], to = w[,2], value = A[w]), sprintf("%s/%s_edges.csv", out, name), row.names = FALSE)
  file.create(sprintf("%s/%s_missing.csv", out, name))
  write.table(X, sprintf("%s/%s_cov1.csv", out, name), sep = ",", row.names = FALSE, col.names = FALSE)
  write.csv(data.frame(block = z), sprintf("%s/%s_truth.csv", out, name), row.names = FALSE)
  # glm with actor effects (one-block model)
  idx <- which(row(A) != col(A) & (dir | row(A) < col(A)), arr.ind = TRUE)
  y <- A[idx]; x <- X[idx]
  if (dir) { Do <- model.matrix(~ 0 + factor(idx[,1], levels = 1:n)); Di <- model.matrix(~ 0 + factor(idx[,2], levels = 1:n)); D <- cbind(Do, Di[, -1]) }
  else { D <- matrix(0, nrow(idx), n); D[cbind(1:nrow(idx), idx[,1])] <- 1; D[cbind(1:nrow(idx), idx[,2])] <- D[cbind(1:nrow(idx), idx[,2])] + 1 }
  g <- glm.fit(cbind(D, x), y, family = poisson(), control = list(epsilon = 1e-12, maxit = 200))
  ll <- sum(dpois(y, g$fitted.values, log = TRUE))
  write.csv(data.frame(beta = g$coefficients[length(g$coefficients)], ll = ll), sprintf("%s/%s_glm.csv", out, name), row.names = FALSE)
  cat(name, "glm beta", g$coefficients[length(g$coefficients)], "ll", ll, "\n")
}
make("dcc_u_n40", 40, 1, FALSE, 31, 0.4)
make("dcc_u_n90_Q2", 90, 2, FALSE, 32, 0.4)
make("dcc_d_n70_Q2", 70, 2, TRUE, 33, -0.3)
