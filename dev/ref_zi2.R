# References for model(zigaussian), two-mode model(zipoisson) and degree-corrected Poisson covariate models of two-mode networks (no R package has them):
# simulated networks; maximum likelihood estimates at the planted partition and for one block computed independently (closed form / optim / glm); for a tiny
# network the exact maximum of the marginal likelihood over all 2^n partitions (zero-inflated Gaussian).
args <- commandArgs(TRUE); out <- ifelse(length(args) > 0, args[1], "dev/ref")
wr <- function(A, name, dir) { w <- which(A != 0, arr.ind = TRUE); if (dir == 0) w <- w[w[,1] < w[,2], , drop = FALSE]
  write.csv(data.frame(from = w[,1], to = w[,2], value = A[w]), sprintf("%s/%s_edges.csv", out, name), row.names = FALSE); file.create(sprintf("%s/%s_missing.csv", out, name)) }
# ---- zero-inflated Gaussian, one-mode
zigsim <- function(name, n, Q, dir, seed, z0m, mum, sd) {
  set.seed(seed); z <- sample(rep(1:Q, length.out = n)); A <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) if (i != j && (dir || i < j)) A[i,j] <- ifelse(runif(1) < z0m[z[i],z[j]], 0, rnorm(1, mum[z[i],z[j]], sd))
  if (!dir) A <- A + t(A)
  wr(A, name, dir); write.csv(data.frame(block = z), sprintf("%s/%s_truth.csv", out, name), row.names = FALSE)
  idx <- which(row(A) != col(A) & (dir | row(A) < col(A)), arr.ind = TRUE); y <- A[idx]
  zz <- cbind(z[idx[,1]], z[idx[,2]]); if (!dir) zz <- t(apply(zz, 1, sort))
  key <- paste(zz[,1], zz[,2]); res <- data.frame(); nzs <- 0; ss <- 0
  for (k in sort(unique(key))) { yk <- y[key == k]; nz <- yk[yk != 0]; ab <- strsplit(k, " ")[[1]]
    res <- rbind(res, data.frame(q = as.integer(ab[1]), l = as.integer(ab[2]), z0 = mean(yk == 0), mu = mean(nz))); ss <- ss + sum((nz - mean(nz))^2); nzs <- nzs + length(nz) }
  write.csv(cbind(res, s2 = ss / nzs), sprintf("%s/%s_pairml.csv", out, name), row.names = FALSE)
  nz <- y[y != 0]; s2 <- mean((nz - mean(nz))^2); z0 <- mean(y == 0)
  ll <- sum(y == 0) * log(z0) + length(nz) * log(1 - z0) + sum(dnorm(nz, mean(nz), sqrt(s2), log = TRUE))
  write.csv(data.frame(z0 = z0, mu = mean(nz), s2 = s2, ll = ll), sprintf("%s/%s_oneblock.csv", out, name), row.names = FALSE)
}
zigsim("zig_u", 90, 3, 0, 41, matrix(c(.15,.7,.7, .7,.1,.6, .7,.6,.2), 3), matrix(c(3,0,0, 0,-2,0, 0,0,4) + 0.5, 3), 1)
zigsim("zig_d", 70, 2, 1, 42, matrix(c(.1,.75,.7,.15), 2), matrix(c(3,-1,1,-3), 2), 1)
# tiny exact (Q = 2, n = 8)
set.seed(7); n <- 8; z <- c(1,1,1,1,2,2,2,2); A <- matrix(0, n, n); z0m <- matrix(c(.05,.9,.9,.05), 2); mm <- matrix(c(4,0,0,-4), 2)
for (i in 1:(n-1)) for (j in (i+1):n) A[i,j] <- ifelse(runif(1) < z0m[z[i],z[j]], 0, rnorm(1, mm[z[i],z[j]], 1)); A <- A + t(A)
wr(A, "zig_tiny", 0)
parts <- as.matrix(expand.grid(rep(list(1:2), n))); parts <- rbind(parts)   # all 2^8
ml <- function(par) {
  z0 <- plogis(par[1:3]); mu <- par[4:6]; s <- exp(par[7]); al <- plogis(par[8]); tot <- numeric(nrow(parts))
  for (r in 1:nrow(parts)) { zz <- parts[r,]; v <- sum(log(ifelse(zz == 1, al, 1 - al)))
    for (i in 1:(n-1)) for (j in (i+1):n) { k <- zz[i] + zz[j] - 1; y <- A[i,j]
      v <- v + ifelse(y == 0, log(z0[k]), log(1 - z0[k]) + dnorm(y, mu[k], s, log = TRUE)) }
    tot[r] <- v }
  m <- max(tot); m + log(sum(exp(tot - m))) }
o <- optim(c(-2, 0, -2, 4, 0, -4, 0, 0), function(p) -ml(p), method = "BFGS", control = list(maxit = 500))
write.csv(data.frame(ll = -o$value), sprintf("%s/zig_tiny_exact.csv", out), row.names = FALSE); cat("zig tiny exact", -o$value, "\n")
# ---- two-mode zero-inflated Poisson
set.seed(51); n1 <- 40; n2 <- 50; zr <- sample(rep(1:2, length.out = n1)); zc <- sample(rep(1:2, length.out = n2))
Z0 <- matrix(c(.1,.7,.75,.15), 2); L <- matrix(c(5,2,2.5,4), 2); A <- matrix(0, n1, n2)
for (i in 1:n1) for (j in 1:n2) A[i,j] <- ifelse(runif(1) < Z0[zr[i],zc[j]], 0, rpois(1, L[zr[i],zc[j]]))
wr(A, "zipb", 2); write.csv(data.frame(block = zr), sprintf("%s/zipb_truthrow.csv", out), row.names = FALSE); write.csv(data.frame(block = zc), sprintf("%s/zipb_truthcol.csv", out), row.names = FALSE)
zipll <- function(par, y) { z0 <- plogis(par[1]); lam <- exp(par[2]); sum(ifelse(y == 0, log(z0 + (1 - z0) * exp(-lam)), log(1 - z0) + dpois(y, lam, log = TRUE))) }
zipfit <- function(y) { o <- optim(c(-1, log(mean(y[y > 0]) + 0.1)), function(p) -zipll(p, y), method = "BFGS"); c(plogis(o$par[1]), exp(o$par[2])) }
res <- data.frame(); for (q in 1:2) for (l in 1:2) { f <- zipfit(A[outer(zr == q, zc == l, "&")]); res <- rbind(res, data.frame(q = q, l = l, z0 = f[1], lam = f[2])) }
write.csv(res, sprintf("%s/zipb_pairml.csv", out), row.names = FALSE)
f <- zipfit(as.vector(A)); write.csv(data.frame(z0 = f[1], lam = f[2], ll = zipll(c(qlogis(f[1]), log(f[2])), as.vector(A))), sprintf("%s/zipb_oneblock.csv", out), row.names = FALSE)
# ---- two-mode degree-corrected Poisson with covariate: glm with row and column effects
set.seed(52); n1 <- 40; n2 <- 50; zr <- sample(rep(1:2, length.out = n1)); zc <- sample(rep(1:2, length.out = n2))
tr <- exp(rnorm(n1, 0, .5)); tc <- exp(rnorm(n2, 0, .5)); P <- matrix(c(1.4,.3,.3,1.1), 2); X <- matrix(rnorm(n1 * n2), n1, n2); beta <- 0.35
A <- matrix(rpois(n1 * n2, outer(tr, tc) * P[cbind(rep(zr, n2), rep(zc, each = n1))] * exp(beta * X)), n1, n2)
wr(A, "dccb", 2); write.table(X, sprintf("%s/dccb_cov1.csv", out), sep = ",", row.names = FALSE, col.names = FALSE)
write.csv(data.frame(block = zr), sprintf("%s/dccb_truthrow.csv", out), row.names = FALSE); write.csv(data.frame(block = zc), sprintf("%s/dccb_truthcol.csv", out), row.names = FALSE)
D <- cbind(model.matrix(~ 0 + factor(rep(1:n1, n2), levels = 1:n1)), model.matrix(~ 0 + factor(rep(1:n2, each = n1), levels = 1:n2))[, -1])
g <- glm.fit(cbind(D, as.vector(X)), as.vector(A), family = poisson(), control = list(epsilon = 1e-12, maxit = 200))
write.csv(data.frame(beta = g$coefficients[length(g$coefficients)], ll = sum(dpois(as.vector(A), g$fitted.values, log = TRUE))), sprintf("%s/dccb_glm.csv", out), row.names = FALSE)
cat("dccb glm beta", g$coefficients[length(g$coefficients)], "\n")
