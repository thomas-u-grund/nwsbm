# Reference for model(zipoisson) (no R package has the zero-inflated Poisson block model): simulated networks, the block-pair maximum likelihood estimates at the planted
# partition (optim, independent of the plugin), the one-block ML estimate, and for a tiny network the exact maximum of the marginal likelihood over all 2^n partitions.
args <- commandArgs(TRUE); out <- ifelse(length(args) > 0, args[1], "dev/ref")
zipll <- function(par, y) { z0 <- plogis(par[1]); lam <- exp(par[2]); sum(ifelse(y == 0, log(z0 + (1 - z0) * exp(-lam)), log(1 - z0) + dpois(y, lam, log = TRUE))) }
zipfit <- function(y) { if (length(y) == 0) return(c(NA, NA)); o <- optim(c(-1, log(mean(y[y > 0], na.rm = TRUE) + 0.1)), function(p) -zipll(p, y), method = "BFGS"); c(plogis(o$par[1]), exp(o$par[2])) }
sim <- function(name, n, Q, dir, seed, z0m, lam) {
  set.seed(seed); z <- sort(rep(1:Q, length.out = n)); z <- sample(z)
  A <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) if (i != j && (dir || i < j)) { q <- z[i]; l <- z[j]; A[i,j] <- ifelse(runif(1) < z0m[q,l], 0, rpois(1, lam[q,l])) }
  if (!dir) A <- A + t(A)
  w <- which(A > 0, arr.ind = TRUE); if (!dir) w <- w[w[,1] < w[,2], , drop = FALSE]
  write.csv(data.frame(from = w[,1], to = w[,2], value = A[w]), sprintf("%s/%s_edges.csv", out, name), row.names = FALSE)
  file.create(sprintf("%s/%s_missing.csv", out, name))
  write.csv(data.frame(block = z), sprintf("%s/%s_truth.csv", out, name), row.names = FALSE)
  # ML per block pair at the planted partition and one-block ML
  rows <- data.frame()
  for (q in 1:Q) for (l in 1:Q) { if (!dir && l < q) next
    idx <- which(outer(z == q, z == l, "&") & row(A) != col(A) & (dir | row(A) < col(A)), arr.ind = TRUE)
    f <- zipfit(A[idx]); rows <- rbind(rows, data.frame(q = q, l = l, z0 = f[1], lam = f[2], n = nrow(idx))) }
  write.csv(rows, sprintf("%s/%s_pairml.csv", out, name), row.names = FALSE)
  idx <- which(row(A) != col(A) & (dir | row(A) < col(A)), arr.ind = TRUE); f <- zipfit(A[idx])
  write.csv(data.frame(z0 = f[1], lam = f[2], ll = zipll(c(qlogis(f[1]), log(f[2])), A[idx])), sprintf("%s/%s_oneblock.csv", out, name), row.names = FALSE)
}
Z0 <- matrix(c(.15,.7,.7, .7,.1,.6, .7,.6,.2), 3); L <- matrix(c(4,2,2, 2,5,2, 2,2,3.5), 3)
sim("zip_u", 90, 3, FALSE, 21, Z0, L)
Z0d <- matrix(c(.1,.75,.7,.15), 2); Ld <- matrix(c(4,2,2.5,5), 2)
sim("zip_d", 70, 2, TRUE, 22, Z0d, Ld)
# tiny network: exact maximum marginal likelihood over (z0, lam) per block pair, Q = 2, all 2^n partitions
set.seed(5); n <- 8; z <- c(1,1,1,1,2,2,2,2); A <- matrix(0, n, n)
z0m <- matrix(c(.05,.9,.9,.05), 2); lm <- matrix(c(6,1,1,6), 2)
for (i in 1:(n-1)) for (j in (i+1):n) A[i,j] <- ifelse(runif(1) < z0m[z[i],z[j]], 0, rpois(1, lm[z[i],z[j]]))
A <- A + t(A); w <- which(A > 0, arr.ind = TRUE); w <- w[w[,1] < w[,2], , drop = FALSE]
write.csv(data.frame(from = w[,1], to = w[,2], value = A[w]), sprintf("%s/zip_tiny_edges.csv", out), row.names = FALSE); file.create(sprintf("%s/zip_tiny_missing.csv", out))
parts <- as.matrix(expand.grid(rep(list(1:2), n))); parts <- parts[parts[,1] == 1, , drop = FALSE]   # label switching: first node in block 1 (alpha symmetric below)
ml <- function(par) {
  z0 <- plogis(par[1:3]); lam <- exp(par[4:6]); al <- plogis(par[7])
  cell <- function(q, l) { k <- q + l - 1 }   # 1: (1,1), 2: (1,2), 3: (2,2)
  lt <- 0; tot <- numeric(nrow(parts))
  for (r in 1:nrow(parts)) { zz <- parts[r,]; s <- sum(log(ifelse(zz == 1, al, 1 - al)))
    for (i in 1:(n-1)) for (j in (i+1):n) { k <- zz[i] + zz[j] - 1; y <- A[i,j]
      s <- s + ifelse(y == 0, log(z0[k] + (1 - z0[k]) * exp(-lam[k])), log(1 - z0[k]) + dpois(y, lam[k], log = TRUE)) }
    tot[r] <- s }
  # parts only has first node in block 1: add the mirrored partitions (relabel) so that the sum covers all 2^n
  m <- max(tot); mm <- m + log(sum(exp(tot - m)))
  tot2 <- numeric(nrow(parts))
  for (r in 1:nrow(parts)) { zz <- 3 - parts[r,]; s <- sum(log(ifelse(zz == 1, al, 1 - al)))
    for (i in 1:(n-1)) for (j in (i+1):n) { k <- zz[i] + zz[j] - 1; y <- A[i,j]
      s <- s + ifelse(y == 0, log(z0[k] + (1 - z0[k]) * exp(-lam[k])), log(1 - z0[k]) + dpois(y, lam[k], log = TRUE)) }
    tot2[r] <- s }
  all <- c(tot, tot2); m <- max(all); m + log(sum(exp(all - m)))
}
o <- optim(c(-2, 2, -2, 1.7, 0, 1.7, 0), function(p) -ml(p), method = "BFGS", control = list(maxit = 500))
write.csv(data.frame(ll = -o$value), sprintf("%s/zip_tiny_exact.csv", out), row.names = FALSE)
cat("tiny exact max marginal loglik", -o$value, "\n")
