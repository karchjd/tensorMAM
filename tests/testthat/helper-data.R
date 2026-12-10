# Small simulated data sets shared by the tests. Kept small so the whole
# option grid runs in reasonable time.

# Additive-model data for mam(), mam_dr(), mam_sparse(), mam_sparse_dr().
# The first s of the p predictors are active.
make_mam_data <- function(n = 100, q = 4, p = 6, s = 3, seed = 1) {
  set.seed(seed)
  D2 <- matrix(runif(2 * s * q, 0.7, 1), 2, s * q)
  dat <- generateData(n, q, p, s, D2)
  dat$D2 <- D2
  dat$n <- n; dat$q <- q; dat$p <- p; dat$s <- s
  dat
}

# Linear multivariate-regression data for mvrcolwise(), mvrblockwise().
# The first s of the p predictors are active.
make_mvr_data <- function(n = 100, q = 4, p = 20, s = 3, seed = 1) {
  set.seed(seed)
  B <- matrix(runif(q * s, 2, 3), s)
  X <- matrix(rnorm(n * p), n, p)
  Y <- X[, 1:s] %*% B + matrix(rnorm(n * q), n)
  list(Y = Y, X = X, B = B, n = n, q = q, p = p, s = s)
}

criteria_all <- c("BIC", "AIC", "GCV", "EBIC", "CV")
penalties_all <- c("LASSO", "MCP", "SCAD")
