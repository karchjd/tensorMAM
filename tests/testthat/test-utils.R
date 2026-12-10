# Helper and low-level functions: generateData, TransferModalUnfoldings,
# assig, bsbasefun, bsbasefun1, trans, truefuns, EstimationD3.

test_that("generateData runs with defaults and returns correct shapes", {
  dat <- make_mam_data(n = 50, q = 3, p = 5, s = 2)
  expect_equal(dim(dat$Y), c(50, 3))
  expect_equal(dim(dat$X), c(50, 5))
  expect_equal(dim(dat$f0), c(50, 2 * 3))
  expect_true(all(is.finite(dat$Y)))
})

test_that("generateData accepts sigma2, seed_id and indexF", {
  q <- 3; p <- 6; s <- 2
  D2 <- matrix(runif(2 * s * q, 0.7, 1), 2, s * q)
  indexF <- matrix(c(1, 2, 2, 3, 3, 4), nrow = q, byrow = TRUE)
  expect_no_error(d1 <- generateData(40, q, p, s, D2, sigma2 = 0.5, seed_id = 7))
  expect_no_error(d2 <- generateData(40, q, p, s, D2, indexF = indexF))
  expect_equal(dim(d2$Y), c(40, q))
  # same seed -> identical data
  expect_identical(d1, generateData(40, q, p, s, D2, sigma2 = 0.5, seed_id = 7))
})

test_that("generateData validates its input", {
  D2 <- matrix(1, 2, 4)
  expect_error(generateData(1, 2, 2, 2, D2), "n must be")
  expect_error(generateData(10, 0, 2, 2, D2), "q must be")
  expect_error(generateData(10, 2, 0, 2, D2), "p must be")
  expect_error(generateData(10, 2, 2, 0, D2), "s must be")
  expect_error(generateData(10, 2, 2, 2, matrix(1, 1, 4)), "D2 should be")
  expect_warning(generateData(10, 2, 2, 2, D2, sigma2 = -1), "sigma2")
})

test_that("TransferModalUnfoldings man-page example runs", {
  D1 <- matrix(1:24, nrow = 4)
  expect_no_error(D2 <- TransferModalUnfoldings(D1, 1, 2, 4, 3, 2))
  expect_equal(dim(D2), c(3, 8))
})

test_that("TransferModalUnfoldings round-trips between every pair of modes", {
  r <- c(2, 3, 4)
  set.seed(1)
  arr <- array(rnorm(prod(r)), r)
  unfold <- list(
    matrix(arr, r[1]),
    matrix(aperm(arr, c(2, 1, 3)), r[2]),
    matrix(aperm(arr, c(3, 1, 2)), r[3])
  )
  for (d1 in 1:3) for (d2 in 1:3) {
    if (d1 == d2) next
    out <- TransferModalUnfoldings(unfold[[d1]], d1, d2, r[1], r[2], r[3])
    expect_equal(out, unfold[[d2]], info = paste("mode", d1, "->", d2))
    back <- TransferModalUnfoldings(out, d2, d1, r[1], r[2], r[3])
    expect_equal(back, unfold[[d1]], info = paste("round trip", d1, "<->", d2))
  }
})

test_that("assig enumerates all index combinations", {
  out <- assig(c(2, 3))
  expect_equal(dim(out), c(2, 6))
  expect_equal(unname(out[, 1]), c(1, 1))
  expect_equal(unname(out[, 6]), c(2, 3))
})

test_that("bsbasefun and bsbasefun1 return centred basis matrices", {
  set.seed(1)
  X <- matrix(runif(60 * 4), 60, 4)
  K <- 6
  expect_no_error(Z <- bsbasefun(X, K, 3))
  expect_equal(dim(Z), c(60, 4 * K))
  expect_equal(unname(colMeans(Z)), rep(0, 4 * K), tolerance = 1e-10)
  expect_no_error(Z1 <- bsbasefun1(X, K, 3))
  expect_equal(dim(Z1), c(60, 4 * K))
  expect_equal(unname(colMeans(Z1)), rep(0, 4 * K), tolerance = 1e-10)
})

test_that("trans returns one column per estimated function", {
  dat <- make_mam_data()
  fit <- mam(dat$Y, dat$X)
  expect_no_error(fh <- trans(dat$X, fit$Dnew, dat$p, dat$q, fit$K, fit$degr, dat$s))
  expect_equal(dim(fh), c(dat$n, dat$q * dat$s))
  expect_true(all(is.finite(fh)))
})

test_that("truefuns runs", {
  q <- 3; p <- 5; s <- 2
  D2 <- matrix(runif(2 * s * q), 2, s * q)
  expect_no_error(tf <- truefuns(30, q, p, s, D2, 1))
  expect_equal(dim(tf$X), c(30, p))
  expect_equal(dim(tf$f0), c(30, s * q))
})

test_that("EstimationD3 gives the least-squares fit", {
  set.seed(1)
  n <- 80; q <- 3; pk <- 10
  Z <- matrix(rnorm(n * pk), n, pk)
  D <- matrix(rnorm(q * pk), q, pk)
  Y <- Z %*% t(D) + 0.01 * matrix(rnorm(n * q), n)
  expect_no_error(fit <- EstimationD3(Y, Z))
  expect_equal(dim(fit$Dnew), c(q, pk))
  expect_equal(fit$Dnew, t(qr.solve(Z, Y)), tolerance = 1e-6)
})
