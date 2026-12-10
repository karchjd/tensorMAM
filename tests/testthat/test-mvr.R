# mvrcolwise() and mvrblockwise(): penalized multivariate linear regression,
# run over the full grid of criteria x penalty x isPenColumn.

check_mvr_fit <- function(fit, dat) {
  expect_equal(dim(fit$Bhat), c(dat$p, dat$q))
  expect_true(all(is.finite(fit$Bhat)))
  expect_length(fit$muhat, dat$q)
}

test_that("README example 3 (mvrblockwise) runs and finds the active set", {
  dat <- make_mvr_data()
  expect_no_error(fit <- mvrblockwise(dat$Y, dat$X))
  check_mvr_fit(fit, dat)
  expect_equal(which(rowSums(fit$Bhat^2) > 0), 1:dat$s)
})

test_that("README example 4 (mvrcolwise) runs and finds the active set", {
  dat <- make_mvr_data()
  expect_no_error(fit <- mvrcolwise(dat$Y, dat$X))
  check_mvr_fit(fit, dat)
  expect_equal(which(rowSums(fit$Bhat^2) > 0), 1:dat$s)
})

for (crit in criteria_all) for (pen in penalties_all) for (col in c(TRUE, FALSE)) {
  label <- sprintf("criteria = %s, penalty = %s, isPenColumn = %s", crit, pen, col)

  test_that(paste("mvrcolwise runs with", label), {
    dat <- make_mvr_data()
    expect_no_error(
      fit <- mvrcolwise(dat$Y, dat$X, criteria = crit, ncv = 3, penalty = pen,
                        isPenColumn = col, nlam = 10, gamma_pen = 3)
    )
    check_mvr_fit(fit, dat)
  })

  test_that(paste("mvrblockwise (grouped) runs with", label), {
    dat <- make_mvr_data()
    group <- rep(1:(dat$p / 2), each = 2)
    expect_no_error(
      fit <- mvrblockwise(dat$Y, dat$X, criteria = crit, ncv = 3, penalty = pen,
                          isPenColumn = col, group = group, nlam = 10, gamma_pen = 3)
    )
    check_mvr_fit(fit, dat)
  })
}

test_that("mvrcolwise accepts covariates Z, a lambda vector and intercept = FALSE", {
  dat <- make_mvr_data()
  Z <- matrix(rnorm(dat$n * 2), dat$n, 2)
  expect_no_error(fit <- mvrcolwise(dat$Y, dat$X, Z = Z, nlam = 10))
  check_mvr_fit(fit, dat)
  expect_equal(dim(fit$Chat), c(2, dat$q))

  lam <- exp(seq(log(1), log(0.01), length.out = 8))
  expect_no_error(fit <- mvrcolwise(dat$Y, dat$X, lambda = lam))
  check_mvr_fit(fit, dat)

  expect_no_error(fit <- mvrcolwise(dat$Y, dat$X, intercept = FALSE, nlam = 10))
  expect_equal(as.vector(fit$muhat), rep(0, dat$q))
})

test_that("mvrblockwise accepts covariates Z, unordered groups, lambda and intercept = FALSE", {
  dat <- make_mvr_data()
  Z <- matrix(rnorm(dat$n * 2), dat$n, 2)
  group <- rep(1:(dat$p / 2), each = 2)
  expect_no_error(fit <- mvrblockwise(dat$Y, dat$X, Z = Z, group = group, nlam = 10))
  check_mvr_fit(fit, dat)
  expect_equal(dim(fit$Chat), c(2, dat$q))

  # groups interleaved rather than contiguous
  group2 <- rep(1:(dat$p / 2), times = 2)
  expect_no_error(fit <- mvrblockwise(dat$Y, dat$X, group = group2, nlam = 10))
  check_mvr_fit(fit, dat)

  lam <- exp(seq(log(1), log(0.01), length.out = 8))
  expect_no_error(fit <- mvrblockwise(dat$Y, dat$X, group = group, lambda = lam))
  check_mvr_fit(fit, dat)

  expect_no_error(fit <- mvrblockwise(dat$Y, dat$X, group = group, intercept = FALSE, nlam = 10))
  expect_equal(as.vector(fit$muhat), rep(0, dat$q))
})

test_that("mvrcolwise and mvrblockwise validate gamma_pen for MCP", {
  dat <- make_mvr_data()
  expect_error(mvrcolwise(dat$Y, dat$X, penalty = "MCP", gamma_pen = 1), "gamma must be greater than 1")
  expect_error(mvrblockwise(dat$Y, dat$X, penalty = "MCP", gamma_pen = 1,
                            group = rep(1:10, each = 2)), "gamma must be greater than 1")
})
