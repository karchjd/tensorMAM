# mam_sparse() and mam_sparse_dr(): sparse estimation, run over the full grid
# of criteria x penalty x isPenColumn.

check_sparse_fit <- function(fit, dat, K = 6) {
  expect_equal(dim(fit$Dnew), c(dat$q, dat$p * K))
  expect_true(all(is.finite(fit$Dnew)))
  expect_length(fit$mu, dat$q)
}

for (crit in criteria_all) for (pen in penalties_all) for (col in c(TRUE, FALSE)) {
  label <- sprintf("criteria = %s, penalty = %s, isPenColumn = %s", crit, pen, col)

  test_that(paste("mam_sparse runs with", label), {
    dat <- make_mam_data()
    expect_no_error(
      fit <- mam_sparse(dat$Y, dat$X, criteria = crit, ncv = 3, penalty = pen,
                        isPenColumn = col, nlam = 10, gamma = 3)
    )
    check_sparse_fit(fit, dat)
  })

  test_that(paste("mam_sparse_dr runs with", label), {
    dat <- make_mam_data()
    expect_no_error(
      fit <- mam_sparse_dr(dat$Y, dat$X, criteria = crit, ncv = 3, penalty = pen,
                           isPenColumn = col, nlam = 10, gamma = 3,
                           r1_index = 1:2, r2_index = 1:2, r3_index = 1:2)
    )
    check_sparse_fit(fit, dat)
  })
}

test_that("mam_sparse runs with defaults", {
  dat <- make_mam_data()
  expect_no_error(fit <- mam_sparse(dat$Y, dat$X))
  check_sparse_fit(fit, dat)
  expect_length(fit$activeX, dat$p)
})

test_that("mam_sparse_dr runs with defaults", {
  dat <- make_mam_data()
  expect_no_error(fit <- mam_sparse_dr(dat$Y, dat$X))
  check_sparse_fit(fit, dat)
})

test_that("mam_sparse_dr returns rk_opt = (r1, r2, r3, K) as documented", {
  dat <- make_mam_data()
  fit <- mam_sparse_dr(dat$Y, dat$X, nlam = 10,
                       r1_index = 1:2, r2_index = 1:2, r3_index = 1:2)
  expect_length(fit$rk_opt, 4)
})

test_that("mam_sparse accepts a user-supplied lambda and intercept = FALSE", {
  dat <- make_mam_data()
  lam <- exp(seq(log(1), log(0.01), length.out = 5))
  expect_no_error(fit <- mam_sparse(dat$Y, dat$X, lambda = lam, intercept = FALSE))
  expect_equal(fit$lambda, lam)
  expect_equal(as.vector(fit$mu), rep(0, dat$q))
})

test_that("mam_sparse_dr accepts a user-supplied lambda", {
  dat <- make_mam_data()
  lam <- exp(seq(log(1), log(0.01), length.out = 5))
  expect_no_error(
    fit <- mam_sparse_dr(dat$Y, dat$X, lambda = lam,
                         r1_index = 1:2, r2_index = 1:2, r3_index = 1:2)
  )
  check_sparse_fit(fit, dat)
})

for (init in penalties_all) {
  test_that(paste("mam_sparse runs with initMethod =", init), {
    dat <- make_mam_data()
    expect_no_error(fit <- mam_sparse(dat$Y, dat$X, initMethod = init, nlam = 10))
    expect_length(fit$activeX, dat$p)
  })

  test_that(paste("mam_sparse_dr runs with initMethod =", init), {
    dat <- make_mam_data()
    expect_no_error(
      fit <- mam_sparse_dr(dat$Y, dat$X, initMethod = init, nlam = 10,
                           r1_index = 1:2, r2_index = 1:2, r3_index = 1:2)
    )
    expect_length(fit$activeX, dat$p)
  })
}

test_that("mam_sparse validates gamma for MCP", {
  dat <- make_mam_data()
  expect_error(mam_sparse(dat$Y, dat$X, penalty = "MCP", gamma = 1), "gamma must be greater than 1")
})
