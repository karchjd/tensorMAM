# mam() and mam_dr(): non-sparse estimation.

check_mam_fit <- function(fit, dat, K = 6) {
  expect_equal(dim(fit$Dnew), c(dat$q, dat$p * K))
  expect_true(all(is.finite(fit$Dnew)))
  expect_length(fit$mu, dat$q)
  expect_true(all(is.finite(fit$rss)))
}

test_that("README example 1 (mam) runs", {
  dat <- make_mam_data()
  expect_no_error(fit <- mam(dat$Y, dat$X))
  check_mam_fit(fit, dat)
  expect_no_error(TransferModalUnfoldings(fit$Dnew, 3, 2, dat$p, fit$K, dat$q))
})

test_that("mam accepts ranks, K, degr, intercept = FALSE and SABC", {
  dat <- make_mam_data()
  expect_no_error(fit <- mam(dat$Y, dat$X, r1 = 3, r2 = 3, r3 = 2))
  check_mam_fit(fit, dat)

  expect_no_error(fit <- mam(dat$Y, dat$X, K = 8, degr = 2))
  check_mam_fit(fit, dat, K = 8)

  expect_no_error(fit <- mam(dat$Y, dat$X, intercept = FALSE))
  expect_equal(fit$mu, rep(0, dat$q))

  r1 <- r2 <- r3 <- 2
  SABC <- list(
    A = rbind(diag(r1), matrix(0, dat$p - r1, r1)),
    B = rbind(diag(r2), matrix(0, 6 - r2, r2)),
    C = rbind(diag(r3), matrix(0, dat$q - r3, r3)),
    S = matrix(rnorm(r1 * r2 * r3), r3, r1 * r2)
  )
  expect_no_error(fit <- mam(dat$Y, dat$X, SABC = SABC))
  check_mam_fit(fit, dat)
})

test_that("mam rejects degr >= K", {
  dat <- make_mam_data()
  expect_error(mam(dat$Y, dat$X, K = 3, degr = 3), "K must be larger")
})

test_that("README example 2 (mam_dr) runs", {
  dat <- make_mam_data()
  expect_no_error(fit <- mam_dr(dat$Y, dat$X))
  check_mam_fit(fit, dat)
})

test_that("mam_dr returns rk_opt = (r1, r2, r3, K) as documented", {
  dat <- make_mam_data()
  fit <- mam_dr(dat$Y, dat$X, r1_index = 1:2, r2_index = 1:2, r3_index = 1:2)
  expect_length(fit$rk_opt, 4)
})

for (crit in criteria_all) {
  test_that(paste0("mam_dr runs with criteria = ", crit), {
    dat <- make_mam_data()
    expect_no_error(
      fit <- mam_dr(dat$Y, dat$X, criteria = crit, ncv = 3,
                    r1_index = 1:3, r2_index = 1:3, r3_index = 1:3)
    )
    check_mam_fit(fit, dat)
  })
}

test_that("mam_dr accepts intercept = FALSE and rejects too-large rank grids", {
  dat <- make_mam_data()
  expect_no_error(fit <- mam_dr(dat$Y, dat$X, intercept = FALSE,
                                r1_index = 1:2, r2_index = 1:2, r3_index = 1:2))
  expect_equal(as.vector(fit$mu), rep(0, dat$q))

  SABC <- list(A = diag(dat$p)[, 1:2], B = diag(6)[, 1:2],
               C = diag(dat$q)[, 1:2], S = matrix(1, 2, 4))
  expect_error(mam_dr(dat$Y, dat$X, r1_index = 1:3, r2_index = 1:2,
                      r3_index = 1:2, SABC = SABC), "maximum number")
})
