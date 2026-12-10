# plotfuns(): needs fit$s0, fit$X0 (and fit$D2 for true.curve = TRUE) set by
# the user, as in the man-page example.

prepare_plot_fit <- function() {
  dat <- make_mam_data()
  fit <- mam(dat$Y, dat$X)
  fit$D2 <- dat$D2
  fit$s0 <- dat$s
  fit$X0 <- matrix(runif(100 * dat$p), 100, dat$p)
  fit
}

for (tc in c(FALSE, TRUE)) {
  test_that(paste("plotfuns runs with true.curve =", tc), {
    fit <- prepare_plot_fit()
    pdf(NULL)
    res <- tryCatch(plotfuns(fit, c(1, 1), true.curve = tc), error = identity)
    dev.off()
    expect_false(inherits(res, "error"), info = if (inherits(res, "error")) conditionMessage(res) else "")
  })
}

test_that("plotfuns works for a function index other than (1, 1)", {
  fit <- prepare_plot_fit()
  pdf(NULL)
  res <- tryCatch(plotfuns(fit, c(2, 3), true.curve = TRUE), error = identity)
  dev.off()
  expect_false(inherits(res, "error"), info = if (inherits(res, "error")) conditionMessage(res) else "")
})
