# tensorMAM test report

**Date:** 2026-12-09
**Result:** 161 tests: 129 passed, 32 failed (about 36 s)

The failures come from five bugs in the package code; none are problems in the tests. A sixth bug returns wrong results without raising an error, so the suite does not catch it. All six are described below.

## Environment

|                  |                    |
| ---------------- | ------------------ |
| R                | 4.6.1 (2026-06-24) |
| Platform         | macOS 15.6, arm64  |
| Rcpp / RcppEigen | 1.1.2 / 0.5.0.1.1  |
| testthat         | 3.3.2              |

These results assume the fix to `R/RcppExports.R` and `src/RcppExports.cpp`, which renames the `_tensorMam_` prefix to `_tensorMAM_`. Without it, R never registers the compiled routines because their prefix does not match the package name, and every function that calls C++ code fails with `object '_tensorMam_…' not found`.

## How to run

```r
# from the package root, with the package installed
testthat::test_local()
```

or `R CMD check`, which runs `tests/testthat.R`.

## Failures

| File                | Failed |
| ------------------- | ------ |
| `test-mam.R`        | 1      |
| `test-mam_sparse.R` | 22     |
| `test-mvr.R`        | 6      |
| `test-plotfuns.R`   | 3      |

### 1. `mam_sparse`: criteria AIC, GCV and EBIC are not handled (18 tests)

`R/mam_sparse.R` has branches only for `criteria == "BIC"` (line 67) and `criteria == "CV"` (lines 118, 156). Any other value skips both, so the function fails later with:

```
object 'Dnew' not found
```

The `switch()` inside the BIC branch already computes AIC, GCV and EBIC, so the BIC branch should probably run whenever `criteria != "CV"`. That is how `mam_sparse_dr` already works.

### 2. `mam_sparse`: undefined variable `method` (3 tests)

When `criteria = "BIC"` and `isPenColumn = FALSE`, line 91 calls `switch (method, …)`, but `method` is never defined:

```
object 'method' not found
```

It should be `switch (criteria, …)`, as in the `isPenColumn = TRUE` branch.

### 3. `mvrcolwise`: `criteria = "CV"` always fails (6 tests)

Both branches of the refit after cross-validation in `R/mvrcolwise_cv.R` are broken:

- **`isPenColumn = TRUE`:** line 85 sets `nlam` to `length(lambda_opt)`, which is 1, and refits with only `lambda_opt`. Line 87 then reads `fit_opt$df[, selected]`, where `selected` is a position in the full lambda list, and fails with `subscript out of bounds`. `mvrblockwise_cv` refits over the full `lambda` instead and works.
- **`isPenColumn = FALSE`:** line 100 passes `lambda1`, which is never defined.

### 4. `plotfuns`: `s0` is used before it is set (3 tests)

`R/assig.R` line 112 computes `j0 = s0*(qj-1) + qj1`, but line 117 only sets `s0 = fit$s0`. Unless a global `s0` exists, the call fails with `object 's0' not found`. The man-page example works only because it creates a global `s0`. Moving line 112 below line 117 fixes it.

### 5. `mam_dr` / `mam_sparse_dr`: `rk_opt` does not match the documentation (2 tests)

`man/mam_dr.Rd` and `man/mam_sparse_dr.Rd` say `rk_opt` has length 4: (r1, r2, r3, K). `mam_bic.R:44`, `mam_cv.R:49`, `mam_sparse_bic.R:81` and `mam_sparse_cv.R:76` return only `c(r1_opt, r2_opt, r3_opt)`. `mam_sparse` itself does return `K`. Either the code or the documentation needs to change.

## Bug that returns wrong results without an error

### 6. `mvrcolwise_cv` / `mvrblockwise_cv`: `isPenColumn = FALSE` reads the last fold's fit

After choosing a lambda for each response, both functions refit on all the data into `fit_opt`, but then read the coefficients from `fit`, which is the model fitted to the last cross-validation fold:

- `R/mvrblockwise_cv.R` lines 105–106
- `R/mvrcolwise_cv.R` lines 103–104

```r
Bhat[,j] = fit$betapath[...]   # should be fit_opt$betapath
Chat[,j] = fit$Cpath[...]      # should be fit_opt$Cpath
```

As a result, `mvrblockwise(..., criteria = "CV", isPenColumn = FALSE)` runs without error and passes its tests, but its `Bhat` and `Chat` come from a model fitted on only part of the data. In `mvrcolwise` this is hidden by bug 3.
