# cv_mode = "plain" (the default) reuses the tuning cross-validation scores;
# cv_mode = "nested" reruns tuning within each outer fold. Full-sample
# coefficients agree between modes; scores and predictions need not.

cv_fixture <- function(n = 60, p = 12, q = 2) {
  X <- sim_geno(n, p, 531)
  Y <- sim_expr(X, q, 532)
  list(X = X, Y = Y, folds = rep_len(1:3, n))
}
pred_mat <- function(m) sapply(m$transcripts, function(t) as.numeric(t$predicted))

test_that("plain is the default and nested is explicit, coefficients agree", {
  d <- cv_fixture()
  fit_sgl <- function(...) multivariate_sgl(
    d$X, d$Y, nlambda = 5, seed = 1, folds = d$folds, ...)
  plain <- fit_sgl()
  expect_equal(plain$cv_mode, "plain")
  expect_false(isTRUE(plain$nested_cv))
  explicit <- fit_sgl(cv_mode = "plain")
  expect_identical(pred_mat(explicit), pred_mat(plain))
  nested <- fit_sgl(cv_mode = "nested")
  expect_equal(nested$cv_mode, "nested")
  expect_true(isTRUE(nested$nested_cv))
  expect_identical(nested$coef, plain$coef)
  expect_false(identical(pred_mat(nested), pred_mat(plain)))
})

test_that("plain equals the internal .unnested reference; the guard still wins", {
  d <- cv_fixture()
  plain <- multivariate_sgl(d$X, d$Y, nlambda = 5, seed = 1, folds = d$folds,
                            cv_mode = "plain")
  ref <- .unnested(multivariate_sgl(d$X, d$Y, nlambda = 5, seed = 1,
                                    folds = d$folds))
  expect_identical(pred_mat(ref), pred_mat(plain))
  expect_identical(ref$coef, plain$coef)
  # Requesting nested inside .unnested() (a fold refit) scores plain.
  guarded <- .unnested(multivariate_sgl(d$X, d$Y, nlambda = 5, seed = 1,
                                        folds = d$folds, cv_mode = "nested"))
  expect_identical(pred_mat(guarded), pred_mat(plain))
  expect_equal(guarded$cv_mode, "plain")
})

test_that("nested still works after a forced refit error (guard restored)", {
  d <- cv_fixture()
  bad <- function(X, Y, folds, seed) stop("refit failed")
  train <- lapply(1:3, function(k) which(d$folds != k))
  expect_error(.nested_cv_pred(d$X, d$Y, train, bad, 1), "refit failed")
  expect_true(.nesting_on())
  m <- multivariate_sgl(d$X, d$Y, nlambda = 5, seed = 1, folds = d$folds,
                        cv_mode = "nested")
  expect_true(isTRUE(m$nested_cv))
})

test_that("invalid and unsupported cv_mode combinations are rejected", {
  d <- cv_fixture()
  expect_error(multivariate_sgl(d$X, d$Y, seed = 1, cv_mode = "bogus"),
               "plain.*nested|should be one of")
  expect_error(univariate_elasticnet(d$X, d$Y, Omega = NULL, family = "poisson",
                                     verbose = FALSE, seed = 1,
                                     cv_mode = "nested"),
               "not supported")
  expect_error(compute_isotwas(d$X, d$Y, Y.rep = d$Y, R = 1,
                               id = seq_len(nrow(d$Y)), omega_est = "mean",
                               omega_nlambda = 2, method = "univariate",
                               run_all = FALSE, univariate_methods = "enet",
                               family = "poisson", verbose = FALSE, seed = 1,
                               cv_mode = "nested"),
               "not supported")
})

test_that("compute_isotwas propagates cv_mode, records it, and keeps coefficients", {
  skip_if_not_installed("huge")
  d <- cv_fixture()
  run <- function(...) compute_isotwas(
    d$X, d$Y, Y.rep = d$Y, R = 1, id = seq_len(nrow(d$Y)),
    omega_est = "mean", omega_nlambda = 2,
    method = c("univariate", "sgl"), run_all = FALSE,
    univariate_methods = "enet", sgl_nlambda = 5,
    verbose = FALSE, seed = 1, folds = d$folds, return_all = TRUE, ...)
  plain <- run()
  expect_equal(plain$cv_mode, "plain")
  expect_equal(plain$cv_mode_requested, "plain")
  expect_false(plain$nested_cv)
  expect_equal(plain$best_models$cv_mode, "plain")
  nested <- run(cv_mode = "nested")
  expect_equal(nested$cv_mode, "nested")
  expect_equal(nested$cv_mode_requested, "nested")
  expect_true(nested$nested_cv)
  # full-sample coefficients of each leaf fit agree between modes
  coef_of <- function(res, meth) {
    idx <- vapply(res$method_results, function(m) m$method, "")
    res$method_results[[which(idx == meth)[1]]]$coef
  }
  expect_identical(coef_of(nested, "sgl"), coef_of(plain, "sgl"))
  expect_identical(coef_of(nested, "univariate_enet"),
                   coef_of(plain, "univariate_enet"))
  # return_all = FALSE keeps the metadata
  lean <- compute_isotwas(d$X, d$Y, Y.rep = d$Y, R = 1,
                          id = seq_len(nrow(d$Y)), omega_est = "mean",
                          omega_nlambda = 2, method = "sgl", run_all = FALSE,
                          sgl_nlambda = 5, verbose = FALSE, seed = 1,
                          folds = d$folds)
  expect_equal(lean$cv_mode, "plain")
  expect_null(lean$method_results)
  # nested requested under the guard scores plain but records the request
  guarded <- .unnested(run(cv_mode = "nested"))
  expect_equal(guarded$cv_mode, "plain")
  expect_equal(guarded$cv_mode_requested, "nested")
})

test_that("untuned fitters (BLUP) give identical predictions in either mode", {
  d <- cv_fixture()
  a <- univariate_blup(d$X, d$Y, Omega = NULL, verbose = FALSE, seed = 1,
                       folds = d$folds, cv_mode = "plain")
  b <- univariate_blup(d$X, d$Y, Omega = NULL, verbose = FALSE, seed = 1,
                       folds = d$folds, cv_mode = "nested")
  expect_identical(pred_mat(a), pred_mat(b))
  expect_equal(b$cv_mode, "nested")
  expect_false(isTRUE(b$nested_cv))
})

test_that("seed helpers leave no .Random.seed when the caller had none", {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv())
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  })
  if (had) rm(".Random.seed", envir = globalenv())
  invisible(.inner_folds(list(1:10, 11:20), 2L, 1L))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  invisible(.isotwas_folds(20L, 2L, 1L))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  # A serial nested refit that errors restores the (absent) RNG state too.
  d <- cv_fixture()
  train <- lapply(1:3, function(k) which(d$folds != k))
  expect_error(.nested_cv_pred(d$X, d$Y, train,
                               function(X, Y, folds, seed) stop("boom"), 1),
               "boom")
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_true(.nesting_on())
})

test_that("seed helpers restore an existing RNG state exactly", {
  set.seed(20261219)
  expected <- runif(3)
  set.seed(20261219)
  invisible(.inner_folds(list(1:10, 11:20), 2L, 1L))
  expect_identical(runif(3), expected)
  set.seed(20261219)
  d <- cv_fixture()
  train <- lapply(1:3, function(k) which(d$folds != k))
  expect_error(.nested_cv_pred(d$X, d$Y, train,
                               function(X, Y, folds, seed) stop("boom"), 1),
               "boom")
  expect_identical(runif(3), expected)
})

test_that("untuned fitters record the effective mode under the guard", {
  d <- cv_fixture()
  guarded <- .unnested(univariate_blup(d$X, d$Y, Omega = NULL, verbose = FALSE,
                                       seed = 1, folds = d$folds,
                                       cv_mode = "nested"))
  expect_equal(guarded$cv_mode, "plain")
  guarded_susie <- .unnested(univariate_susie(d$X, d$Y, Omega = NULL,
                                              verbose = FALSE, seed = 1,
                                              folds = d$folds,
                                              cv_mode = "nested"))
  expect_equal(guarded_susie$cv_mode, "plain")
})

test_that("fixed folds make plain scores reproducible across worker counts", {
  skip_on_os("windows")
  skip_if_not_installed("glmnet")
  d <- cv_fixture()
  run <- function(par) univariate_elasticnet(
    d$X, d$Y, Omega = NULL, nfolds = 3, verbose = FALSE, par = par,
    n.cores = if (par) 2 else NULL, seed = 7, folds = d$folds,
    cv_mode = "plain")
  expect_identical(pred_mat(run(TRUE)), pred_mat(run(FALSE)))
})
