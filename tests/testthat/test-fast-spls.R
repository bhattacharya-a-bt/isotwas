# .cv_spls() and .spls_fit() must reproduce spls::cv.spls() and spls::spls().

test_that(".cv_spls and .spls_fit reproduce spls::cv.spls and spls::spls", {
  skip_if_not_installed("spls")
  X <- sim_geno(90, 30, 18)
  Y <- sim_expr(X, 3, 19)
  ref <- withr::with_seed(20, {
    utils::capture.output(cv <- spls::cv.spls(X, Y, fold = 3, K = 1:3,
                                               eta = seq(.1, .9, .2),
                                               scale.x = FALSE, scale.y = FALSE,
                                               plot.it = FALSE))
    cv
  })
  new <- withr::with_seed(20, .cv_spls(X, Y, fold = 3, K = 1:3, eta = seq(.1, .9, .2)))
  expect_equal(new$mspemat, ref$mspemat, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(new$K.opt, ref$K.opt)
  expect_equal(new$eta.opt, ref$eta.opt)

  fit_ref <- spls::spls(X, Y, K = 2, eta = .5, scale.x = FALSE, scale.y = FALSE)
  fit_new <- .spls_fit(.spls_prep(X, Y), K = 2, eta = .5)
  expect_equal(fit_new$betahat, fit_ref$betahat, tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_equal(fit_new$A, fit_ref$A)
})

test_that(".spls_dv stops at the same step as spls::spls.dv", {
  skip_if_not_installed("spls")
  spls_dv <- utils::getFromNamespace("spls.dv", "spls")
  # with seed 5 the search is still moving after 100 steps
  for (seed in 1:8) {
    Z <- withr::with_seed(seed, matrix(rnorm(60) * exp(rnorm(60, 0, 1.5)), 20))
    ref <- drop(spls_dv(Z, eta = .2, kappa = .5, eps = 1e-4, maxstep = 100))
    new <- .spls_dv(Z, .2)
    # c is quadratic in Z, which spls divides by its median
    scale <- (stats::median(abs(Z)) / max(abs(Z)))^2
    expect_equal(new$c / scale, ref, tolerance = 1e-8)
    expect_identical(new$converged, seed != 5)
  }
})
