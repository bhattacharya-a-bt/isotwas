test_that("p_screen returns the ACAT P-value", {
  expect_identical(formals(p_screen), as.pairlist(alist(teststat = , mode = "P")))
  for (p in list(c(.2, .03, .7), c(1e-20, .5, .999), c(.5, .5), .3)) {
    expect_identical(p_screen(p), ACAT::ACAT(p))
  }
  # Equal-weight mean of Cauchy scores
  p <- c(.2, .03, .7)
  expect_equal(p_screen(p),
               pcauchy(mean(tan(pi * (.5 - p))), lower.tail = FALSE))
})

test_that("p_screen converts Z-scores to two-sided P-values", {
  z <- c(-2, .3, 4)
  expect_identical(p_screen(z, "Z"), ACAT::ACAT(2 * pnorm(-abs(z))))
  expect_identical(p_screen(z, "Z"), p_screen(-z, "Z"))
  expect_equal(p_screen(-3, "Z"), 2 * pnorm(-3))
})

test_that("p_screen rejects unusable input", {
  for (x in list(numeric(), NA_real_, c(.1, NaN), Inf, "a", matrix(.1, 2, 2),
                 matrix(.1, 1, 3))) {
    expect_error(p_screen(x), "finite numbers")
  }
  expect_error(p_screen(c(-.1, .5)), "between 0 and 1")
  expect_error(p_screen(1.1), "between 0 and 1")
  expect_error(p_screen(.5, "z"), "should be one of")
})

test_that("p_confirm applies the alpha-gated modified Shaffer adjustment", {
  expect_identical(formals(p_confirm), as.pairlist(alist(p = , alpha = 0.05)))
  p <- c(b = .02, a = .001, c = .5, d = .011)
  expect_equal(p_confirm(p), c(b = .04, a = .003, c = 1, d = .033))
  expect_equal(p_confirm(p, .035), c(b = 1, a = .003, c = 1, d = .033))
  # The gene screen already tested a gene's only transcript
  expect_identical(p_confirm(c(tx = .9)), c(tx = 0))
  # With two, rejecting the gene leaves at most one true null: no adjustment
  expect_equal(p_confirm(c(.04, .03)), c(.04, .03))
})

test_that("p_confirm rejects unusable input", {
  for (p in list(numeric(), NULL, NA_real_, c(.1, NaN), Inf, -.1, 1.1, ".1",
                 matrix(.1, 2, 2))) {
    expect_error(p_confirm(p), "probabilities")
  }
  for (alpha in list(NULL, NA_real_, -.1, 1.1, c(.05, .1), ".05")) {
    expect_error(p_confirm(.1, alpha), "alpha must")
  }
  expect_identical(p_confirm(c(.1, .2), 0), c(1, 1))
})
