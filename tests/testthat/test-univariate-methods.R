# compute_isotwas(univariate_methods = ) chooses which univariate fitters the
# "univariate" method selects among.

uni_fixture <- function(q = 4) {
  # Seeds chosen so that BLUP wins one of the four transcripts
  X <- sim_geno(120, 25, 821)
  Y <- sim_expr(X, q, 822)
  folds <- rep_len(1:5, nrow(X))
  list(X = X, Y = Y, folds = folds)
}

run_uni <- function(d, ...) {
  compute_isotwas(d$X, d$Y, Y.rep = d$Y, R = 1, id = seq_len(nrow(d$Y)),
                  omega_est = "mean", omega_nlambda = 3, method = "univariate",
                  run_all = FALSE, verbose = FALSE, seed = 813,
                  folds = d$folds, ...)
}

leaves <- function(res) {
  vapply(res$best_models$transcripts, function(t) t$method, "")
}

test_that("univariate_methods rejects empty, unknown and NA names", {
  skip_if_not_installed("huge")
  d <- uni_fixture()
  expect_error(run_uni(d, univariate_methods = character(0)),
               "univariate_methods must name")
  expect_error(run_uni(d, univariate_methods = c("enet", "lasso")),
               "univariate_methods must name")
  expect_error(run_uni(d, univariate_methods = NA_character_),
               "univariate_methods must name")
})

test_that("the univariate method selects only among the methods named", {
  skip_if_not_installed("huge")
  d <- uni_fixture()
  full <- run_uni(d)
  no_blup <- run_uni(d, univariate_methods = c("susie", "enet"))

  expect_true(any(leaves(full) == "univariate_blup"))
  expect_identical(full$univariate_methods, c("enet", "blup", "susie"))
  expect_identical(no_blup$univariate_methods, c("enet", "susie"))
  expect_true(all(leaves(no_blup) %in% c("univariate_enet", "univariate_susie")))

  # Where BLUP did not win, dropping it changes nothing; where it did, the
  # better of the other two takes its place
  kept <- leaves(full) != "univariate_blup"
  for (tx in names(which(kept))) {
    expect_identical(no_blup$best_models$transcripts[[tx]],
                     full$best_models$transcripts[[tx]])
  }

  # Order of the names does not matter
  expect_identical(run_uni(d, univariate_methods = c("enet", "susie"))$best_models,
                   no_blup$best_models)
})

test_that("a single named method gives that fitter's model", {
  skip_if_not_installed("huge")
  d <- uni_fixture()
  res <- run_uni(d, univariate_methods = "susie")
  direct <- univariate_susie(X = d$X, Y = d$Y, Omega = NA, scale = FALSE,
                             alpha = 0.5, nfolds = 5, verbose = FALSE,
                             par = FALSE, n.cores = NULL,
                             tx_names = colnames(d$Y), seed = 813,
                             folds = d$folds)
  expect_true(all(leaves(res) %in% c("univariate_susie", NA)))
  for (tx in colnames(d$Y)) {
    expect_equal(res$best_models$transcripts[[tx]]$weights,
                 direct$transcripts[[tx]]$weights)
    expect_equal(res$best_models$transcripts[[tx]]$r2,
                 direct$transcripts[[tx]]$r2)
  }
})

test_that("a single transcript uses univariate_methods too", {
  skip_if_not_installed("huge")
  d <- uni_fixture(q = 1)
  res <- run_uni(d, univariate_methods = c("enet", "susie"))
  expect_true(leaves(res) %in% c("univariate_enet", "univariate_susie"))
})
