# compute_isotwas passes every method the same folds; this method
# must use them. Run unnested (.unnested()), this checks the folds of
# the tuning itself, whose predictions nesting replaces (test-nested-cv.R).

test_that("multivariate_mtlasso tunes and scores R2 on the given folds", {
  X <- sim_geno(150, 30, 93)
  Y <- sim_expr(X, 3, 94)
  f <- .isotwas_folds(nrow(X), 5, 95)
  run <- function(folds, ...) .unnested(
    multivariate_mtlasso(X, Y, nlambda = 5, nfolds = 5, seed = 95,
                         folds = folds, ...))
  a <- run(f)
  # its own draw is the shared one, for the lambda and for the R2 (which used
  # to come from a second draw)
  d <- run(NULL)
  expect_identical(a$cv_mse, d$cv_mse)
  expect_identical(a$transcripts, d$transcripts)
  # other folds give other predictions, whether lambda is tuned or fixed
  other <- rep_len(1:4, nrow(X))
  pred <- function(m) m$transcripts[[1]]$predicted
  expect_false(identical(pred(run(other)), pred(a)))
  b <- run(f, lambda = a$best_lambda)
  expect_identical(pred(run(f$foldid, lambda = a$best_lambda)), pred(b))
  expect_false(identical(pred(run(other, lambda = a$best_lambda)), pred(b)))
  expect_identical(b$transcripts[[1]]$weights, a$transcripts[[1]]$weights)
})
