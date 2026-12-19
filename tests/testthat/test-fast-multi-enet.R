# multivariate_elasticnet on compressed rows must match the original rows.

withr::local_options(isotwas.glmnet_compress = TRUE)

test_that("multivariate_elasticnet is unchanged by compression", {
  X <- sim_geno(300, 50, 51)
  Y <- sim_expr(X, 3, 52)
  run <- function() multivariate_elasticnet(X, Y, diag(3), nfolds = 5,
                                            verbose = FALSE, seed = 53)
  expect_same_model(run(), uncompressed(run()))
})

test_that("plain p-values are cor.test of the returned predictions", {
  # Regression (independent alpha.R check): P was computed from the
  # alpha = 0.5 predictions for every transcript, so transcripts whose
  # winning alpha was 0 or 1 carried another alpha's p-value. On this
  # fixture all three plain p-values disagreed with
  # cor.test(Y, predicted) before the fix.
  X <- sim_geno(90, 15, 431)
  Y <- sim_expr(X, 3, 432)
  m <- multivariate_elasticnet(X, Y, diag(3), verbose = FALSE, seed = 1,
                               folds = rep_len(1:3, 90))
  for (i in 1:3) {
    tx <- m$transcripts[[i]]
    expect_equal(tx$pvalue,
                 stats::cor.test(Y[, i], tx$predicted)$p.value)
  }
})

test_that("a constant transcript gets pvalue 1, not cor.test's undefined NA", {
  X <- sim_geno(60, 12, 431)
  Y <- cbind(sim_expr(X, 2, 432), const = 3)
  # calc.r2() warns on the constant column (pre-existing); the p-value
  # computation itself must not.
  m <- suppressWarnings(multivariate_elasticnet(
    X, Y, diag(3), verbose = FALSE, seed = 1, folds = rep_len(1:3, 60)))
  expect_equal(m$transcripts[["const"]]$pvalue, 1)
})
