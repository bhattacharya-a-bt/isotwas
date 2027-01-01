# Folds are drawn only when they are used, or when a later draw depends on the
# RNG state they leave.

fold_data <- local({
  X <- sim_geno(60, 8, 11)
  list(X = X, Y = sim_expr(X, 2, 12, n_causal = 3),
       folds = rep(1:3, length.out = 60))
})

# Value of expr and the number of fold sets drawn while evaluating it
count_draws <- function(expr) {
  draws <- 0
  draw <- caret::createFolds
  local_mocked_bindings(createFolds = function(...) {
    draws <<- draws + 1
    draw(...)
  }, .package = "caret")
  value <- force(expr)
  list(value = value, draws = draws)
}

mrce <- function(...) {
  compute_mrce(fold_data$X, fold_data$Y, nlambda = 3, nfolds = 3,
               tol.in = 1e-3, maxit.in = 100, verbose = FALSE, seed = 5, ...)
}

test_that("fitters draw folds only when none are given", {
  X <- fold_data$X
  Y <- fold_data$Y
  fitters <- list(
    blup = function(f) univariate_blup(X, Y, NULL, nfolds = 3, seed = 5,
                                       folds = f),
    susie = function(f) univariate_susie(X, Y, NULL, nfolds = 3, seed = 5,
                                         folds = f),
    stacking = function(f)
      multivariate_stacking(X, Y, base_methods = c("ridge", "lasso"),
                            nfolds_stack = 3, seed = 5, folds = f),
    sgl = function(f) multivariate_sgl(X, Y, nlambda = 3, nfolds = 3, seed = 5,
                                       folds = f),
    mtlasso = function(f) multivariate_mtlasso(X, Y, nlambda = 3, nfolds = 3,
                                               seed = 5, folds = f),
    graph_reg = function(f)
      multivariate_graph_reg(X, Y, nlambda = 3, nlambda_graph = 2, nfolds = 3,
                             seed = 5, folds = f),
    mrce = function(f) mrce(Omega = diag(2), folds = f)
  )
  for (name in names(fitters)) {
    expect_equal(count_draws(fitters[[name]](NULL))$draws, 1, info = name)
    expect_equal(count_draws(fitters[[name]](fold_data$folds))$draws, 0,
                 info = name)
  }
})

test_that("given folds are still checked", {
  bad <- fold_data$folds[-1]
  X <- fold_data$X
  Y <- fold_data$Y
  expect_error(univariate_blup(X, Y, NULL, seed = 5, folds = bad), "labels")
  expect_error(univariate_susie(X, Y, NULL, seed = 5, folds = bad), "labels")
  expect_error(multivariate_stacking(X, Y, base_methods = "ridge", folds = bad),
               "labels")
  expect_error(multivariate_sgl(X, Y, folds = bad), "labels")
  expect_error(mrce(Omega = diag(2), folds = bad), "labels")
})

test_that("a supplied MRCE cache is checked against this call's folds", {
  cache <- .mrce_fold_cache(fold_data$X, fold_data$Y, 3, 5)
  fit <- count_draws(mrce(Omega = diag(2), fold_cache = cache))
  expect_equal(fit$draws, 1)
  expect_identical(fit$value, mrce(Omega = diag(2)))
  expect_error(mrce(Omega = diag(2), fold_cache = cache,
                    folds = fold_data$folds), "different folds")
  expect_error(compute_mrce(fold_data$X[-1, ], fold_data$Y, Omega = diag(2),
                            nfolds = 3, tol.in = 1e-3, maxit.in = 100,
                            verbose = FALSE, seed = 5), "same number of rows")
})

test_that("a random omega_provider sees the state the fold draw leaves", {
  state <- withr::with_seed(5, {
    caret::createFolds(1:60, k = 3, returnTrain = TRUE)
    .Random.seed
  })
  for (folds in list(NULL, fold_data$folds)) {
    seen <- NULL
    mrce(folds = folds, omega_provider = function(rows) {
      if (is.null(seen)) seen <<- .Random.seed
      diag(exp(stats::rnorm(2, sd = .1)))
    })
    expect_identical(seen, state)
  }
})

test_that("nested MRCE selection reuses its outer folds", {
  select <- function(folds) {
    .mrce_select(fold_data$X, fold_data$Y, function(rows) list(diag(2)), 1,
                 nfolds = 3, folds = folds, seed = 5, empty_r2 = -Inf,
                 nested = TRUE, r2_method = "refit", floor_r2 = FALSE,
                 par = FALSE, n.cores = 1, nlambda = 3, tol.in = 1e-3,
                 maxit.in = 100)
  }
  folds <- .isotwas_folds(60, 3, 5)
  drawn <- count_draws(select(NULL))
  given <- count_draws(select(folds))
  expect_identical(drawn$value, given$value)
  # one outer set, and one inner set per outer fold
  expect_equal(c(drawn$draws, given$draws), c(4, 3))
})

test_that("the gene model draws no folds when they are shared", {
  run <- function(...) {
    count_draws(compute_isotwas(
      fold_data$X, fold_data$Y, Y.rep = fold_data$Y, id = seq_len(60),
      method = "univariate", run_all = FALSE,
      univariate_methods = "blup", nfolds = 3, seed = 5, verbose = FALSE,
      gene_exp = rowSums(fold_data$Y), ...))
  }
  shared <- run()
  own <- run(shared_folds = FALSE)
  expect_equal(c(shared$draws, own$draws), c(1, 2))
  expect_identical(shared$value$tx2gene, own$value$tx2gene)
  expect_equal(run(folds = fold_data$folds)$draws, 0)
})
