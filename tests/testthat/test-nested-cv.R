# Every method that tunes something is scored by nested cross-validation:
# each fold's predictions come from tuning and fitting on that fold's training
# samples alone (nested_cv.R). The weights stay those of the fit to all
# samples.

nest_fixture <- function(n = 90, p = 15, q = 3) {
  X <- sim_geno(n, p, 431)
  Y <- sim_expr(X, q, 432)
  S <- matrix(.3, q, q)
  diag(S) <- 1
  list(X = X, Y = Y, S = S, folds = rep_len(1:3, n))
}

# (kept for the .unnested() recursion-guard test below)
with_nesting <- function(nested, expr) if (nested) expr else .unnested(expr)

# Each tuned method, on the fixture's folds
nest_methods <- list(
  univariate_enet = function(d, nested = TRUE, par = FALSE) {
    univariate_elasticnet(
      d$X, d$Y, Omega = NULL, verbose = FALSE, seed = 1, par = par,
      n.cores = 2, folds = d$folds,
      cv_mode = if (nested) "nested" else "plain")
  },
  multi_enet = function(d, nested = TRUE, par = FALSE) {
    multivariate_elasticnet(
      d$X, d$Y, Omega = diag(ncol(d$Y)), verbose = FALSE, seed = 1,
      par = par, n.cores = 2, folds = d$folds,
      cv_mode = if (nested) "nested" else "plain")
  },
  spls = function(d, nested = TRUE, par = FALSE) {
    multivariate_spls(
      d$X, d$Y, verbose = FALSE, par = par, n.cores = 2, seed = 1,
      folds = d$folds, cv_mode = if (nested) "nested" else "plain")
  },
  sgl = function(d, nested = TRUE, par = FALSE) {
    multivariate_sgl(
      d$X, d$Y, nlambda = 5, seed = 1, par = par, n.cores = 2,
      folds = d$folds, cv_mode = if (nested) "nested" else "plain")
  },
  mtlasso = function(d, nested = TRUE, par = FALSE) {
    multivariate_mtlasso(
      d$X, d$Y, nlambda = 5, seed = 1, par = par, n.cores = 2,
      folds = d$folds, cv_mode = if (nested) "nested" else "plain")
  },
  graph_reg = function(d, nested = TRUE, par = FALSE) {
    multivariate_graph_reg(
      d$X, d$Y, similarity_matrix = d$S, nlambda = 4, nlambda_graph = 3,
      seed = 1, par = par, n.cores = 2, folds = d$folds,
      cv_mode = if (nested) "nested" else "plain")
  },
  stacking = function(d, nested = TRUE, par = FALSE) {
    multivariate_stacking(
      d$X, d$Y, seed = 1, parallel = par, n.cores = 2, folds = d$folds,
      cv_mode = if (nested) "nested" else "plain")
  },
  mrce_lasso = function(d, nested = TRUE, par = FALSE) {
    compute_mrce(
      d$X, d$Y, nlambda = 5, Omega = diag(ncol(d$Y)), tol.in = 1e-3,
      maxit.in = 1e3, verbose = FALSE, seed = 1, parallel = par,
      n.cores = 2, folds = d$folds,
      cv_mode = if (nested) "nested" else "plain")
  }
)

predicted <- function(m) {
  sapply(m$transcripts, function(t) as.numeric(t$predicted))
}

test_that("a fold's held-out expression does not change its predictions", {
  d <- nest_fixture()
  held <- which(d$folds == 1)
  d2 <- d
  d2$Y[held, ] <- withr::with_seed(434, stats::rnorm(length(held) * ncol(d$Y)))
  for (name in names(nest_methods)) {
    fit <- nest_methods[[name]]
    expect_identical(predicted(fit(d2))[held, ], predicted(fit(d))[held, ],
                     info = name)
  }
})

test_that("nesting changes the predictions, not the weights", {
  d <- nest_fixture()
  for (name in names(nest_methods)) {
    fit <- nest_methods[[name]]
    nested <- fit(d)
    flat <- fit(d, nested = FALSE)
    expect_identical(nested$coef, flat$coef, info = name)
    expect_true(isTRUE(nested$nested_cv), info = name)
    expect_false(isTRUE(flat$nested_cv), info = name)
    expect_false(identical(predicted(nested), predicted(flat)), info = name)
  }
})

test_that("nested runs agree serially and in parallel, and leave the RNG alike", {
  skip_on_os("windows")
  d <- nest_fixture()
  for (name in c("univariate_enet", "spls", "sgl")) {
    fit <- nest_methods[[name]]
    run <- function(par) withr::with_seed(1, {
      m <- fit(d, par = par)
      list(pred = predicted(m), next_draw = stats::runif(1))
    })
    expect_identical(run(TRUE), run(FALSE), info = name)
  }
})

test_that("each fold's predictions are the method refitted to its training samples", {
  d <- nest_fixture()
  res <- nest_methods$sgl(d)
  inner <- .inner_folds(split(seq_len(nrow(d$X)), d$folds) |>
                          lapply(function(te) setdiff(seq_len(nrow(d$X)), te)),
                        3, 1)
  for (k in 1:3) {
    tr <- which(d$folds != k)
    te <- which(d$folds == k)
    B <- .unnested(multivariate_sgl(d$X[tr, ], d$Y[tr, ], nlambda = 5,
                                    seed = inner$seeds[k],
                                    folds = inner$foldid[[k]]))$coef
    a0 <- colMeans(d$Y[tr, ]) - drop(colMeans(d$X[tr, ]) %*% B)
    expect_equal(predicted(res)[te, ],
                 unname(sweep(d$X[te, ] %*% B, 2, a0, "+")),
                 ignore_attr = TRUE)
  }
})

test_that("spls weights are those tuned and fitted on all samples", {
  d <- nest_fixture()
  res <- nest_methods$spls(d)
  X <- d$X[, apply(d$X, 2, stats::sd) != 0]
  opt <- withr::with_seed(1, .cv_spls(X, d$Y, fold = 3, K = 1:3,
                                      eta = seq(.1, .9, .1)))
  beta <- .spls_fit(.spls_prep(X, d$Y), K = opt$K.opt,
                    eta = opt$eta.opt)$betahat
  expect_equal(unname(res$coef), beta)
})

test_that("compute_isotwas scores its methods by nested cross-validation", {
  skip_if_not_installed("huge")
  d <- nest_fixture()
  run <- function(Y, nested = TRUE) {
    compute_isotwas(d$X, Y, Y.rep = Y, R = 1, id = seq_len(nrow(Y)),
                    omega_est = "mean", omega_nlambda = 3,
                    method = c("univariate", "multi_enet", "spls", "sgl"),
                    run_all = FALSE, univariate_methods = "enet",
                    sgl_nlambda = 5,
                    verbose = FALSE, seed = 1, folds = d$folds,
                    return_all = TRUE,
                    cv_mode = if (nested) "nested" else "plain")
  }
  held <- which(d$folds == 1)
  Y2 <- d$Y
  Y2[held, ] <- withr::with_seed(435, stats::rnorm(length(held) * ncol(d$Y)))
  a <- run(d$Y)
  b <- run(Y2)
  expect_true(a$nested_cv)
  # With univariate enet alone, the univariate entry ("best") is the enet
  # fit, so every entry here is a tuned method on the shared folds, with
  # compressed glmnet designs. With several univariate methods, which leaf
  # predicts is chosen on the same scores as the choice across methods, so
  # it may change; each leaf is nested (SuSiE and BLUP fit only within each
  # fold).
  labels <- vapply(a$method_results, function(m) m$method, "")
  for (i in seq_along(labels)) {
    expect_identical(predicted(b$method_results[[i]])[held, ],
                     predicted(a$method_results[[i]])[held, ],
                     info = labels[i])
  }
  expect_setequal(labels, c("best", "multi_enet", "spls", "sgl"))
  expect_false(run(d$Y, nested = FALSE)$nested_cv)
})

test_that("mrce_lasso's joint choice of lambda and Omega is nested", {
  skip_if_not_installed("huge")
  d <- nest_fixture()
  held <- which(d$folds == 1)
  Y2 <- d$Y
  Y2[held, ] <- withr::with_seed(436, stats::rnorm(length(held) * ncol(d$Y)))
  # The Omegas come from all samples' expression, so they are held fixed
  # here by estimating them from the same Y.rep in both runs
  run <- function(Y) {
    compute_isotwas(d$X, Y, Y.rep = d$Y, R = 1, id = seq_len(nrow(Y)),
                    omega_est = "replicates", omega_nlambda = 3,
                    predict_nlambda = 5, method = "mrce_lasso",
                    run_all = FALSE, verbose = FALSE, seed = 1,
                    folds = d$folds, return_all = TRUE, cv_mode = "nested")
  }
  a <- run(d$Y)$method_results[[1]]
  b <- run(Y2)$method_results[[1]]
  expect_identical(predicted(b)[held, ], predicted(a)[held, ])
})

test_that("the RMTL backend of mtlasso is nested", {
  skip_if_not_installed("RMTL")
  d <- nest_fixture()
  held <- which(d$folds == 1)
  fit <- function(Y) {
    multivariate_mtlasso(d$X, Y, regularization = "L21", backend = "rmtl",
                         lambda_seq = 10^seq(0, -2, length.out = 4),
                         nfolds = 3, seed = 1, cv_mode = "nested")
  }
  # rmtl draws its own outer folds from the seed
  held <- setdiff(seq_len(nrow(d$X)), .isotwas_folds(nrow(d$X), 3, 1)$train[[1]])
  Y2 <- d$Y
  Y2[held, ] <- withr::with_seed(437, stats::rnorm(length(held) * ncol(d$Y)))
  expect_identical(predicted(fit(Y2))[held, ], predicted(fit(d$Y))[held, ])
})

test_that("a SNP that varies only in held-out samples does not stop a fit", {
  skip_if_not_installed("huge")
  d <- nest_fixture()
  # rare SNP carried only by samples of fold 1
  d$X[, 1] <- 0
  d$X[which(d$folds == 1)[1:2], 1] <- 1
  res <- compute_isotwas(d$X, d$Y, Y.rep = d$Y, R = 1, id = seq_len(90),
                         omega_est = "mean", omega_nlambda = 3,
                         method = c("univariate", "multi_enet", "stacking"),
                         run_all = FALSE, verbose = FALSE, seed = 1,
                         folds = d$folds, return_all = TRUE)
  expect_identical(nrow(res$failed_methods), 0L)
  expect_true(all(vapply(res$method_results, function(m)
    all(is.finite(predicted(m))), logical(1))))
})

test_that("a fold's intercept is the one its own fit predicts with", {
  # The default R2 refits intercept and slope, so it cannot see this
  d <- nest_fixture()
  res <- nest_methods$univariate_enet(d)
  train <- lapply(1:3, function(k) which(d$folds != k))
  inner <- .inner_folds(train, 3, 1)
  for (k in 1:3) {
    tr <- train[[k]]
    te <- which(d$folds == k)
    for (j in seq_len(ncol(d$Y))) {
      cv <- glmnet::cv.glmnet(d$X[tr, ], d$Y[tr, j], foldid = inner$foldid[[k]],
                              alpha = 0.5)
      expect_equal(predicted(res)[te, j],
                   as.numeric(stats::predict(cv, d$X[te, ], s = "lambda.min")),
                   tolerance = 1e-8)
    }
  }
})

test_that("a fold with one varying SNP is still fitted where the method can", {
  d <- nest_fixture()
  X <- cbind(rs1 = d$X[, 1], rs2 = 0)
  # rs2 varies only in fold 1's held-out samples
  X[which(d$folds == 1)[1], "rs2"] <- 1
  Y <- cbind(tx1 = 1.5 * X[, 1] + withr::with_seed(9, stats::rnorm(90, 0, .5)))
  m <- multivariate_mtlasso(X, Y, nlambda = 5, seed = 1, folds = d$folds)
  expect_gt(m$transcripts$tx1$r2, 0.5)
  expect_gt(stats::sd(m$transcripts$tx1$predicted[d$folds == 1]), 0)
})

test_that("RMTL's folds predict with RMTL's own intercept", {
  skip_if_not_installed("RMTL")
  d <- nest_fixture()
  lam <- 10^seq(0, -2, length.out = 4)
  m <- multivariate_mtlasso(d$X, d$Y, backend = "rmtl", lambda_seq = lam,
                            nfolds = 3, seed = 1, cv_mode = "nested")
  train <- .isotwas_folds(nrow(d$X), 3, 1)$train
  inner <- .inner_folds(train, 3, 1)
  tr <- train[[1]]
  te <- setdiff(seq_len(nrow(d$X)), tr)
  fit <- .unnested(.mtlasso_rmtl(d$X[tr, ], d$Y[tr, ], Lam1_seq = lam,
                                 nfolds = max(inner$foldid[[1]]),
                                 seed = inner$seeds[1]))
  expect_equal(predicted(m)[te, ],
               unname(sweep(d$X[te, ] %*% fit$coef, 2,
                            as.numeric(fit$intercepts), "+")),
               ignore_attr = TRUE)
})

test_that("the switch that turns nesting off for fold refits never leaks", {
  expect_true(.nesting_on())
  expect_error(.unnested(stop("inside")), "inside")
  expect_true(.nesting_on())
  .unnested(.unnested(expect_false(.nesting_on())))
  expect_true(.nesting_on())
  # a refit that fails, serially and in a forked worker
  d <- nest_fixture()
  bad <- function(X, Y, folds, seed) stop("refit failed")
  train <- lapply(1:3, function(k) which(d$folds != k))
  expect_error(.nested_cv_pred(d$X, d$Y, train, bad, 1), "refit failed")
  expect_true(.nesting_on())
  skip_on_os("windows")
  # mclapply also warns that its workers failed
  expect_warning(expect_error(.nested_cv_pred(d$X, d$Y, train, bad, 1,
                                              par = TRUE, n.cores = 2),
                              "refit failed"), "encountered errors")
  expect_true(.nesting_on())
  # and a fit after all that is still nested
  expect_true(isTRUE(nest_methods$sgl(d)$nested_cv))
})
