# multivariate_sgl, multivariate_mtlasso (fast backend) and
# multivariate_graph_reg: the solvers against their optimality conditions, and
# cross-validation against a refit written out on each training set.

# Largest violation of the stationarity conditions at B, for l1 ||B||_1 +
# l2 sum_j ||B_j|| (L NULL), or l1 ||B||_1 + l2 ||B||^2 / 2 + lg tr(BLB') / 2
kkt <- function(X, Y, B, l1, l2, lg = 0, L = NULL) {
  g <- crossprod(X, Y - X %*% B) / nrow(X)
  norm <- sqrt(rowSums(B^2))
  zero_row <- is.null(L) & norm == 0
  if (is.null(L)) g <- g - l2 * B / ifelse(norm > 0, norm, 1)
  else g <- g - l2 * B - lg * B %*% L
  off <- ifelse(B != 0, abs(g - l1 * sign(B)), pmax(abs(g) - l1, 0))
  max(off[!zero_row, ], 0,
      sqrt(rowSums(off[zero_row, , drop = FALSE]^2)) - l2)
}

# columns of very different variance: the old group shrinkage divided by it
cd_problem <- function() {
  X <- sim_geno(100, 25, 11) %*% diag(rep_len(c(.2, 1, 3), 25))
  Y <- sim_expr(X, 3, 12)
  S <- matrix(c(1, .8, .1, .8, 1, .3, .1, .3, 1), 3)
  list(X = scale(X, scale = FALSE), Y = scale(Y, scale = FALSE),
       L = .compute_laplacian(S))
}

test_that("the solvers reach the optimum, in R and in both compiled modes", {
  d <- cd_problem()
  solve_with <- function(pars, L, budget) {
    cd <- .cd_data(d$X, d$Y)
    cd$budget <- budget
    .cd_solve(cd, pars, L, max_iter = 5000, tol = 1e-10)$B
  }
  for (lam in c(.3, .05)) {
    fits <- list(.fit_sgl_r(d$X, d$Y, lam, .4, max_iter = 5000, tol = 1e-10),
                 solve_with(.sgl_pars(lam, .4), NULL, Inf),
                 solve_with(.sgl_pars(lam, .4), NULL, 0))
    for (B in fits) {
      expect_gt(sum(B != 0), 0)
      expect_lt(kkt(d$X, d$Y, B, .4 * lam, .6 * lam), 1e-8)
    }
    fits <- list(.fit_graph_reg_r(d$X, d$Y, d$L, lam, .7, .4,
                                  max_iter = 5000, tol = 1e-10),
                 solve_with(c(.4 * lam, .6 * lam, .7), d$L, Inf),
                 solve_with(c(.4 * lam, .6 * lam, .7), d$L, 0))
    for (B in fits) {
      expect_gt(sum(B != 0), 0)
      expect_lt(kkt(d$X, d$Y, B, .4 * lam, .6 * lam, .7, d$L), 1e-8)
    }
  }
})

test_that("the sparse group lasso path starts where the first SNP enters", {
  d <- cd_problem()
  for (alpha in c(0, .1, .5, .95, 1)) {
    top <- .compute_lambda_max_sgl(d$X, d$Y, alpha)
    at <- function(lam) .fit_sgl(d$X, d$Y, lam, alpha, max_iter = 5000, tol = 1e-10)
    expect_lt(max(abs(at(top))), 1e-9)
    expect_gt(max(abs(at(top * .999))), 1e-6)
  }
  expect_identical(.compute_lambda_max_sgl(d$X, 0 * d$Y, .5), 0)
})

test_that("a fit that stays at zero does not form X'X", {
  X <- scale(sim_geno(30, 80, 13), scale = FALSE)
  Y <- scale(sim_expr(X, 2, 14), scale = FALSE)
  cd <- .cd_data(X, Y)
  fit <- .cd_solve(cd, .sgl_pars(.compute_lambda_max_sgl(X, Y, .5), .5),
                   max_iter = 100, tol = 1e-4)
  expect_true(fit$converged)
  expect_null(cd$G)
})

# Folds in which SNP 1 varies only in fold 1's held-out samples
cd_cv_fixture <- function() {
  X <- sim_geno(90, 12, 21)
  Y <- sim_expr(X, 3, 22) + 5
  folds <- rep_len(1:3, 90)
  X[, 1] <- .1
  X[which(folds == 1)[1:4], 1] <- 2
  S <- matrix(.3, 3, 3); diag(S) <- 1
  list(X = X, Y = Y, folds = folds, S = S)
}
cd_pred <- function(m) unname(sapply(m$transcripts, `[[`, "predicted"))

test_that("tuning and scoring use training samples only, at shared positions", {
  d <- cd_cv_fixture()
  rel <- exp(seq(0, log(.01), length.out = 6))
  L <- .compute_laplacian(d$S)
  # per method: the fit, its lambda path, its anchor and an R solver
  methods <- list(
    sgl = list(
      multivariate_sgl(d$X, d$Y, nlambda = 6, standardize = TRUE,
                       folds = d$folds, seed = 1),
      function(m) list(rowMeans(m$cv_mse), m$lambda_seq, m$best_lambda),
      function(X, Y) .compute_lambda_max_sgl(X, Y, .5),
      function(X, Y, lam) .fit_sgl_r(X, Y, lam, .5, max_iter = 5000, tol = 1e-9)),
    mtlasso = list(
      multivariate_mtlasso(d$X, d$Y, nlambda = 6, standardize = TRUE,
                           folds = d$folds, seed = 1),
      function(m) list(m$cv_mse, m$lambda_seq, m$best_lambda),
      function(X, Y) max(sqrt(rowSums(crossprod(X, Y)^2))) / nrow(X),
      function(X, Y, lam) .fit_mtl_l21_r(X, Y, lam, max_iter = 5000, tol = 1e-9)),
    graph = list(
      multivariate_graph_reg(d$X, d$Y, d$S, lambda_graph = .2, nlambda = 6,
                             standardize = TRUE, folds = d$folds, seed = 1),
      function(m) list(m$cv_results[, 1], m$lambda1_seq, m$best_lambda1),
      function(X, Y) max(abs(crossprod(X, Y))) / nrow(X) / .5,
      function(X, Y, lam) .fit_graph_reg_r(X, Y, L, lam, .2, .5,
                                           max_iter = 5000, tol = 1e-9)),
    ridge = list(
      multivariate_graph_reg(d$X, d$Y, d$S, lambda_graph = .2, nlambda = 6,
                             alpha = 0, standardize = TRUE, folds = d$folds,
                             seed = 1),
      function(m) list(m$cv_results[, 1], m$lambda1_seq, m$best_lambda1),
      function(X, Y) 100 * mean(colSums(X^2)[colSums(X^2) > 0]) / nrow(X),
      function(X, Y, lam) .fit_graph_reg_r(X, Y, L, lam, .2, 0,
                                           max_iter = 5000, tol = 1e-9)))
  for (name in names(methods)) {
    m <- methods[[name]]
    got <- m[[2]](m[[1]])
    best <- match(got[[3]], got[[2]])
    expect_equal(got[[2]] / got[[2]][1], rel, info = name)
    pred <- 0 * d$Y
    mse <- 0
    for (k in 1:3) {
      tr <- d$folds != k
      Xk <- d$X[tr, -1]
      # SNP 1 is constant in training fold 1, so it is left out there
      if (k > 1) Xk <- d$X[tr, ]
      Xs <- scale(Xk)
      Ys <- scale(d$Y[tr, ], scale = FALSE)
      Xt <- scale(d$X[!tr, colnames(Xs)], attr(Xs, "scaled:center"),
                  attr(Xs, "scaled:scale"))
      held <- lapply(m[[3]](Xs, Ys) * rel, function(lam)
        sweep(Xt %*% m[[4]](Xs, Ys, lam), 2, colMeans(d$Y[tr, ]), "+"))
      mse <- mse + sapply(held, function(p) mean((d$Y[!tr, ] - p)^2)) / 3
      pred[!tr, ] <- held[[best]]
    }
    expect_equal(got[[1]], mse, tolerance = 1e-3, info = name)
    expect_equal(best, which.min(mse), info = name)
    expect_equal(cd_pred(m[[1]]), unname(pred), tolerance = 1e-3, info = name)
  }
})

test_that("supplied penalties are used as given, in every fold and at 0", {
  d <- cd_cv_fixture()
  tr <- d$folds != 1
  X1 <- d$X[tr, -1]
  # with no penalty, fold 1 is predicted by least squares on its training set
  ols <- cbind(1, d$X[!tr, -1]) %*%
    qr.coef(qr(cbind(1, X1)), d$Y[tr, ])
  fits <- list(
    multivariate_mtlasso(d$X, d$Y, lambda = 0, folds = d$folds),
    multivariate_mtlasso(d$X, d$Y, lambda_seq = 0, folds = d$folds),
    multivariate_graph_reg(d$X, d$Y, d$S, lambda1 = 0, lambda_graph = 0,
                           folds = d$folds),
    multivariate_graph_reg(d$X, d$Y, d$S, lambda1 = 0L, lambda_graph_seq = 0,
                           folds = d$folds))
  for (m in fits) {
    expect_equal(cd_pred(m)[!tr, ], unname(ols), tolerance = 1e-3)
  }
  # one penalty given, the other tuned
  m <- multivariate_graph_reg(d$X, d$Y, d$S, lambda1 = .1, nlambda_graph = 3,
                              folds = d$folds)
  expect_identical(m$best_lambda1, .1)
  expect_identical(dim(m$cv_results), c(1L, 3L))
  # without a similarity matrix lambda_graph penalises nothing
  a <- multivariate_graph_reg(d$X, d$Y, lambda1 = .1, lambda_graph = 0, folds = d$folds)
  b <- multivariate_graph_reg(d$X, d$Y, lambda1 = .1, lambda_graph = 5, folds = d$folds)
  expect_identical(a$coef, b$coef)
})

test_that("a null model has P = 1 and keeps its predictions", {
  d <- cd_cv_fixture()
  # held-out training means are negatively correlated with the outcome
  m <- multivariate_mtlasso(d$X, d$Y, lambda = 1e3, folds = seq_len(90))
  expect_identical(m$summary$pvalue, rep(1, 3))
  expect_identical(m$summary$r2, rep(0, 3))
  expect_identical(m$summary$n_snps_selected, rep(0L, 3))
  expect_equal(cd_pred(m), unname(sapply(1:3, function(j)
    (sum(d$Y[, j]) - d$Y[, j]) / 89)))
  expect_lt(stats::cor.test(d$Y[, 1], cd_pred(m)[, 1])$p.value, 1e-8)
})

test_that("a fit stopped by the iteration limit says so", {
  z <- withr::with_seed(31, stats::rnorm(60))
  X <- cbind(z, z + withr::with_seed(32, stats::rnorm(60, 0, .01)))
  Y <- cbind(a = X[, 1] - X[, 2], b = z) * 100 +
    withr::with_seed(33, stats::rnorm(120))
  folds <- rep_len(1:3, 60)
  warned <- function(expr) {
    expect_warning(m <- expr, "iteration limit")
    expect_false(m$converged)
    expect_false(m$cv_converged)
  }
  warned(multivariate_mtlasso(X, Y, lambda = 0, folds = folds))
  warned(multivariate_sgl(X, Y, nlambda = 3, lambda_min_ratio = 1e-8, folds = folds))
  warned(multivariate_graph_reg(X, Y, diag(2), lambda1 = 0, lambda_graph = 0,
                                folds = folds))
  d <- cd_cv_fixture()
  m <- expect_no_warning(multivariate_mtlasso(d$X, d$Y, nlambda = 4, folds = d$folds))
  expect_true(m$converged && m$cv_converged)
})

test_that("the first automatic penalty gives exact zeros in every fit", {
  S <- matrix(.3, 3, 3); diag(S) <- 1
  folds <- rep_len(1:3, 60)
  for (s in 1:25) {
    X <- sim_geno(60, 40, s)
    Y <- sim_expr(X, 3, s + 1000)
    for (std in c(FALSE, TRUE)) {
      fits <- list(
        multivariate_sgl(X, Y, alpha = .7, nlambda = 1, standardize = std,
                         folds = folds),
        multivariate_mtlasso(X, Y, nlambda = 1, standardize = std, folds = folds),
        multivariate_graph_reg(X, Y, S, alpha = .7, nlambda = 1,
                               lambda_graph = .5, standardize = std, folds = folds))
      for (m in fits) {
        expect_true(all(m$coef == 0))
        # each held-out sample is predicted by its fold's training mean
        for (k in 1:3) {
          expect_identical(cd_pred(m)[folds == k, ],
                           matrix(colMeans(Y[folds != k, ]), 20, 3, byrow = TRUE))
        }
      }
    }
  }
})

test_that("a ridge or nearly ridge graph path is finite and fits", {
  d <- cd_cv_fixture()
  fit <- function(alpha, ...) {
    multivariate_graph_reg(d$X, d$Y, d$S, alpha = alpha, lambda_graph = .2,
                           nlambda = 5, folds = d$folds, ...)
  }
  ridge <- fit(0)
  for (alpha in c(1e-320, 1e-12)) {
    m <- fit(alpha)
    expect_equal(m$lambda1_seq, ridge$lambda1_seq)
    expect_equal(m$coef, ridge$coef, tolerance = 1e-8)
  }
  # SNP 1 is constant in outer fold 1's training samples, so it plays no part
  nested <- cd_pred(fit(0, cv_mode = "nested"))
  expect_true(all(is.finite(nested)))
  d$X <- d$X[, -1]
  expect_equal(nested[d$folds == 1, ],
               cd_pred(fit(0, cv_mode = "nested"))[d$folds == 1, ])
  expect_gt(stats::sd(nested[d$folds == 1, 1]), 0)
})

test_that("without a similarity matrix one graph penalty is fitted", {
  d <- cd_cv_fixture()
  real <- .cd_path
  calls <- 0
  local_mocked_bindings(.cd_path = function(...) {
    calls <<- calls + 1
    real(...)
  })
  m <- multivariate_graph_reg(d$X, d$Y, nlambda = 4, folds = d$folds)
  expect_identical(calls, 3)
  expect_identical(dim(m$cv_results), c(4L, 5L))
  expect_length(m$lambda_graph_seq, 5)
  expect_true(all(m$cv_results == m$cv_results[, 1]))
})

test_that("a node without edges, or a missing graph, has a zero Laplacian", {
  S <- matrix(0, 3, 3)
  S[1, 2] <- S[2, 1] <- .5
  expect_equal(.compute_laplacian(S, normalize = TRUE),
               matrix(c(1, -1, 0, -1, 1, 0, 0, 0, 0), 3))
  expect_identical(.compute_laplacian(matrix(0, 1, 1), normalize = TRUE),
                   matrix(0, 1, 1))

  d <- cd_cv_fixture()
  fit <- function(...) {
    multivariate_graph_reg(d$X, d$Y, ..., lambda1 = .1, folds = d$folds)
  }
  # the isolated transcript is fitted as if there were no graph
  graph <- fit(S, lambda_graph = 5, normalize_laplacian = TRUE)
  none <- fit(lambda_graph = 5)
  expect_equal(graph$coef[, 3], none$coef[, 3], tolerance = 1e-3)
  expect_gt(max(abs(graph$coef[, 1:2] - none$coef[, 1:2])), .01)

  expect_identical(none$laplacian, matrix(0, 3, 3))
  tuned <- fit(nlambda_graph = 4)
  expect_identical(tuned$laplacian, matrix(0, 3, 3))
  expect_identical(dim(tuned$cv_results), c(1L, 4L))
  expect_equal(tuned$lambda_graph_seq, c(0, 10^seq(-2, 1, length.out = 3)))
})

test_that("invalid arguments are refused before any fit", {
  d <- cd_cv_fixture()
  X <- d$X
  Y <- d$Y
  for (bad in list(NA, -.1, 1.1, NULL, c(.1, .2), "a")) {
    expect_error(multivariate_sgl(X, Y, alpha = bad), "alpha must be")
    expect_error(multivariate_graph_reg(X, Y, alpha = bad), "alpha must be")
  }
  for (bad in list(-1, NaN, Inf, c(.1, .2), numeric(0))) {
    expect_error(multivariate_mtlasso(X, Y, lambda = bad), "lambda must be")
    expect_error(multivariate_graph_reg(X, Y, lambda1 = bad), "lambda1 must be")
    expect_error(multivariate_graph_reg(X, Y, lambda_graph = bad), "lambda_graph must be")
  }
  expect_error(multivariate_mtlasso(X, Y, lambda_seq = c(1, -1)), "lambda_seq must be")
  expect_error(multivariate_graph_reg(X, Y, lambda_graph_seq = NA), "lambda_graph_seq must be")
  expect_error(multivariate_sgl(X, Y, nlambda = 0), "nlambda must be")
  expect_error(multivariate_sgl(X, Y, lambda_min_ratio = 0), "lambda_min_ratio must be")
  expect_error(multivariate_graph_reg(X, Y, d$S * NA), "similarity_matrix must not")
  for (fit in list(multivariate_sgl, multivariate_mtlasso, multivariate_graph_reg)) {
    expect_error(fit(X, Y[-1, ]), "one row per sample")
    expect_error(fit(X[, 0], Y), "non-empty")
    expect_error(fit(X, Y, folds = list(integer(0), 1:90)), "every fold needs")
  }
})

test_that("the compiled solver refuses inputs it cannot index", {
  X <- matrix(as.double(1:12), 4, 3)
  Y <- matrix(as.double(1:8), 4, 2)
  good <- list(X = X, Y = Y, G = crossprod(X), XtY = crossprod(X, Y),
               B0 = matrix(0, 3, 2), d = colSums(X^2) / 4, pars = c(.1, .1, .1),
               L = diag(2), maxit = 5L, tol = 1e-4, budget = Inf)
  call <- function(...) {
    a <- utils::modifyList(good, list(...))
    do.call(.Call, c("isotwas_rowcd", unname(a), PACKAGE = "isotwas"))
  }
  expect_true(all(is.finite(call()$B)))
  expect_error(call(X = X[0, ], Y = Y[0, ]), "must not be empty")
  expect_error(call(X = as.double(X)), "must be matrices")
  expect_error(call(X = X[, -1]), "B0 must be")
  expect_error(call(Y = Y[-1, ]), "Y must be")
  expect_error(call(Y = matrix(1:8, 4)), "Y must be a 4 x 2 double")
  expect_error(call(B0 = matrix(0, 4, 2)), "B0 must be")
  expect_error(call(G = diag(2)), "G must be")
  expect_error(call(XtY = as.double(good$XtY)), "XtY must be")
  expect_error(call(L = diag(3)), "L must be")
  expect_error(call(d = 1), "d must be")
  expect_error(call(d = c(1, NaN, 1)), "d must be finite")
  expect_error(call(pars = c(.1, .1)), "pars must be")
  for (bad in c(-1, NA, Inf)) {
    expect_error(call(pars = c(bad, 0, 0)), "pars must be finite")
  }
  expect_error(call(maxit = NA_integer_), "maxit")
})

test_that("rblasso refuses inputs of the wrong size in both solvers", {
  good <- list(s = diag(4), m = matrix(1, 4, 2), om = diag(2),
               nlam = matrix(.1, 4, 2), n = 10)
  call <- function(...) do.call(rblasso, utils::modifyList(good, list(...)))
  for (ref in c(FALSE, TRUE)) {
    withr::local_options(list(isotwas.mrce_reference = ref))
    expect_equal(call()$B, matrix(.9, 4, 2))
    expect_equal(call(nlam = .1)$B, matrix(.9, 4, 2))
    for (bad in list(list(s = diag(3)), list(s = matrix(1, 4, 3)),
                     list(m = matrix(1, 2, 4)), list(om = diag(3)),
                     list(om = matrix(1, 2, 3)), list(nlam = c(.1, .1)),
                     list(B0 = matrix(0, 3, 2)), list(soft = 1),
                     list(m = matrix("a", 4, 2)), list(tol = numeric(0)))) {
      expect_error(do.call(call, bad), "inconsistent dimensions")
    }
    expect_error(call(nlam = -1), "nonnegative")
    expect_error(call(maxit = NA_real_), "must be finite")
  }
})

test_that("the _cv wrappers accept an unnamed Y", {
  d <- cd_cv_fixture()
  named <- unnamed <- unname(d$Y)
  colnames(named) <- paste0("Transcript", 1:3)
  for (mode in c("plain", "nested")) {
    fits <- list(
      function(Y) multivariate_sgl_cv(d$X, Y, alpha_seq = c(.2, .8), nlambda = 4,
                                      nfolds = 3, cv_mode = mode),
      function(Y) multivariate_mtlasso_cv(d$X, Y, regularizations = "L21",
                                          nfolds = 3, cv_mode = mode))
    for (fit in fits) {
      m <- fit(unnamed)
      expect_s3_class(m, "isotwas_model")
      expect_identical(names(m$transcripts), colnames(named))
      expect_identical(m, fit(named))
    }
  }
})

test_that("the _cv wrappers stop when no candidate wins", {
  d <- cd_cv_fixture()
  expect_error(multivariate_sgl_cv(d$X, d$Y, alpha_seq = numeric(0)), "no alpha gave")
  expect_error(multivariate_mtlasso_cv(d$X, d$Y, regularizations = character(0)),
               "All regularization types failed")
  # every candidate but alpha = .8 gets a CV error that is not finite
  broken <- function(value, real) function(...) {
    m <- real(...)
    if (!identical(list(...)$alpha, .8)) m$transcripts[[1]]$predicted[1] <- value
    m
  }
  sgl <- multivariate_sgl
  mtl <- multivariate_mtlasso
  for (value in c(NaN, Inf)) {
    local_mocked_bindings(multivariate_sgl = broken(value, sgl),
                          multivariate_mtlasso = broken(value, mtl))
    expect_error(multivariate_sgl_cv(d$X, d$Y, alpha_seq = .2, nlambda = 3,
                                     nfolds = 3), "no alpha gave")
    expect_error(multivariate_mtlasso_cv(d$X, d$Y, regularizations = "L21",
                                         nfolds = 3), "no finite")
    m <- multivariate_sgl_cv(d$X, d$Y, alpha_seq = c(.2, .8), nlambda = 3, nfolds = 3)
    expect_identical(m$alpha, .8)
  }
})

test_that("serial and parallel runs agree and leave the RNG alike", {
  skip_on_os("windows")
  d <- cd_cv_fixture()
  for (fit in list(multivariate_sgl, multivariate_mtlasso, multivariate_graph_reg)) {
    run <- function(par) withr::with_seed(1, list(
      fit(d$X, d$Y, nfolds = 3, par = par, n.cores = 2), stats::runif(1)))
    expect_identical(run(TRUE), run(FALSE))
  }
})
