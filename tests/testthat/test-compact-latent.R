# Failure cases of the sPLS, stacking and BLUP solvers, checked against
# optimality conditions, brute force or independent references.

test_that(".simplex_weights solves the simplex-constrained least squares", {
  # clipping the unconstrained solution and rescaling gives (1, 0) here
  Z <- cbind(c(1, 0, 0), c(2, 1, 0))
  y <- c(1.5, .5, 0)
  expect_equal(.simplex_weights(Z, y), c(.5, .5))

  withr::local_seed(1)
  for (r in 1:60) {
    m <- 1 + r %% 5
    n <- c(4, 40)[1 + r %% 2]
    Z <- matrix(stats::rnorm(n * m), n)
    if (m >= 3) Z[, 3] <- Z[, 1]                     # duplicate
    if (m >= 4) Z[, 4] <- (Z[, 1] + Z[, 2]) / 2      # inside the hull
    y <- drop(Z %*% stats::rnorm(m, .3)) + stats::rnorm(n)
    w <- .simplex_weights(Z, y)
    expect_true(all(w >= 0))
    expect_equal(sum(w), 1)
    # KKT: the gradient is smallest, and equal, where w > 0
    g <- drop(crossprod(Z, Z %*% w - y))
    expect_lt(max(g[w > 0]) - min(g), 1e-6 * sum(y^2))
  }
  # no point of an exhaustive grid is better
  Z <- matrix(stats::rnorm(90), 30)
  y <- drop(Z %*% c(.7, .6, -.4)) + stats::rnorm(30)
  grid <- expand.grid(a = 0:50, b = 0:50)
  grid <- t(as.matrix(subset(transform(grid, c = 50 - a - b), c >= 0))) / 50
  expect_lte(sum((y - Z %*% .simplex_weights(Z, y))^2),
             min(colSums((y - Z %*% grid)^2)) + 1e-12)
})

test_that(".simplex_weights compares errors on the scale of the best fit", {
  # a huge column must not hide the improvement from column 1 to column 2
  Z <- cbind(c(1, 1), c(0, 0), c(1e9, 1e9))
  expect_equal(.simplex_weights(Z, c(0, 0)), c(0, 1, 0))

  # column 3 and y lie between columns 1 and 2, so (1, 2) ties with a later
  # pair, at an error of 0 or of 1; the first keeps the weight
  withr::local_seed(2)
  for (r in 1:50) {
    Z <- matrix(stats::rnorm(20), 10)
    Z <- cbind(Z, Z %*% c(.4, .6))
    u <- stats::runif(1)
    y <- drop(Z[, 1:2] %*% c(u, 1 - u))
    expect_equal(.simplex_weights(Z, y), c(u, 1 - u, 0))
    expect_equal(.simplex_weights(rbind(Z, 0), c(y, 1)), c(u, 1 - u, 0))
  }
})

test_that("stacking handles single held-out rows, perfect LD and constant expression", {
  X <- sim_geno(24, 8, 2)
  X[, 2] <- X[, 1]
  Y <- cbind(sim_expr(X, 2, 3), flat = .1)
  methods <- c("multi_enet", "univariate_enet", "spls")
  # no base method falls back (.score_r2's lm() warns about the flat column)
  msgs <- testthat::capture_warnings(fit <- multivariate_stacking(
    X, Y, base_methods = methods, folds = 1:24))
  expect_false(any(grepl("stacking|sPLS", msgs)))
  W <- fit$stack_weights_matrix
  expect_true(all(W >= 0))
  expect_equal(unname(colSums(W)), rep(1, 3))
  expect_equal(fit$transcripts$flat$predicted, rep(.1, 24))
  expect_equal(nrow(fit$transcripts$flat$weights), 0)
  expect_true(all(is.finite(fit$coef)))

  # the fold fit is the spls fit to the other rows, whatever the held-out row
  Y <- Y[, 1:2]
  opt <- withr::with_seed(123, .cv_spls(X, Y, 3, 1:2, c(.1, .5, .9)))
  only <- multivariate_stacking(X, Y, base_methods = "spls", folds = 1:24)
  one <- .spls_fit(.spls_prep(X[-5, ], Y[-5, ]), opt$K.opt, opt$eta.opt)
  expect_equal(unname(sapply(only$transcripts, function(t) t$predicted[5])),
               unname(drop(X[5, ] %*% one$betahat) + one$intercept))
})

test_that("stacking reports a failed base method, serially and in parallel", {
  X <- sim_geno(40, 6, 4)
  Y <- sim_expr(X, 2, 5)
  expect_warning(multivariate_stacking(X, Y, base_methods = c("ridge", "typo")),
                 "tuning typo failed.*training mean")
  expect_error(suppressWarnings(multivariate_stacking(X, Y, base_methods = "typo")),
               "no base method")

  skip_on_os("windows")
  local_mocked_bindings(.spls_fit = function(...) stop("broken"))
  local_mocked_bindings(.cv_spls = function(...)
    list(K.opt = 1, eta.opt = .5, unconverged = 0))
  run <- function(parallel, cv_mode) {
    msgs <- testthat::capture_warnings(m <- multivariate_stacking(
      X, Y, base_methods = c("ridge", "spls"), folds = rep_len(1:3, 40),
      parallel = parallel, n.cores = 2, cv_mode = cv_mode))
    list(msgs, m$coef, lapply(m$transcripts, `[[`, "predicted"))
  }
  for (mode in c("plain", "nested")) {
    serial <- run(FALSE, mode)
    expect_match(serial[[1]], "spls failed \\(broken\\), so the training mean")
    expect_length(serial[[1]], if (mode == "nested") 2 else 1)
    expect_identical(run(TRUE, mode), serial)
  }
})

test_that("sPLS components stop where the package's break down", {
  # orthogonal SNPs and proportional responses: one component exhausts X'Y
  X <- cbind(rep(c(-1, 1), 8), rep(c(-1, -1, 1, 1), 4), rep(c(-1, 1), each = 8))
  y <- drop(X %*% c(3, 2, 1))
  fit <- .spls_fit(.spls_prep(X, cbind(y, 2 * y)), K = 3, eta = .1)
  expect_equal(fit$betahat, cbind(3:1, 2 * 3:1), ignore_attr = TRUE)

  # perfect LD: two independent SNPs, so two components at most. The fit
  # predicts as least squares does, with the weight shared by the copies.
  Xi <- sim_geno(50, 2, 6)
  Y <- sim_expr(Xi, 3, 7, n_causal = 2)
  dup <- .spls_fit(.spls_prep(Xi[, c(1, 2, 1, 2)], Y), K = 3, eta = 0)$betahat
  expect_equal(dup[1:2, ], dup[3:4, ])
  expect_equal(2 * dup[1:2, ], coef(stats::lm(Y ~ Xi))[-1, ], ignore_attr = TRUE)

})

test_that("full rank coefficients match pls", {
  skip_if_not_installed("pls")
  withr::local_seed(27)
  X <- scale(sim_geno(60, 12, 8), scale = FALSE)
  Y <- scale(sim_expr(X, 3, 9), scale = FALSE)
  expect_equal(.simpls_coef(X, Y, crossprod(X, Y), 3),
               pls::simpls.fit(X, Y, 3)$coefficients[, , 3], ignore_attr = TRUE)
})

test_that("sPLS ignores constant SNPs and responses, and the scale of Y", {
  X <- sim_geno(60, 10, 10)
  Y <- sim_expr(X, 3, 11)
  fit <- function(X, Y) .spls_fit(.spls_prep(X, Y), K = 2, eta = .3)
  ref <- fit(X, Y)
  # most of X'Y is 0, so its median is too
  padded <- fit(cbind(X, matrix(.1, 60, 40)), Y)
  expect_equal(padded$betahat[1:10, ], ref$betahat)
  expect_true(all(padded$betahat[-(1:10), ] == 0))
  expect_equal(fit(X, Y * 1e-8)$betahat, ref$betahat * 1e-8)

  null <- fit(X, matrix(.1, 60, 2))
  expect_true(all(null$betahat == 0))
  expect_equal(null$intercept, c(.1, .1))
  # a constant first response does not make later components forget SNPs
  expect_equal(fit(X, cbind(.1, Y))$betahat[, -1], ref$betahat)
})

test_that(".cv_spls chooses among the (K, eta) pairs at the minimum", {
  # held-out errors depend on (K, eta) through the mocked fits alone
  err <- rbind(c(1, 2), c(3, 1), c(2, 2))
  local_mocked_bindings(.spls_fit = function(prep, K, eta) list(
    betamat = lapply(1:K, function(k) matrix(sqrt(err[eta * 10, k]))),
    unconverged = 0))
  X <- matrix(rep(c(-1, 1), 6))
  Y <- matrix(0, 12)
  opt <- .cv_spls(X, Y, K = 1:2, eta = c(.1, .2, .3),
                  foldid = rep(1:3, each = 4))
  # taking the smallest K and the largest eta separately gives (1, .2)
  expect_equal(c(opt$K.opt, opt$eta.opt), c(1, .1))
})

test_that("a slow sPLS search is not taken for a cycle", {
  # median .001, so the tolerance is 1e-10; the second SNP decays over 76 steps
  Z <- rbind(diag(c(1, .93)), matrix(.001, 6, 2))
  expect_error(.spls_dv(Z, 0, maxstep = 0), "maxstep")
  expect_true(.spls_dv(Z, 0)$converged)
  expect_false(.spls_dv(Z, 0, maxstep = 70)$converged)

  # A damped oscillation returns close to step 2 before it settles.
  steps <- c(-3, 2, -2, 1.5, 0, 0) * 1e-6
  i <- 0
  local_mocked_bindings(.spls_ust = function(b, eta) {
    i <<- i + 1
    c(1, steps[i], rep(0, 6))
  })
  expect_true(.spls_dv(Z, 0)$converged)
})

test_that("a small first sPLS iterate is not convergence", {
  # the start nearly cancels the leading SNPs, so the first iterate is below
  # the tolerance (the median is 0) and still selects SNPs 3 and 4
  Z <- rbind(c(1, 0), c(-1 + 3e-9, 0), c(0, .005), c(0, .005), matrix(0, 6, 2))
  first <- .spls_dv(Z, .1, maxstep = 1)
  expect_lt(max(abs(first$c)), 1e-4)
  expect_false(first$converged)
  dv <- .spls_dv(Z, .1)
  expect_true(dv$converged)
  expect_equal(which(dv$c != 0), 1:2)
})

test_that("a cycling sPLS search stops early, unconverged", {
  calls <- 0
  local_mocked_bindings(.spls_ust = function(b, eta) {
    calls <<- calls + 1
    if (calls %% 2 == 1) c(1, 0) else c(0, 1)
  })
  expect_false(.spls_dv(diag(2), .5)$converged)
  expect_lt(calls, 10)
})

test_that("unconverged sPLS searches warn alike serially, in parallel and nested", {
  Z <- crossprod(sim_geno(60, 10, 12), sim_expr(sim_geno(60, 10, 12), 3, 13))
  expect_true(.spls_dv(Z, .5)$converged)
  expect_false(.spls_dv(Z, .5, maxstep = 1)$converged)
  # the usual start, all ones, is orthogonal to the columns of this X'Y
  expect_equal(.spls_dv(cbind(c(1, -1), c(2, -2)), .5)$c != 0, c(TRUE, TRUE))

  skip_on_os("windows")
  X <- sim_geno(45, 6, 14)
  Y <- sim_expr(X, 2, 15)
  dv <- .spls_dv
  local_mocked_bindings(.spls_dv = function(Z, eta) dv(Z, eta, maxstep = 1))
  for (mode in c("plain", "nested")) {
    msgs <- lapply(c(FALSE, TRUE), function(par) testthat::capture_warnings(
      multivariate_spls(X, Y, par = par, n.cores = 2, seed = 1,
                        folds = rep_len(1:3, 45), cv_mode = mode)))
    expect_match(msgs[[1]], "cycled or ran out", all = TRUE)
    expect_identical(msgs[[1]], msgs[[2]])
  }
})

test_that("multivariate_spls predicts single held-out rows from the other rows", {
  X <- cbind(sim_geno(30, 2, 16), rare = c(1, rep(0, 29)))
  Y <- sim_expr(X, 3, 17, n_causal = 2)
  res <- multivariate_spls(X, Y, par = FALSE, seed = 1, folds = 1:30)
  pred <- sapply(res$transcripts, `[[`, "predicted")
  expect_true(all(is.finite(pred)))
  expect_equal(dim(res$coef), c(3L, 3L))
  opt <- withr::with_seed(1, .cv_spls(X, Y, 30, 1:3, seq(.1, .9, .1)))
  one <- .spls_fit(.spls_prep(X[-7, ], Y[-7, ]), opt$K.opt, opt$eta.opt)
  expect_equal(unname(pred[7, ]),
               unname(drop(X[7, ] %*% one$betahat) + one$intercept))
})

test_that("multivariate_spls tunes the final fit on its scoring folds", {
  withr::local_preserve_seed()
  set.seed(1)
  X <- matrix(stats::rnorm(1200), 60)
  Y <- X[, 1:2] + matrix(stats::rnorm(120), 60) * 2
  f <- rep(1:3, each = 20)
  direct <- function(foldid) {
    opt <- .cv_spls(X, Y, K = 1:2, eta = seq(.1, .9, .1), foldid = foldid)
    .spls_fit(.spls_prep(X, Y), opt$K.opt, opt$eta.opt)$betahat
  }
  # tuning on a separate random split gives other coefficients here
  other <- withr::with_seed(1, .cv_spls(X, Y, 3, 1:2, seq(.1, .9, .1)))
  other <- .spls_fit(.spls_prep(X, Y), other$K.opt, other$eta.opt)$betahat
  expect_gt(max(abs(other - direct(f))), .1)

  drawn <- .isotwas_folds(60, 3, 1)
  for (mode in c("plain", "nested")) {
    run <- function(folds) {
      m <- multivariate_spls(X, Y, nfolds = 3, par = FALSE, seed = 1,
                             folds = folds, cv_mode = mode)
      list(model = m, rng = .Random.seed)
    }
    supplied <- run(f)
    expect_equal(supplied$model$coef, direct(f), ignore_attr = TRUE)
    generated <- run(NULL)
    expect_equal(generated$model$coef, direct(drawn$foldid), ignore_attr = TRUE)
    expect_identical(generated, run(drawn$train))
    expect_identical(generated$rng, supplied$rng)
  }
})

test_that("nested folds leave out SNPs by their values, not their sd", {
  folds <- rep_len(1:3, 45)
  # rare is constant without fold 1; the sd of small underflows to 0
  X <- cbind(sim_geno(45, 3, 32), rare = .1, small = 1e-170 * rep_len(0:1, 45))
  X[1, "rare"] <- 1
  expect_identical(stats::sd(X[, "small"]), 0)
  Y <- sim_expr(X[, 1:3], 2, 33, n_causal = 2)
  seen <- list()
  refit <- function(X, Y, folds, seed) {
    seen[[length(seen) + 1]] <<- colnames(X)
    matrix(0, ncol(X), ncol(Y))
  }
  .nested_cv_pred(X, Y, lapply(1:3, function(k) which(folds != k)), refit, 1)
  expect_identical(seen, list(colnames(X)[-4], colnames(X), colnames(X)))
})

test_that("multivariate_spls names unnamed SNPs and returns typed empty weights", {
  X <- unname(sim_geno(45, 4, 28))
  Y <- sim_expr(X, 2, 29, n_causal = 2)
  folds <- rep_len(1:3, 45)
  for (mode in c("plain", "nested")) {
    run <- function(X) multivariate_spls(X, Y, par = FALSE, seed = 1,
                                         folds = folds, cv_mode = mode)
    # names follow the input columns, not those left after filtering
    expect_identical(rownames(run(cbind(1, X))$coef), paste0("SNP", 2:5))

    for (names in list(NULL, paste0("rs", 1:4))) {
      flat <- matrix(1, 45, 4, dimnames = list(NULL, names))
      expect_no_warning(res <- run(flat))
      expect_identical(dim(res$coef), c(0L, 2L))
      expect_identical(res$summary$pvalue, c(1, 1))
      expect_identical(res$summary$r2, c(0, 0))
      for (j in 1:2) {
        tx <- res$transcripts[[j]]
        expect_identical(tx$weights,
                         tibble::tibble(SNP = character(), Weight = numeric()))
        expect_identical(tx$pvalue, 1)
        expect_equal(tx$predicted, vapply(folds, function(k)
          mean(Y[folds != k, j]), 0), ignore_attr = TRUE)
      }
    }
  }
})

test_that("n.cores = NULL runs serially with parallel requested", {
  X <- sim_geno(45, 6, 30)
  Y <- sim_expr(X, 2, 31)
  folds <- rep_len(1:3, 45)
  for (mode in c("plain", "nested")) {
    stack <- function(...) multivariate_stacking(
      X, Y, base_methods = c("ridge", "lasso"), folds = folds, cv_mode = mode, ...)
    expect_identical(stack(parallel = TRUE, n.cores = NULL), stack())
    enet <- function(cores) univariate_elasticnet(
      X, Y, Omega = diag(2), verbose = FALSE, par = TRUE, n.cores = cores,
      seed = 1, folds = folds, cv_mode = mode)
    expect_identical(enet(NULL), enet(1))
  }
})

test_that("nested folds report warnings and failures alike serially and in parallel", {
  X <- sim_geno(45, 4, 19)
  Y <- sim_expr(X, 2, 20, n_causal = 2)
  one <- X[, 1, drop = FALSE]
  train <- lapply(1:3, function(k) which(rep_len(1:3, 45) != k))
  run <- function(refit, X, par = FALSE) {
    msgs <- testthat::capture_warnings(pred <- tryCatch(
      .nested_cv_pred(X, Y, train, refit, 1, par = par, n.cores = 2),
      error = conditionMessage))
    list(msgs, pred)
  }
  noisy <- function(X, Y, folds, seed, rows) {
    warning("shared")
    if (1 %in% rows) warning("holds row 1")
    matrix(0, ncol(X), ncol(Y))
  }
  expect_equal(run(noisy, X)[[1]],
               paste("nested cross-validation:", c("shared", "holds row 1")))

  # with a single SNP every failure but glmnet's own is an error
  broken <- function(X, Y, folds, seed) {
    warning("the reason")
    stop("broken")
  }
  expect_match(run(broken, one)[[2]], "fold 1: broken; warning: the reason")
  enet <- function(X, Y, folds, seed) coef(glmnet::glmnet(X, Y[, 1]))
  res <- run(enet, one)
  expect_match(res[[1]], "only one SNP varies.*training mean")
  expect_equal(res[[2]][-train[[1]], 1], rep(mean(Y[train[[1]], 1]), 15))

  # one SNP's coefficients as a vector over responses, as MRCE returns them
  vec <- function(X, Y, folds, seed) coef(stats::lm(Y ~ X))[2, ]
  B <- coef(stats::lm(Y[train[[2]], ] ~ one[train[[2]], ]))
  expect_equal(run(vec, one)[[2]][-train[[2]], ],
               cbind(1, one[-train[[2]], ]) %*% B, ignore_attr = TRUE)

  skip_on_os("windows")
  expect_identical(run(noisy, X, TRUE), run(noisy, X))
  expect_identical(run(enet, one, TRUE), run(enet, one))
  expect_match(run(broken, one, TRUE)[[2]], "fold 1: broken; warning: the reason")
})

test_that("nested stacking falls back in a fold with one SNP only for glmnet", {
  folds <- rep_len(1:3, 60)
  X <- cbind(sim_geno(60, 1, 21), rare = 0)
  X[which(folds == 1)[1:2], "rare"] <- 1
  Y <- sim_expr(X, 2, 22, n_causal = 2)
  run <- function(...) suppressWarnings(multivariate_stacking(
    X, Y, folds = folds, cv_mode = "nested", ...))$transcripts[[1]]$predicted
  expect_equal(run()[folds == 1], rep(mean(Y[folds != 1, 1]), 20))

  cv <- .cv_spls
  local_mocked_bindings(.cv_spls = function(x, ...)
    if (ncol(x) == 1) stop("broken") else cv(x, ...))
  expect_error(run(base_methods = "spls"),
               "fold 1.*tuning spls failed \\(broken\\)")
})

test_that("repeated base methods do not enlarge the simplex search", {
  withr::local_seed(23)
  Z <- matrix(stats::rnorm(60), 20)
  y <- stats::rnorm(20)
  # 2^30 subsets if repeats counted
  expect_equal(.simplex_weights(Z[, rep(1:3, 10)], y),
               c(.simplex_weights(Z, y), numeric(27)))
})

test_that("sPLS does not fit a covariance that is rounding error", {
  X <- sim_geno(60, 10, 24)
  Y <- 5 + stats::resid(stats::lm(sim_expr(X, 3, 25) ~ X))
  expect_true(any(crossprod(scale(X, scale = FALSE), Y) != 0))
  fit <- .spls_fit(.spls_prep(X, Y), K = 3, eta = .3)
  expect_true(all(fit$betahat == 0))
  expect_length(fit$A, 0)
})

test_that("BLUP finds the global REML optimum in both spectral branches", {
  # REML by determinants, sharing no code with .blup_lambda()
  reml <- function(lambda, X, y) {
    n <- length(y)
    H <- tcrossprod(X) + diag(lambda, n)
    Hi <- solve(H)
    s <- sum(Hi)
    rss <- drop(t(y) %*% Hi %*% y) - sum(Hi %*% y)^2 / s
    (n - 1) * log(rss) + c(determinant(H)$modulus) + log(s)
  }
  ridge <- function(lambda, X, y) {
    Xc <- scale(X, scale = FALSE)
    drop(crossprod(Xc, solve(tcrossprod(Xc) + diag(lambda, nrow(X)), y - mean(y))))
  }
  # X with eigenvalues d2 of XX', and y with squared projections w on its
  # eigenvectors and tail outside them. One optimize() over the whole range
  # stops at lambda = 1e9 on both, 2.3 and 3.6 above the minimum.
  cases <- list(
    list(n = 10, m = 6, d2 = c(1e4, 1e3, 100, 1, .001, .001),
         w = c(.001, 1e3, 1e4, 100, .01, 1e3), tail = .1),
    list(n = 7, m = 10, d2 = c(1e4, 1e4, 1e3, 10, .001, .001),
         w = c(100, 1, 1e3, 10, 10, 1), tail = 0))
  grid <- 10^seq(-6, 6, length.out = 300)
  withr::local_seed(1)
  for (s in cases) {
    U <- qr.Q(qr(cbind(1, matrix(stats::rnorm(s$n * 7), s$n)[, seq_len(min(s$n - 1, 7))])))
    V <- qr.Q(qr(matrix(stats::rnorm(s$m * 6), s$m)))
    X <- U[, 2:7] %*% (sqrt(s$d2) * t(V))
    y <- drop(U[, 2:7] %*% sqrt(s$w)) + 3
    if (s$tail > 0) y <- y + sqrt(s$tail) * U[, 8]
    best <- grid[which.min(vapply(grid, reml, 0, X, y))]
    best <- stats::optimize(reml, best * c(.9, 1.1), X, y, tol = 1e-7 * best)$minimum
    expect_equal(drop(.blup_fit(y, X)$weights), ridge(best, X, y),
                 tolerance = 1e-4)
    expect_true(best > .1 && best < 100)
  }

  # the end of the range is the optimum, and an interior valley a trap
  d2 <- c(1e4, 1e-3)
  lambda <- .blup_lambda(c(1e4, 1e-3), d2, tail = 0, n_tail = 0)
  f <- function(l) 2 * log(sum(c(1e4, 1e-3) / (d2 + l))) + sum(log(d2 + l))
  expect_lte(f(lambda), min(vapply(10^seq(-9, 9, .05), f, 0)) + 1e-9)
})

test_that("a constant response has BLUP weights of exactly 0", {
  for (dims in list(c(30, 10), c(10, 30))) {
    X <- sim_geno(dims[1], dims[2], 18)
    fit <- .blup_fit(cbind(rep(.1, dims[1]), X[, 1]), X)
    expect_identical(fit$weights[, 1], rep(0, dims[2]))
    expect_identical(fit$intercept[1], .1)
    expect_true(any(fit$weights[, 2] != 0))
  }
})
