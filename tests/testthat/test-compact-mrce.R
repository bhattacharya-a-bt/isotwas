# MRCE estimates each Omega from the rows of the fit that uses it, and stays
# finite when a SNP or transcript is constant.

mrce_data <- function(n = 60, p = 12, q = 3, R = 3) {
  X <- sim_geno(n, p, 501)
  Y <- sim_expr(X, q, 502)
  # a signal in every transcript, and correlated errors for Omega to couple
  Y <- Y + X[, 6] + withr::with_seed(503, stats::rnorm(n))
  list(X = X, Y = Y, id = rep(seq_len(n), R), folds = rep_len(1:3, n),
       Y.rep = Y[rep(seq_len(n), R), ] +
         withr::with_seed(504, matrix(stats::rnorm(n * R * q, sd = .5), n * R)))
}

# New expression for the samples of fold 1, in Y and its replicates
perturb <- function(d) {
  held <- which(d$folds == 1)
  d$Y[held, ] <- withr::with_seed(505, 5 * stats::rnorm(length(held) * ncol(d$Y)))
  rep_held <- d$id %in% held
  d$Y.rep[rep_held, ] <- withr::with_seed(
    506, 5 * stats::rnorm(sum(rep_held) * ncol(d$Y)))
  d
}

fit_mrce <- function(d, ...) {
  compute_mrce(d$X, d$Y, nlambda = 5, tol.in = 1e-6, maxit.in = 1000,
               verbose = FALSE, seed = 1, folds = d$folds, ...)
}

run_driver <- function(d, ...) {
  compute_isotwas(d$X, d$Y, Y.rep = d$Y.rep, id = d$id, omega_nlambda = 3,
                  predict_nlambda = 5, run_all = FALSE, verbose = FALSE,
                  seed = 1, folds = d$folds, return_all = TRUE, ...)
}

preds <- function(m) sapply(m$transcripts, function(t) as.numeric(t$predicted))

test_that("an Omega path depends on its training rows and their replicates only", {
  d <- mrce_data()
  d2 <- perturb(d)
  tr <- which(d$folds != 1)
  for (m in c("mean", "replicates", "residuals")) {
    paths <- function(d) .omega_paths(d$X, d$Y, d$Y.rep, d$id, m, 3)
    a <- paths(d)
    b <- paths(d2)
    expect_identical(a(tr), b(tr), info = m)
    expect_false(identical(a(seq_len(60)), b(seq_len(60))), info = m)
    expect_identical(a(seq_len(60)),
                     compute_omega(d$Y, d$Y.rep, 3, d$id, m, 3)$icov, info = m)
  }
})

test_that("bootstrap draws and named replicates map to the right rows", {
  d <- mrce_data(n = 20)
  draws <- c(3, 3, 3, 7, 1, 9, 12, 12, 15, 20)
  # each draw is a sample of its own, with all of its replicates
  explicit <- compute_omega(
    d$Y[draws, ], d$Y.rep[unlist(lapply(draws, function(i) which(d$id == i))), ],
    3, rep(seq_along(draws), each = 3), "residuals", 3)$icov
  by_row <- .omega_paths(d$X, d$Y, d$Y.rep, d$id, "residuals", 3)
  expect_equal(by_row(draws), explicit, tolerance = 1e-8)

  # replicates in another order, matched by name
  o <- withr::with_seed(1, sample(length(d$id)))
  Y <- d$Y
  rownames(Y) <- paste0("S", seq_len(20))
  by_name <- .omega_paths(d$X, Y, d$Y.rep[o, ], paste0("S", d$id)[o],
                          "residuals", 3)
  expect_equal(by_name(1:12), by_row(1:12), tolerance = 1e-8)
  expect_error(.omega_paths(d$X, Y, d$Y.rep, sub("S1$", "S99", paste0("S", d$id)),
                            "residuals", 3), "id must match")
})

test_that("an ambiguous replicate mapping is refused", {
  d <- mrce_data(n = 20)
  paths <- function(names_Y = NULL, names_X = NULL, id = d$id, Y.rep = d$Y.rep) {
    rownames(d$Y) <- names_Y
    rownames(d$X) <- names_X
    .omega_paths(d$X, d$Y, Y.rep, id, "replicates", 3)
  }
  S <- paste0("S", 1:20)
  expected <- paths()(1:12)
  # row names that agree with the row numbers, or that id does not use
  expect_identical(paths(1:20)(1:12), expected)
  expect_identical(paths(rep("S1", 20))(1:12), expected)
  expect_identical(paths(S, S, factor(S[d$id], S))(1:12), expected)

  expect_error(paths(20:1), "id must match")                # name or number?
  expect_error(paths(2:21), "id must match")                # a filtered table
  expect_error(paths(S, rev(S), S[d$id]), "id must match")  # X and Y disagree
  expect_error(paths(c(S[-20], "S1"), id = S[d$id]), "id must match")
  expect_error(paths(id = replace(d$id, d$id == 2, 3)), "id must match")
  expect_error(paths(id = replace(d$id, d$id == 2, NA)), "id must match")
  # unknown ids are not matched by order of appearance
  expect_error(paths(id = S[d$id]), "id must match")
  expect_error(paths(id = d$id + 100), "id must match")
  # a named sample without replicates
  expect_error(paths(S, id = S[replace(d$id, d$id == 2, 3)]), "id must match")
  expect_error(paths(Y.rep = d$Y.rep[, -1]), "columns of Y")
  expect_error(paths(Y.rep = d$Y.rep[, 3:1]), "columns of Y")
})

test_that("unusable replicates fail mrce_lasso and not the other methods", {
  d <- mrce_data()
  d$id <- paste0("unknown", d$id)
  res <- run_driver(d, method = c("mrce_lasso", "sgl"), sgl_nlambda = 3)
  expect_identical(names(res$comparison), c("Transcript", "sgl"))
  expect_match(res$failed_methods$message, "id must match")
  expect_error(run_driver(d, method = "mrce_lasso"), "id must match")
})

test_that("MRCE labels the transcripts of an unnamed Y as other methods do", {
  d <- mrce_data()
  run <- function(...) {
    run_driver(d, method = c("mrce_lasso", "sgl"), sgl_nlambda = 3, ...)
  }
  named <- run()
  colnames(d$Y) <- NULL
  for (tx in list(NULL, c("a", "b", "c"))) {
    res <- run(tx_names = tx)
    labels <- if (is.null(tx)) paste0("Transcript_", 1:3) else tx
    expect_identical(nrow(res$failed_methods), 0L)
    for (m in c(res$method_results, list(res$best_models))) {
      expect_identical(names(m$transcripts), labels)
    }
    expect_equal(res$comparison[-1], named$comparison[-1])
  }
  expect_identical(names(fit_mrce(d, Omega = diag(3))$transcripts),
                   paste0("Transcript_", 1:3))
})

test_that("transcript names that are ambiguous or disagree are refused", {
  d <- mrce_data()
  run <- function(...) run_driver(d, method = "sgl", sgl_nlambda = 3, ...)
  tx <- c("t1", "t2", "t3")
  colnames(d$Y) <- tx
  expect_identical(run(tx_names = tx)$comparison$Transcript, tx)
  expect_error(run(tx_names = rev(tx)), "must match the column names")
  expect_error(run(tx_names = c("a", "b", "c")), "must match the column names")
  bad <- list(tx[c(1, 1, 2)], tx[-1], replace(tx, 2, NA))
  for (b in bad) expect_error(run(tx_names = b), "must be unique")
  colnames(d$Y) <- tx[c(1, 1, 2)]
  expect_error(run(), "must be unique")
  colnames(d$Y) <- NULL
  for (b in bad) expect_error(run(tx_names = b), "must be unique")
})

test_that("MRCE refuses missing and infinite values", {
  d <- mrce_data()
  for (v in c("X", "Y")) {
    for (value in c(NA, NaN, Inf, -Inf)) {
      bad <- d
      bad[[v]][2, 1] <- value
      msg <- paste(v, "has", if (is.na(value)) "missing" else "infinite", "values")
      expect_error(fit_mrce(bad, Omega = diag(3)), msg)
      expect_error(compute_fixed(bad$X, bad$Y, .05, diag(3), 1e-6, 100, TRUE), msg)
      expect_error(run_driver(bad, method = "mrce_lasso"), msg)
    }
  }
})

test_that("MRCE refuses a nonnumeric, nonfinite or asymmetric Omega", {
  d <- mrce_data()
  fixed <- function(Om) compute_fixed(d$X, d$Y, .05, Om, 1e-6, 100, TRUE)
  provided <- function(Om) {
    fit_mrce(d, lambda = .05, omega_provider = function(r) Om)
  }
  with_entry <- function(value, Om = diag(3)) {
    Om[2, 3] <- value
    Om
  }
  bad <- list(numeric = matrix("1", 3, 3), numeric = diag(3) == 1,
              symmetric = with_entry(.5), symmetric = with_entry(1e-6),
              # small beside another transcript's precision, or huge
              symmetric = with_entry(.5, diag(c(1e12, 1, 1))),
              symmetric = 1e308 * (with_entry(1) - t(with_entry(1))))
  for (v in c(NA, NaN, Inf, -Inf)) {
    bad <- c(bad, list("missing or infinite" = with_entry(v)))
  }
  for (i in seq_along(bad)) {
    expect_error(fixed(bad[[i]]), names(bad)[i])
    expect_error(provided(bad[[i]]), names(bad)[i])
  }
  # invalid for some training sets only
  expect_error(fit_mrce(d, omega_provider = function(r) {
    if (1 %in% r) diag(3) else with_entry(.5)
  }), "symmetric")
})

test_that("roundoff in Omega is averaged out and a symmetric one is kept", {
  d <- mrce_data()
  m <- .mrce_moments(d$X, d$Y)
  Om <- solve(stats::cov(d$Y))
  Om <- (Om + t(Om)) / 2
  expect_identical(.mrce_problem(m, Om)$Omega, Om)
  off <- Om
  off[1, 2] <- off[1, 2] * (1 + 1e-12)
  # doubling the largest entry of the second overflows
  for (s in c(1, 1.5e308 / max(abs(off)))) {
    got <- .mrce_problem(m, s * off)$Omega
    expect_true(all(is.finite(got)))
    expect_identical(got, t(got))
    expect_equal(got / s, Om, tolerance = 1e-10)
  }
  # nearly collinear transcripts on different scales
  Z <- withr::with_seed(507, matrix(stats::rnorm(180), 60))
  Z[, 2] <- Z[, 1] + 1e-3 * Z[, 2]
  raw <- solve(stats::cov(Z %*% diag(c(1, 1e3, 1e-3))))
  expect_false(identical(raw, t(raw)))
  got <- .mrce_problem(m, raw)$Omega
  expect_identical(got, t(got))

  fixed <- function(Om) compute_fixed(d$X, d$Y, .05, Om, 1e-6, 1000, TRUE)$Bhat
  provided <- function(Om) preds(fit_mrce(d, omega_provider = function(r) Om))
  expect_equal(fixed(off), fixed(Om), tolerance = 1e-8)
  expect_equal(provided(off), provided(Om), tolerance = 1e-8)
})

test_that("compute_mrce takes exactly one of Omega and omega_provider", {
  d <- mrce_data()
  provider <- function(rows) diag(3)
  expect_error(fit_mrce(d), "exactly one")
  expect_error(fit_mrce(d, Omega = diag(3), omega_provider = provider),
               "exactly one")
  expect_identical(preds(fit_mrce(d, omega_provider = provider)),
                   preds(fit_mrce(d, Omega = diag(3))))
})

test_that("a model whose scores are all NA prints without warnings", {
  tx <- create_transcript_model("t1", data.frame(SNP = character(), Weight = numeric()),
                                NA_real_, NA_real_, numeric(5))
  m <- create_isotwas_model("best", list(t1 = tx), 5, 1)
  expect_no_warning(out <- capture.output(print(m)))
  expect_true(any(grepl("R2 range: [NA, NA]", out, fixed = TRUE)))
})

test_that("held-out expression does not reach MRCE's fold predictions", {
  d <- mrce_data()
  d2 <- perturb(d)
  held <- d$folds == 1
  nested <- function(d) {
    preds(run_driver(d, method = "mrce_lasso", cv_mode = "nested")$method_results[[1]])
  }
  expect_identical(nested(d)[held, ], nested(d2)[held, ])
  # plain CV chooses lambda on all folds, so hold lambda and Omega's position
  plain <- function(d) {
    path <- .omega_paths(d$X, d$Y, d$Y.rep, d$id, "replicates", 3)
    preds(fit_mrce(d, lambda = .05, omega_provider = function(r) path(r)[[3]]))
  }
  expect_identical(plain(d)[held, ], plain(d2)[held, ])
})

test_that("each training set's path is estimated once for all candidates", {
  d <- mrce_data()
  real <- compute_omega
  sizes <- integer(0)
  local_mocked_bindings(compute_omega = function(Y, ...) {
    sizes <<- c(sizes, nrow(Y))
    real(Y, ...)
  })
  run_driver(d, method = "mrce_lasso")
  expect_length(sizes, 1 + 3)
  sizes <- integer(0)
  run_driver(d, method = "mrce_lasso", cv_mode = "nested")
  expect_length(sizes, 1 + 3 + 3 * 3)
})

test_that("a NULL lambda is relative to each fit and a given one absolute", {
  d <- mrce_data()
  Om <- solve(stats::cov(d$Y))
  # (c * Omega, c * lambda) has the solution of (Omega, lambda)
  scaled <- function(r) if (length(r) < nrow(d$Y)) 10 * Om else Om
  auto <- fit_mrce(d, Omega = Om)
  expect_equal(preds(fit_mrce(d, omega_provider = scaled)), preds(auto),
               tolerance = 1e-8)
  fixed <- fit_mrce(d, lambda = .05, Omega = Om)
  expect_identical(fixed$lambda, .05)
  expect_false(isTRUE(all.equal(
    preds(fit_mrce(d, lambda = .05, omega_provider = scaled)), preds(fixed))))
})

test_that("both solvers give constant SNPs and responses zero weight", {
  d <- mrce_data()
  Om <- solve(stats::cov(d$Y))
  X <- d$X
  X[, 4] <- 1
  X[, 5] <- .1
  Y <- d$Y
  Y[, 2] <- .1
  fixed <- function(X, Y, lam, Om) compute_fixed(X, Y, lam, Om, 1e-14, 5000, TRUE)$Bhat
  # zero curvature reaches the native code here
  S <- crossprod(scale(d$X, scale = FALSE))
  M <- crossprod(scale(d$X, scale = FALSE), d$Y) %*% Om
  S[4, ] <- S[, 4] <- 0
  for (ref in c(FALSE, TRUE)) {
    withr::local_options(list(isotwas.mrce_reference = ref))
    for (lam in c(0, .02)) {
      B <- fixed(X, Y, lam, Om)
      expect_true(all(is.finite(B)))
      expect_true(all(B[4:5, ] == 0) && all(B[, 2] == 0))
      # holding the constant response at zero leaves the others' own problem
      expect_equal(B[-(4:5), -2], fixed(X[, -(4:5)], Y[, -2], lam, Om[-2, -2]))
    }
    B <- rblasso(S, M, Om, matrix(1, 12, 3), 60, B0 = matrix(.1, 12, 3))$B
    expect_true(all(is.finite(B)) && all(B[4, ] == 0))
  }
  # and that problem is MRCE's with an unaffordable penalty on the constant one
  L <- matrix(.02, 12, 3)
  L[, 2] <- 1e6
  ours <- fixed(d$X, Y, .02, Om)
  Xc <- scale(d$X, scale = FALSE)
  Yc <- cbind(scale(d$Y[, 1], scale = FALSE), 0, scale(d$Y[, 3], scale = FALSE))
  solve_full <- function(L) {
    rblasso(crossprod(Xc), crossprod(Xc, Yc) %*% Om, Om, 60 * L, 60,
            tol = 1e-14, maxit = 5000)$B
  }
  # coefficients settle to about the square root of the objective's tolerance
  expect_equal(ours, solve_full(L), tolerance = 1e-5)
  # without the restriction, Omega would give the constant response weights
  expect_true(any(solve_full(.02 + 0 * L)[, 2] != 0))
})

test_that("the solvers reject inputs of the wrong size", {
  S <- diag(4)
  expect_error(compute_fixed_precomputed(S, matrix(1, 3, 2), 1, 10, 4, 2, .1,
                                         diag(2), 1e-3, 10, TRUE,
                                         mx = numeric(4), my = numeric(2)),
               "must match")
  expect_error(.Call("isotwas_blasso_fast", matrix(0, 4, 2), S, matrix(1, 3, 2),
                     diag(2), matrix(1, 4, 2), 10, 1e-3, 10L,
                     PACKAGE = "isotwas"), "inconsistent dimensions")
})

test_that("compute_fixed_precomputed validates Omega", {
  d <- mrce_data()
  m <- .mrce_moments(d$X, d$Y)
  direct <- function(Om) {
    compute_fixed_precomputed(m$xtx, m$xty %*% Om, sum(m$yty * Om), 60, 12, 3,
                              .05, Om, 1e-6, 1000, TRUE, mx = m$mx, my = m$my)
  }
  indefinite <- diag(3)
  indefinite[1, 2] <- indefinite[2, 1] <- 2
  expect_error(direct(indefinite), "positive definite")

  Om <- solve(stats::cov(d$Y))
  Om <- (Om + t(Om)) / 2
  fit <- direct(Om)
  want <- compute_fixed(d$X, d$Y, .05, Om, 1e-6, 1000, TRUE)
  expect_true(any(fit$Bhat != 0))
  expect_equal(fit, want, ignore_attr = TRUE)
})

test_that("constant columns, in all samples or one training set, are fitted around", {
  d <- mrce_data()
  d$X[, 1] <- 0
  d$X[which(d$folds == 1)[1:2], 1] <- 1   # varies in fold 1 only
  d$X[, 2] <- .1
  d$Y[d$folds != 1, 1] <- .1              # constant in fold 1's training set
  d$Y[, 2] <- .1
  d$Y[, 3] <- d$Y[, 3] + 2 * d$X[, 6]
  d$Y.rep <- d$Y[d$id, ]
  for (mode in c("plain", "nested")) {
    m <- run_driver(d, method = "mrce_lasso", cv_mode = mode)
    expect_identical(nrow(m$failed_methods), 0L)
    m <- m$method_results[[1]]
    expect_true(all(is.finite(preds(m))))
    expect_equal(preds(m)[d$folds == 1, 1:2], matrix(.1, 20, 2),
                 ignore_attr = TRUE)
    expect_identical(nrow(m$transcripts[[2]]$weights), 0L)
    expect_gt(nrow(m$transcripts[[3]]$weights), 0)
  }
  for (k in 1:2) {
    om <- compute_omega(d$Y[, 2, drop = FALSE][, rep(1, 3)], NULL, NULL, NULL, "mean", k)
    expect_identical(om$icov, rep(list(diag(3)), k))
  }
})

test_that("a fit without a usable lambda has no winner and no weights", {
  d <- mrce_data()
  # indefinite, so the objective is unbounded
  bad <- matrix(50, 3, 3)
  diag(bad) <- 1
  for (mode in c("plain", "nested")) {
    m <- fit_mrce(d, Omega = bad, lambda = c(.02, .01), cv_mode = mode)
    expect_true(is.na(m$best_lambda))
    expect_true(all(m$coef == 0) && all(m$summary$r2 == 0))
    expect_true(all(is.finite(preds(m))))
  }
  # an unusable candidate loses to a usable one, inside the folds too
  Om <- solve(stats::cov(d$Y))
  pick <- function(paths, mode) {
    .mrce_select(d$X, d$Y, function(rows) paths, length(paths), nfolds = 3,
                 folds = .as_folds(d$folds, 60), seed = 1, empty_r2 = -Inf,
                 nested = mode, r2_method = "refit", floor_r2 = FALSE,
                 par = FALSE, n.cores = 1, lambda = c(.02, .01),
                 tol.in = 1e-6, maxit.in = 1000)
  }
  for (mode in c(FALSE, TRUE)) {
    expect_identical(preds(pick(list(bad, Om), mode)), preds(pick(list(Om), mode)))
  }
  expect_true(all(preds(pick(list(bad), TRUE)) ==
                    preds(fit_mrce(d, Omega = bad, lambda = .02))))
})

test_that("an Omega that is not positive definite never reaches the solver", {
  d <- mrce_data()
  indefinite <- diag(3)             # gave finite coefficients of about 1e62
  indefinite[1, 2] <- indefinite[2, 1] <- 2
  bad <- list(indefinite, matrix(1, 3, 3), tcrossprod(c(.1, .2, .3)),
              matrix(0, 3, 3), -diag(3))
  means <- sapply(1:3, function(j) {
    vapply(d$folds, function(k) mean(d$Y[d$folds != k, j]), numeric(1))
  })
  expect_no_winner <- function(m) {
    expect_identical(m$best_lambda, NA_real_)
    expect_true(all(m$coef == 0) && all(m$summary$r2 == 0))
    expect_true(all(m$summary$n_snps_selected == 0))
  }
  for (Om in bad) {
    expect_error(compute_fixed(d$X, d$Y, .05, Om, 1e-6, 100, TRUE),
                 "positive definite")
    for (lam in list(NULL, c(.02, .01))) for (mode in c("plain", "nested")) {
      m <- fit_mrce(d, Omega = Om, lambda = lam, cv_mode = mode)
      expect_no_winner(m)
      expect_equal(preds(m), means, ignore_attr = TRUE)
    }
  }

  # only the varying transcripts' part of Omega is used
  one <- d
  one$Y[, 2] <- .1
  m <- fit_mrce(one, Omega = indefinite, lambda = .02)
  expect_identical(m$best_lambda, .02)
  expect_true(any(m$coef != 0) && all(abs(m$coef) < 10))

  # bad for one training set, or for the fit to all rows, only
  good <- solve(stats::cov(d$Y))
  bad_fold <- function(Om) function(r) {
    if (length(r) < 60 && !(1 %in% r)) Om else good
  }
  bad_full <- function(Om) function(r) if (length(r) == 60) Om else good
  pick <- function(paths, nested) {
    .mrce_select(d$X, d$Y, function(r) lapply(paths, function(f) f(r)),
                 length(paths), nfolds = 3, folds = .as_folds(d$folds, 60),
                 seed = 1, empty_r2 = -Inf, nested = nested,
                 r2_method = "refit", floor_r2 = FALSE, par = FALSE,
                 n.cores = 1, nlambda = 5, tol.in = 1e-6, maxit.in = 1000)
  }
  usable <- function(r) good
  for (Om in bad[1:2]) for (provider in list(bad_fold(Om), bad_full(Om))) {
    for (mode in c("plain", "nested")) {
      m <- fit_mrce(d, omega_provider = provider, cv_mode = mode)
      expect_no_winner(m)
      expect_true(all(is.finite(preds(m))))
    }
    plain <- pick(list(provider, usable), FALSE)
    want <- pick(list(usable), FALSE)
    expect_identical(preds(plain), preds(want))
    expect_identical(lapply(plain$transcripts, `[[`, "weights"),
                     lapply(want$transcripts, `[[`, "weights"))
    expect_true(all(is.finite(preds(pick(list(provider, usable), TRUE)))))
  }
  # every training set of the nested run rejects this one
  always <- function(r) indefinite
  expect_identical(preds(pick(list(always, usable), TRUE)),
                   preds(pick(list(usable), TRUE)))

  # other failures are not mistaken for a rejected candidate
  broken <- function(r) stop("provider failed")
  expect_error(fit_mrce(d, omega_provider = broken), "provider failed")
  expect_error(pick(list(broken, usable), FALSE), "provider failed")
})

test_that("tied lambdas report the scores and predictions of one position", {
  d <- mrce_data()
  m <- fit_mrce(d, Omega = solve(stats::cov(d$Y)), lambda = c(.05, .05, .02, .02))
  best <- which.max(colMeans(m$cv_r2))
  expect_identical(m$best_lambda, m$lambda[best])
  for (j in 1:3) {
    r2 <- .score_r2(d$Y[, j], m$transcripts[[j]]$predicted)$R2
    expect_identical(m$cv_r2[j, best], r2)
  }
})

test_that("a fold's fit does not depend on its held-out genotypes", {
  d <- mrce_data()
  held <- d$folds == 1
  d$X[held, 6] <- 1                       # the causal SNP, constant in the fold
  fit <- function(rows, X = d$X) {
    compute_fixed(X[rows, ], d$Y[rows, ], .05, diag(3), 1e-6, 1000, TRUE)
  }
  m <- fit_mrce(d, Omega = diag(3), lambda = .05)
  b <- fit(!held)
  expect_true(any(b$Bhat[6, ] != 0))
  expect_equal(preds(m)[held, ],
               sweep(d$X[held, ] %*% b$Bhat, 2, b$muhat, "+"),
               tolerance = 1e-8, ignore_attr = TRUE)

  d$folds <- seq_len(60)
  expect_gt(max(fit_mrce(d, Omega = diag(3), lambda = .05)$cv_r2), 0)
})

test_that("nested selection never takes a candidate that cannot be selected", {
  d <- mrce_data()
  real <- .mrce_fits
  # Candidate 1 is empty or has no finite score. Candidate 2 has weights and a
  # negative score, which the display score empty_r2 = 0 must not beat.
  pick <- function(bad_r2, bad_coef, usable = TRUE) {
    local_mocked_bindings(.mrce_fits = function(X, Y, omegas, cache, ...) {
      Map(function(m, Omega) {
        bad <- Omega[1, 1] == 2
        m$summary$r2[] <- if (bad) bad_r2 else -.01
        if (bad) m$coef[] <- bad_coef
        for (j in 1:3) {
          m$transcripts[[j]]$r2 <- m$summary$r2[j]
          m$transcripts[[j]]$predicted <- Y[, j]   # has signal in every fit
          if (bad && bad_coef == 0) {
            m$transcripts[[j]]$weights <- m$transcripts[[j]]$weights[0, ]
          }
        }
        m
      }, real(X, Y, omegas, cache, ...), omegas(seq_len(nrow(X))))
    })
    paths <- c(list(2 * diag(3)), if (usable) list(diag(3)))
    preds(.mrce_select(d$X, d$Y, function(rows) paths, length(paths), nfolds = 3,
                       folds = .as_folds(d$folds, 60), seed = 1, empty_r2 = 0,
                       nested = TRUE, r2_method = "oos", floor_r2 = FALSE,
                       par = FALSE, n.cores = 1, lambda = .05, tol.in = 1e-6,
                       maxit.in = 1000))
  }
  usable <- preds(fit_mrce(d, Omega = diag(3), lambda = .05))
  means <- sapply(1:3, function(j) {
    vapply(d$folds, function(k) mean(d$Y[d$folds != k, j]), numeric(1))
  })
  for (bad in list(c(0, 0), c(NaN, 7), c(Inf, 7))) {
    expect_equal(pick(bad[1], bad[2]), usable, tolerance = 1e-8)
    expect_equal(pick(bad[1], bad[2], usable = FALSE), means,
                 tolerance = 1e-8, ignore_attr = TRUE)
  }
})

test_that("a candidate without signal loses to a usable one with a negative R2", {
  sim <- withr::with_seed(13, list(X = matrix(stats::rnorm(600), 60),
                                   Y = matrix(stats::rnorm(120), 60)))
  X <- sim$X
  Y <- sim$Y
  colnames(Y) <- c("a", "b")
  omegas <- lapply(c(-.8, 0, .8), function(r) matrix(c(1, r, r, 1), 2))
  folds <- .isotwas_folds(60, 3, 1)
  raw <- function(X, Y, Omega, seed = 1, foldid = NULL) {
    .mrce_fit(X, Y, function(rows) Omega,
              .mrce_fold_cache(X, Y, 3, seed, foldid), lambda = .05,
              tol.in = 1e-6, maxit.in = 1000, r2_method = "refit",
              floor_r2 = FALSE)
  }
  # transcript 1: the first candidate has weights, no signal and a score of 0,
  # and the third is the best of those with signal, at a negative score
  expect_reversal <- function(fits, y) {
    tx <- lapply(fits, function(m) m$transcripts[[1]])
    r <- vapply(tx, function(t) stats::cor(y, t$predicted), numeric(1))
    r2 <- vapply(tx, function(t) t$r2, numeric(1))
    expect_true(r[1] < 0 && all(r[-1] > 0))
    expect_true(r2[1] == 0 && all(r2[-1] < 0) && r2[3] > r2[2])
    expect_gt(nrow(tx[[1]]$weights), 0)
  }
  full <- lapply(omegas, function(o) raw(X, Y, o))
  expect_reversal(full, Y[, 1])
  tr <- folds$train[[2]]
  inner <- .inner_folds(folds$train, 3, 1)
  expect_reversal(lapply(omegas, function(o) {
    raw(X[tr, ], Y[tr, ], o, inner$seeds[2], inner$foldid[[2]])
  }), Y[tr, 1])

  nested_fit <- function(Omega) {
    compute_mrce(X, Y, lambda = .05, Omega = Omega, nfolds = 3, tol.in = 1e-6,
                 maxit.in = 1000, verbose = FALSE, seed = 1, cv_mode = "nested")
  }
  want <- lapply(omegas, function(o) preds(nested_fit(o)))
  # a fixed Omega has nothing to compare, so its refits keep their raw weights
  for (k in 1:3) {
    expect_equal(want[[k]], preds(full[[k]]), tolerance = 1e-8)
  }

  real <- .nest_cv
  chosen <- NULL                  # the fit to all rows, before nested scoring
  local_mocked_bindings(.nest_cv = function(model, ...) {
    chosen <<- model
    real(model, ...)
  })
  pick <- function(nested) {
    .mrce_select(X, Y, function(rows) omegas, 3, nfolds = 3, folds = folds,
                 seed = 1, empty_r2 = -Inf, nested = nested,
                 r2_method = "refit", floor_r2 = FALSE, par = FALSE,
                 n.cores = 1, lambda = .05, tol.in = 1e-6, maxit.in = 1000)
  }
  plain <- pick(FALSE)
  nested <- pick(TRUE)
  for (m in list(plain, chosen)) {
    expect_identical(m$transcripts[[1]]$weights, full[[3]]$transcripts[[1]]$weights)
    expect_identical(m$transcripts[[1]]$r2, full[[3]]$transcripts[[1]]$r2)
    # no candidate has signal for transcript 2
    expect_identical(nrow(m$transcripts[[2]]$weights), 0L)
    expect_true(is.na(m$transcripts[[2]]$r2))
  }
  te <- setdiff(1:60, tr)
  expect_equal(preds(nested)[te, 1], want[[3]][te, 1], tolerance = 1e-8)
  expect_false(isTRUE(all.equal(want[[1]][te, 1], want[[3]][te, 1])))
})

test_that("MRCE names the SNPs of an unnamed X", {
  d <- mrce_data()
  named <- d
  colnames(named$X) <- paste0("SNP", 1:12)
  colnames(d$X) <- NULL
  for (mode in c("plain", "nested")) {
    fit <- function(d) fit_mrce(d, Omega = diag(3), cv_mode = mode)
    m <- fit(d)
    expect_identical(m, fit(named))
    expect_identical(rownames(m$coef), paste0("SNP", 1:12))
    expect_true("SNP6" %in% m$transcripts[[2]]$weights$SNP)
    run <- function(d) {
      run_driver(d, method = "mrce_lasso", cv_mode = mode)$best_models$transcripts
    }
    expect_identical(run(d), run(named))
  }
})

test_that("Y and Y.rep must agree on transcript names when both have them", {
  d <- mrce_data()
  tx <- c("t1", "t2", "t3")
  with_names <- function(y, rep) {
    colnames(d$Y) <- y
    colnames(d$Y.rep) <- rep
    d
  }
  paths <- function(d, method = "replicates") {
    .omega_paths(d$X, d$Y, d$Y.rep, d$id, method, 3)(1:60)
  }
  run <- function(d, ...) run_driver(d, method = "mrce_lasso", ...)
  bad <- list(rev(tx), c("t1", "t2", "other"), c("a", "b", "c"),
              c("t1", "t2", NA))
  for (b in bad) {
    expect_error(paths(with_names(tx, b)), "columns of Y")
    expect_error(run(with_names(tx, b)), "columns of Y")
    # replicates are not used
    expect_no_error(paths(with_names(tx, b), "mean"))
  }
  expected <- paths(with_names(tx, tx))
  expect_identical(lapply(paths(with_names(NULL, tx)), unname),
                   lapply(expected, unname))
  expect_identical(lapply(paths(with_names(tx, NULL)), unname),
                   lapply(expected, unname))

  # names the driver gives an unnamed Y do not count
  scores <- run(with_names(tx, tx))$comparison[-1]
  expect_equal(run(with_names(NULL, tx))$comparison[-1], scores)
  expect_equal(run(with_names(NULL, rev(tx)), tx_names = tx)$comparison[-1], scores)
  expect_equal(run(with_names(tx, NULL))$comparison[-1], scores)
})

test_that("nested MRCE keeps the fit when one SNP is retained", {
  # The refit returned a length-q vector here, which stopped the nested run
  d <- mrce_data()
  d$X[, -6] <- 1
  # enough signal that every training set's inner folds find it
  d$Y <- d$Y + 2 * d$X[, 6]
  d$Y.rep <- d$Y.rep + 2 * d$X[d$id, 6]
  one <- run_driver(d, method = "mrce_lasso", cv_mode = "nested")
  expect_identical(nrow(one$failed_methods), 0L)
  expect_identical(one$best_models$summary$n_snps_selected, rep(1L, 3))
  expect_true(all(one$best_models$summary$r2 > 0))
})

test_that("Omega and MRCE handle one varying transcript, large values and none", {
  d <- mrce_data()
  d$Y[, c(1, 3)] <- .1
  for (s in c(1, 1e8)) {
    Y <- d$Y
    Y[, 2] <- s * Y[, 2]
    for (om in compute_omega(Y, method = "mean", nlambda = 3)$icov) {
      expect_true(all(is.finite(om)) && om[2, 2] > 0)
      expect_identical(om[-2, -2], diag(2))
      expect_true(all(om[2, -2] == 0) && all(om[-2, 2] == 0))
    }
    m <- fit_mrce(replace(d, "Y", list(Y)), Omega = diag(3))
    expect_identical(m$summary$n_snps_selected[c(1, 3)], c(0L, 0L))
    # the fit scales with the expression
    if (s == 1) unit <- m
    expect_equal(m$coef, s * unit$coef, tolerance = 1e-6)
    expect_equal(m$summary$r2, unit$summary$r2, tolerance = 1e-6)
  }
  expect_gt(unit$summary$r2[2], 0)

  d$Y[] <- .1
  d$Y.rep[] <- .1
  for (mode in c("plain", "nested")) {
    expect_no_warning(m <- fit_mrce(d, Omega = diag(3), cv_mode = mode))
    expect_true(all(m$coef == 0) && all(m$summary$r2 == 0))
    expect_equal(preds(m), matrix(.1, 60, 3), ignore_attr = TRUE)
  }
})

test_that("Omega is estimated for mrce_lasso only, and scale = TRUE is refused", {
  d <- mrce_data()
  expect_error(run_driver(d, method = "multi_enet", scale = TRUE),
               "scale = TRUE is not supported")
  local_mocked_bindings(compute_omega = function(...) stop("not needed"))
  res <- run_driver(d, method = c("stacking", "sgl"), scale = TRUE,
                    sgl_nlambda = 3)
  expect_identical(nrow(res$failed_methods), 0L)
  expect_error(run_driver(d, method = "mrce_lasso"), "not needed")
})

test_that("candidates share the moments of one training set at a time", {
  d <- mrce_data()
  indefinite <- diag(3)
  indefinite[1, 2] <- indefinite[2, 1] <- 2
  omegas <- list(solve(stats::cov(d$Y)), indefinite, diag(3))
  cache <- .mrce_fold_cache(d$X, d$Y, 3, 1, d$folds)
  expect_identical(cache, list(train.folds = lapply(1:3, function(k) {
    which(d$folds != k)
  })))
  run <- function(f, omega, n.cores = 1) {
    f(d$X, d$Y, function(rows) omega, cache, nlambda = 5, tol.in = 1e-6,
      maxit.in = 1000, r2_method = "refit", floor_r2 = FALSE,
      n.cores = n.cores, seed = 1)
  }
  # no warm start crosses from one candidate to the next
  alone <- lapply(omegas, function(Omega) run(.mrce_fit, Omega))
  expect_identical(run(.mrce_fits, omegas), alone)

  real_moments <- .mrce_moments
  real_solve <- .mrce_solve
  events <- NULL                  # rows of each set of moments, 0 for a solve
  live <- peak <- 0
  local_mocked_bindings(
    .mrce_moments = function(X, Y) {
      gc()                        # finalizes moments that nothing refers to
      events <<- c(events, nrow(X))
      live <<- live + 1
      peak <<- max(peak, live)
      m <- real_moments(X, Y)
      m$token <- new.env()
      reg.finalizer(m$token, function(e) live <<- live - 1)
      m
    },
    .mrce_solve = function(...) {
      events <<- c(events, 0)
      real_solve(...)
    })
  expect_identical(run(.mrce_fits, omegas), alone)
  # a path per usable candidate in each fold, then one refit each
  expect_equal(events, c(rep(c(40, rep(0, 2 * 5)), 3), 60, 0, 0))
  expect_equal(peak, 1)
  gc()
  expect_equal(live, 0)
})

test_that("parallel MRCE forks over folds only and reports a failed worker", {
  skip_on_os("windows")
  d <- mrce_data()
  real <- .mclapply_seeded
  jobs <- list()
  local_mocked_bindings(.mclapply_seeded = function(X, FUN, ..., mc.cores, seed) {
    jobs <<- c(jobs, list(c(length(X), mc.cores)))
    real(X, FUN, ..., mc.cores = min(2, mc.cores), seed = seed)
  })
  pick <- function(par, omegas = list(diag(3), 2 * diag(3)), n.cores = 2) {
    .mrce_select(d$X, d$Y, function(rows) omegas, length(omegas), nfolds = 3,
                 folds = .as_folds(d$folds, 60), seed = 1, empty_r2 = -Inf,
                 nested = FALSE, r2_method = "refit", floor_r2 = FALSE,
                 par = par, n.cores = n.cores, nlambda = 5, tol.in = 1e-6,
                 maxit.in = 1000)
  }
  want <- pick(FALSE)
  expect_length(jobs, 0)
  expect_identical(pick(TRUE), want)
  expect_identical(pick(TRUE, n.cores = 8), want)
  expect_equal(jobs, list(c(3, 2), c(3, 3)))
  # mclapply also warns that its workers failed
  expect_error(suppressWarnings(pick(TRUE, list(diag(3), diag(2)))),
               "worker failed.*row and a column per transcript")
})

test_that("compute_mrce keeps the caller's random number state", {
  d <- mrce_data()
  withr::with_seed(9, {
    before <- .Random.seed
    fit_mrce(d, Omega = diag(3))
    expect_identical(.Random.seed, before)
    expect_error(fit_mrce(d, omega_provider = function(r) stop("failed")), "failed")
    expect_identical(.Random.seed, before)
  })
})
