# Training functions seed their own draws and must leave the caller's RNG state
# as they found it.

rng_data <- local({
  X <- sim_geno(45, 8, 41)
  rownames(X) <- sprintf("S%02d", 1:45)
  Y <- sim_expr(X, 2, 42, n_causal = 3)
  id <- factor(rep(rownames(X), 3))
  noise <- withr::with_seed(43, matrix(stats::rnorm(270, sd = .2), 135))
  list(X = X, Y = Y, id = id, Y.rep = rbind(Y, Y, Y) + noise)
})

rng_fitters <- list(
  compute_mrce = function(X, Y, seed)
    compute_mrce(X, Y, Omega = diag(2), nlambda = 3, nfolds = 3,
                 tol.in = 1e-3, maxit.in = 100, verbose = FALSE, seed = seed),
  univariate_elasticnet = function(X, Y, seed)
    univariate_elasticnet(X, Y, NULL, nfolds = 3, verbose = FALSE, seed = seed),
  univariate_blup = function(X, Y, seed)
    univariate_blup(X, Y, NULL, nfolds = 3, verbose = FALSE, seed = seed),
  univariate_susie = function(X, Y, seed)
    univariate_susie(X, Y, NULL, nfolds = 3, verbose = FALSE, seed = seed),
  multivariate_elasticnet = function(X, Y, seed)
    multivariate_elasticnet(X, Y, NULL, nfolds = 3, verbose = FALSE, seed = seed),
  multivariate_joinet = function(X, Y, seed)
    multivariate_joinet(X, Y, NULL, nfolds = 3, nfolds.int = 3,
                        verbose = FALSE, seed = seed),
  multivariate_spls = function(X, Y, seed)
    multivariate_spls(X, Y, nfolds = 3, par = FALSE, n.cores = 1, seed = seed),
  multivariate_sgl = function(X, Y, seed)
    multivariate_sgl(X, Y, nlambda = 3, nfolds = 3, seed = seed),
  multivariate_sgl_cv = function(X, Y, seed)
    multivariate_sgl_cv(X, Y, alpha_seq = c(.2, .8), nlambda = 3, nfolds = 3,
                        seed = seed),
  multivariate_mtlasso = function(X, Y, seed)
    multivariate_mtlasso(X, Y, nlambda = 3, nfolds = 3, seed = seed),
  multivariate_mtlasso_rmtl = function(X, Y, seed)
    multivariate_mtlasso(X, Y, regularization = "Lasso", lambda_seq = c(1, .1),
                         nfolds = 3, seed = seed),
  multivariate_mtlasso_cv = function(X, Y, seed)
    multivariate_mtlasso_cv(X, Y, regularizations = "L21", nfolds = 3,
                            seed = seed),
  multivariate_graph_reg = function(X, Y, seed)
    multivariate_graph_reg(X, Y, nlambda = 3, nfolds = 3, seed = seed),
  multivariate_stacking = function(X, Y, seed)
    multivariate_stacking(X, Y, base_methods = c("ridge", "lasso"),
                          nfolds_stack = 3, seed = seed),
  compute_blup = function(X, Y, seed)
    suppressWarnings(compute_blup(X, Y, NULL, nfolds = 3, verbose = FALSE,
                                  seed = seed)),
  compute_curds_whey = function(X, Y, seed)
    compute_curds_whey(X, Y, nfolds = 3, verbose = FALSE, seed = seed),
  compute_finemap_regress = function(X, Y, seed)
    compute_finemap_regress(X, Y, rng_data$Y.rep, 3, rng_data$id, nfolds = 3,
                            seed = seed),
  finemap_regress = function(X, Y, seed)
    finemap_regress(X, Y, rng_data$Y.rep, 3, rng_data$id),
  compute_isotwas = function(X, Y, seed)
    compute_isotwas(X, Y, Y.rep = rng_data$Y.rep, id = rng_data$id,
                    method = "univariate", run_all = FALSE,
                    univariate_methods = "blup", nfolds = 3, verbose = FALSE, seed = seed)
)

rng_state <- function() get0(".Random.seed", envir = globalenv(),
                             inherits = FALSE)

test_that("training functions restore the caller's RNG state", {
  withr::local_preserve_seed()
  for (name in names(rng_fitters)) {
    set.seed(99)
    before <- rng_state()
    expect_no_error(rng_fitters[[name]](rng_data$X, rng_data$Y, 1))
    expect_identical(rng_state(), before, info = name)
  }
})

test_that("training functions leave an absent seed absent", {
  withr::local_preserve_seed()
  for (name in names(rng_fitters)) {
    set.seed(99)
    rm(".Random.seed", envir = globalenv())
    expect_no_error(rng_fitters[[name]](rng_data$X, rng_data$Y, 1))
    expect_null(rng_state(), label = name)
  }
})

test_that("training functions restore the RNG state when they fail", {
  withr::local_preserve_seed()
  # every fitter stops here, after its seed is set where it has one
  local_mocked_bindings(
    .mrce_solve = function(...) stop("boom"),
    .cv_glmnet = function(...) stop("boom"),
    .blup_fit = function(...) stop("boom"),
    .susie_coef = function(...) stop("boom"),
    .cv_joinet = function(...) stop("boom"),
    .cv_spls = function(...) stop("boom"),
    .cd_train = function(...) stop("boom"),
    .mtlasso_rmtl = function(..., seed) {
      set.seed(seed)
      stop("boom")
    },
    .stack_designs = function(...) stop("boom"),
    curds_whey = function(...) stop("boom"),
    .finemap_regress = function(...) {
      stats::runif(1)
      stop("boom")
    }
  )
  for (name in names(rng_fitters)) {
    for (present in c(TRUE, FALSE)) {
      set.seed(99)
      if (!present) rm(".Random.seed", envir = globalenv())
      before <- rng_state()
      expect_error(rng_fitters[[name]](rng_data$X, rng_data$Y, 1), info = name)
      expect_identical(rng_state(), before, info = paste(name, present))
    }
  }
})

test_that("a simulation loop draws the same data with and without fits", {
  withr::local_preserve_seed()
  simulate <- function(fit) {
    set.seed(7)
    lapply(1:3, function(i) {
      Y <- rng_data$Y + stats::rnorm(length(rng_data$Y))
      if (!is.null(fit)) fit(rng_data$X, Y, 1)
      Y
    })
  }
  expected <- simulate(NULL)
  expect_false(identical(expected[[2]], expected[[3]]))
  for (name in names(rng_fitters)) {
    expect_identical(simulate(rng_fitters[[name]]), expected, info = name)
  }
})

test_that("draws made in a call's arguments are kept", {
  withr::local_preserve_seed()
  for (name in names(rng_fitters)) {
    has_seed <- name != "finemap_regress"
    # undoing the draws would repeat them on the second call
    set.seed(5)
    seen <- list()
    for (i in 1:2) {
      rng_fitters[[name]](
        rng_data$X,
        { e <- stats::rnorm(1); seen <- c(seen, e); rng_data$Y + e },
        { s <- sample.int(1e6, 1); seen <- c(seen, s); s })
    }
    expect_length(seen, if (has_seed) 4 else 2)
    expect_identical(anyDuplicated(seen), 0L, info = name)
  }
})

test_that("a fit does not depend on the caller's RNG state", {
  withr::local_preserve_seed()
  for (name in c("multivariate_stacking", "compute_curds_whey",
                 "compute_finemap_regress")) {
    fit <- function(state) {
      set.seed(state)
      rng_fitters[[name]](rng_data$X, rng_data$Y, 1)
    }
    expect_identical(fit(1), fit(2), info = name)
  }
})

test_that("unseeded curds_whey still advances the caller's RNG", {
  withr::local_preserve_seed()
  set.seed(99)
  before <- rng_state()
  curds_whey(rng_data$X, rng_data$Y, nfolds = 3, verbose = FALSE)
  expect_false(identical(rng_state(), before))
})
