# Tests for univariate_elasticnet(), in particular its parallel branch.

test_that("the parallel branch runs", {

    # The branch built its list of responses from an undefined lowercase `x`:
    #     lapply(seq_len(ncol(Y)), function(i) x[,i])
    # so every call raised "object 'x' not found". compute_isotwas() calls this
    # inside run_method()'s tryCatch, which turned the error into the silent
    # disappearance of the whole `univariate` method whenever par = TRUE.
    skip_if_not_installed("glmnet")
    skip_on_os("windows")   # mclapply is fork-based

    d <- withr::with_seed(31, mk_xy(n = 60, p = 20, q = 2))

    expect_no_error(
        univariate_elasticnet(X = d$X, Y = d$Y, Omega = NULL,
                              nfolds = 3, verbose = FALSE,
                              par = TRUE, n.cores = 2, seed = 1))
})

test_that("the parallel branch returns the same shape as the serial one", {

    skip_if_not_installed("glmnet")
    skip_on_os("windows")

    d <- withr::with_seed(32, mk_xy(n = 60, p = 20, q = 2))

    ser <- univariate_elasticnet(X = d$X, Y = d$Y, Omega = NULL,
                                 nfolds = 3, verbose = FALSE,
                                 par = FALSE, seed = 7)
    par <- univariate_elasticnet(X = d$X, Y = d$Y, Omega = NULL,
                                 nfolds = 3, verbose = FALSE,
                                 par = TRUE, n.cores = 2, seed = 7)

    expect_s3_class(par, "isotwas_model")
    expect_identical(names(par$transcripts), names(ser$transcripts))
    expect_identical(par$n_transcripts, ser$n_transcripts)
    expect_identical(names(par$transcripts[[1]]$weights),
                     names(ser$transcripts[[1]]$weights))
})

test_that("parallel and serial differ at the same seed, by design", {

    # Not a defect. Without given folds, the serial path draws each column's
    # tuning folds from one stream in column order; the parallel path gives
    # each column its own seed, derived from `seed`, so that a run does not
    # depend on how many cores it got. Both are reproducible; they are not the
    # same partition. The nested scoring draws one set of outer folds, so
    # the R2 it reports agree.
    skip_if_not_installed("glmnet")
    skip_on_os("windows")

    d <- withr::with_seed(32, mk_xy(n = 60, p = 20, q = 2))

    fit <- function(par, nested) {
        run <- function() {
            univariate_elasticnet(X = d$X, Y = d$Y, Omega = NULL,
                                  nfolds = 3, verbose = FALSE, par = par,
                                  n.cores = if (par) 2 else NULL, seed = 7)
        }
        m <- if (nested) run() else .unnested(run())
        vapply(m$transcripts, `[[`, numeric(1), "r2")
    }

    expect_false(isTRUE(all.equal(fit(FALSE, FALSE), fit(TRUE, FALSE))))
    expect_equal(fit(FALSE, TRUE), fit(TRUE, TRUE))
})

test_that("transcript names come through from the columns of Y", {

    skip_if_not_installed("glmnet")

    d <- withr::with_seed(33, mk_xy(n = 50, p = 12, q = 3))

    mod <- univariate_elasticnet(X = d$X, Y = d$Y, Omega = NULL,
                                 nfolds = 3, verbose = FALSE,
                                 par = FALSE, seed = 1)

    expect_identical(names(mod$transcripts), colnames(d$Y))
})
