# Held-out predictions carry their own fold's intercept, so the
# cross-validated scores do not depend on how genotypes are coded.

susie_cv <- function(X, Y) {
    m <- univariate_susie(X = X, Y = Y, Omega = NULL, nfolds = 5,
                          verbose = FALSE, seed = 1)
    list(pred = sapply(m$transcripts, function(t) as.numeric(t$predicted)),
         r2 = sapply(m$transcripts, function(t) t$r2),
         w = lapply(m$transcripts, function(t) t$weights))
}

test_that("univariate_susie predictions include each fold's intercept", {
    d <- withr::with_seed(63, mk_xy(n = 120, p = 20, q = 2, h2 = 0.5))
    Y <- d$Y + 7
    got <- susie_cv(d$X, Y)
    folds <- withr::with_seed(1, caret::createFolds(seq_len(nrow(Y)), k = 5,
                                                    returnTrain = TRUE))
    ref <- matrix(NA_real_, nrow(Y), ncol(Y))
    for (tr in folds) for (g in seq_len(ncol(Y))) {
        f <- .susie_fit(.susie_prep(d$X[tr, ]), Y[tr, g])
        ref[-tr, g] <- f$intercept + d$X[-tr, ] %*% f$beta
    }
    expect_equal(got$pred, ref, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("univariate_susie scores do not depend on genotype coding", {
    d <- withr::with_seed(64, mk_xy(n = 120, p = 20, q = 2, h2 = 0.3))
    a <- susie_cv(d$X, d$Y)
    X2 <- d$X + 10                                # shifted dosages
    X3 <- d$X; X3[, 1:10] <- 2 - X3[, 1:10]       # other allele counted
    for (X in list(X2, X3)) {
        b <- susie_cv(X, d$Y)
        expect_equal(b$pred, a$pred, tolerance = 1e-6)
        expect_equal(b$r2, a$r2, tolerance = 1e-6)
    }
})

test_that("adding a constant to expression shifts univariate_susie predictions", {
    d <- withr::with_seed(65, mk_xy(n = 120, p = 20, q = 2, h2 = 0.5))
    a <- susie_cv(d$X, d$Y)
    b <- susie_cv(d$X, d$Y + 100)
    expect_equal(b$pred, a$pred + 100, tolerance = 1e-6)
    expect_equal(b$r2, a$r2, tolerance = 1e-6)
})
