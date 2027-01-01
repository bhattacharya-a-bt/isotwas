# compute_finemap_regress's held-out predictions carry their own fold's
# intercept, so the scores do not depend on how genotypes are coded.

finemap_reps <- function(X, Y, R = 3) {
    ids <- sprintf("S%03d", seq_len(nrow(Y)))
    rownames(X) <- rownames(Y) <- ids
    noise <- withr::with_seed(9, matrix(stats::rnorm(R * length(Y), sd = .1),
                                        R * nrow(Y)))
    list(X = X, Y = Y, R = R, id = factor(rep(ids, R)),
         Y.rep = do.call(rbind, replicate(R, Y, simplify = FALSE)) + noise)
}

finemap_cv <- function(X, Y) {
    d <- finemap_reps(X, Y)
    m <- withr::with_preserve_seed(
        compute_finemap_regress(X = d$X, Y = d$Y, Y.rep = d$Y.rep, R = d$R,
                                id = d$id, nfolds = 5, seed = 1))
    list(pred = sapply(m, function(t) t$Pred),
         r2 = sapply(m, function(t) unlist(t$R2)))
}

test_that("compute_finemap_regress predictions include each fold's intercept", {
    skip_if_not_installed("susieR")
    skip_if_not_installed("estimatr")

    d <- withr::with_seed(63, mk_xy(n = 120, p = 20, q = 2, h2 = 0.5))
    Y <- d$Y + 7
    got <- finemap_cv(d$X, Y)

    r <- finemap_reps(d$X, Y)
    folds <- withr::with_seed(1, caret::createFolds(seq_len(nrow(Y)), k = 5,
                                                    returnTrain = TRUE))
    ref <- matrix(NA_real_, nrow(Y), ncol(Y))
    for (tr in folds) {
        keep <- r$id %in% rownames(r$Y)[tr]
        B <- finemap_regress(X = r$X[tr, ], Y = r$Y[tr, ],
                             Y.rep = r$Y.rep[keep, ], R = r$R,
                             id = droplevels(r$id[keep]))$Coef
        ref[-tr, ] <- cbind(1, r$X[-tr, rownames(B)[-1]]) %*% B
    }
    expect_equal(got$pred, ref, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("compute_finemap_regress scores do not depend on genotype coding", {
    skip_if_not_installed("susieR")
    skip_if_not_installed("estimatr")

    d <- withr::with_seed(63, mk_xy(n = 120, p = 20, q = 2, h2 = 0.5))
    a <- finemap_cv(d$X, d$Y)
    X2 <- d$X + 10                                # shifted dosages
    X3 <- d$X; X3[, 1:10] <- 2 - X3[, 1:10]       # other allele counted
    for (X in list(X2, X3)) {
        b <- finemap_cv(X, d$Y)
        expect_equal(b$pred, a$pred, tolerance = 1e-6)
        expect_equal(b$r2, a$r2, tolerance = 1e-6)
    }
})

test_that("a collinear SNP does not zero compute_finemap_regress's fold", {
    skip_if_not_installed("susieR")
    skip_if_not_installed("estimatr")

    d <- withr::with_seed(63, mk_xy(n = 120, p = 20, q = 2, h2 = 0.5))
    X <- cbind(d$X, d$X)                          # every SNP has a perfect proxy
    colnames(X) <- paste0("rs", seq_len(ncol(X)))
    r <- finemap_reps(X, d$Y)
    full <- finemap_regress(X = r$X, Y = r$Y, Y.rep = r$Y.rep, R = r$R,
                            id = r$id)
    expect_true(anyNA(full$Coef))                 # the case under test

    a <- finemap_cv(X, d$Y)
    b <- finemap_cv(X, d$Y + 100)
    expect_false(any(a$pred == 0))
    expect_equal(b$pred, a$pred + 100, tolerance = 1e-6)
    expect_equal(b$r2, a$r2, tolerance = 1e-6)
})

test_that("compute_finemap_regress accepts SNP names such as 1:123:A:G", {
    skip_if_not_installed("susieR")
    skip_if_not_installed("estimatr")

    d <- withr::with_seed(63, mk_xy(n = 120, p = 20, q = 2, h2 = 0.5))
    X <- d$X
    colnames(X) <- paste0("1:", seq_len(20), ":A:G")
    fit <- function(X) {
        r <- finemap_reps(X, d$Y)
        compute_finemap_regress(X = r$X, Y = r$Y, Y.rep = r$Y.rep, R = r$R,
                                id = r$id, nfolds = 5, seed = 1)
    }
    a <- fit(d$X)
    b <- fit(X)
    for (g in seq_along(a)) {
        expect_equal(b[[g]]$Pred, a[[g]]$Pred, tolerance = 1e-10)
        expect_equal(b[[g]]$Model$Weight, a[[g]]$Model$Weight,
                     tolerance = 1e-10)
        expect_equal(b[[g]]$Model$SE, a[[g]]$Model$SE, tolerance = 1e-10)
        snps <- b[[g]]$Model$SNP[-1]
        expect_identical(snps, colnames(X)[match(a[[g]]$Model$SNP[-1],
                                                 colnames(d$X))])
    }
})

test_that("finemap_regress falls back to each transcript's top two PIPs", {
    skip_if_not_installed("susieR")
    skip_if_not_installed("estimatr")

    d <- withr::with_seed(63, mk_xy(n = 120, p = 6, q = 2, h2 = 0.5))
    snps <- function(X, pips, cs = NULL) {
        g <- 0
        local_mocked_bindings(susie = function(...) {
            g <<- g + 1
            list(pip = pips[[g]], sets = list(cs = cs))
        }, .package = "susieR")
        r <- finemap_reps(X, d$Y)
        fit <- finemap_regress(X = r$X, Y = r$Y, Y.rep = r$Y.rep, R = r$R,
                               id = r$id)
        rownames(fit$Coef)[-1]
    }
    pips <- list(c(.1, .2, .9, .05, .6, .3),      # top two: 3, 5
                 c(.5, .1, .1, .8, .5, .1))       # top two: 4, 1 (tied with 5)
    expect_identical(snps(d$X, pips), colnames(d$X)[c(3, 4, 1, 5)])
    # a lone credible-set SNP is kept, first
    expect_identical(snps(d$X, pips, list(L1 = 6L)),
                     colnames(d$X)[c(6, 3, 4, 1, 5)])
    expect_identical(snps(d$X[, 1, drop = FALSE], list(.5, .5)),
                     colnames(d$X)[1])
})
