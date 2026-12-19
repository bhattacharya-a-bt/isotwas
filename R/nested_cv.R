#' Nested cross-validation for the fitting methods
#'
#' Every method that tunes a parameter (a penalty, an alpha, K and eta, an
#' Omega, stacking weights) chooses it by cross-validation. Scoring the
#' method by the cross-validated predictions of that same tuning, as earlier
#' versions did, lets the held-out samples choose the parameter they are then
#' predicted with, which biases the R-squared upwards, the more so the more a
#' method searches. Model selection compares these R-squared across methods,
#' so methods that search more won more often.
#'
#' .nest_cv() replaces a model's cross-validated predictions with nested ones:
#' for each outer fold, the method's whole tuning and fitting procedure is
#' rerun on that fold's training samples alone (with inner folds drawn from
#' them), and the fit predicts the held-out samples. The weights are not
#' touched: they stay those of the fit to all samples.
#'
#' @name nested_cv
#' @keywords internal
#' @noRd
NULL

#' Whether a fit scores itself by nested cross-validation
#'
#' Always, except for the fold refits that nested cross-validation itself
#' runs (inside .unnested()), which use the method's own tuning without
#' nesting again.
#' @noRd
.nesting_on <- function() !isTRUE(.isotwas_cache$unnested)

#' Evaluate a fit without nesting its cross-validation
#' @noRd
.unnested <- function(expr) {
    old <- .isotwas_cache$unnested
    .isotwas_cache$unnested <- TRUE
    on.exit(.isotwas_cache$unnested <- old, add = TRUE)
    expr
}

#' Resolve and check a cv_mode argument
#' @noRd
.resolve_cv_mode <- function(cv_mode = c("plain", "nested")) match.arg(cv_mode)

#' Whether scoring should nest, for a resolved cv_mode
#'
#' The recursion guard wins: inside .unnested() (the fold refits of a nested
#' run) scoring is always plain, whatever was requested.
#' @noRd
.cv_nested <- function(cv_mode) identical(.resolve_cv_mode(cv_mode), "nested") && .nesting_on()

#' Inner folds for each outer fold
#'
#' The inner folds of outer fold k are drawn as .isotwas_folds() draws
#' folds, on that fold's training samples, from a seed derived from `seed`
#' and k. Every method given the same outer folds and seed gets the same
#' inner folds. The caller's RNG state is restored.
#'
#' @param train list, one vector of training-row indices per outer fold
#' @param nfolds number of inner folds, at most 10 (so that leave-one-out
#'   outer folds do not cost nfolds^2 fits)
#' @param seed seed the per-fold seeds are drawn from
#' @return list(seeds, foldid): per outer fold, its seed and its inner fold
#'   labels (one per training sample, in the order of train[[k]])
#' @noRd
.inner_folds <- function(train, nfolds, seed) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        old_seed <- get(".Random.seed", envir = globalenv())
        on.exit(assign(".Random.seed", old_seed, envir = globalenv()),
                add = TRUE)
    }
    nfolds <- min(nfolds, 10L)
    set.seed(seed)
    seeds <- sample.int(.Machine$integer.max, length(train))
    list(seeds = seeds,
         foldid = lapply(seq_along(train), function(k)
             .isotwas_folds(length(train[[k]]), nfolds, seeds[k])$foldid))
}

#' Nested cross-validated predictions
#'
#' @param X n x p matrix, as the method was given it
#' @param Y n x q matrix, as the method fitted it
#' @param train list, one vector of training-row indices per outer fold
#' @param refit function(X, Y, folds, seed) that runs the method's tuning
#'   and fitting on the given rows, with `folds` as its cross-validation
#'   fold labels, and returns its p x q coefficient matrix on the columns of
#'   that X, or list(coef, intercept) for a method whose own intercept is
#'   not mean(Y) - mean(X) B. It is run inside .unnested().
#' @param seed seed of the inner folds
#' @param par,n.cores run the outer folds in parallel
#' @return n x q matrix of held-out predictions. Each fold's intercept is
#'   the refit's own if it returns one, and otherwise the one that fits its
#'   training samples given the coefficients, mean(Y) - mean(X) B: the
#'   intercept of the glmnet methods, mrce, sgl, mtlasso's fast backend,
#'   graph_reg, spls and stacking (whose weights sum to 1).
#' @noRd
.nested_cv_pred <- function(X, Y, train, refit, seed, par = FALSE,
                            n.cores = 1L) {
    X <- as.matrix(X)
    Y <- as.matrix(Y)
    n <- nrow(X)
    nfolds <- length(train)
    inner <- .inner_folds(train, nfolds, seed)
    outer_memo <- .isotwas_cache$memo

    run_fold <- function(k) {
        tr <- train[[k]]
        te <- setdiff(seq_len(n), tr)
        X_tr <- X[tr, , drop = FALSE]
        Y_tr <- Y[tr, , drop = FALSE]
        # A SNP that does not vary in the training samples cannot be fitted.
        # With none left the fold predicts the training mean, as it does with
        # one left for a method that cannot fit a single column (glmnet).
        keep <- which(apply(X_tr, 2, stats::sd) > 0)
        B <- matrix(0, ncol(X), ncol(Y))
        a0 <- NULL
        if (length(keep) > 0) {
            # Fits on these rows must not replace the run's shared
            # cross-products
            if (!is.null(outer_memo)) .glmnet_memo_start(outer_memo$compress)
            fit <- function() {
                .unnested(refit(X_tr[, keep, drop = FALSE], Y_tr,
                                inner$foldid[[k]], inner$seeds[k]))
            }
            r <- if (length(keep) > 1) fit() else
                tryCatch(fit(), error = function(e) 0)
            if (is.list(r) && !is.data.frame(r)) {
                a0 <- r$intercept
                r <- r$coef
                stopifnot(length(a0) == ncol(Y))
            }
            r <- as.matrix(r)
            stopifnot(nrow(r) == length(keep) || length(r) == 1L)
            B[keep, ] <- r
        }
        if (is.null(a0)) a0 <- colMeans(Y_tr) - drop(colMeans(X_tr) %*% B)
        list(te = te,
             pred = sweep(.xb_sparse(X[te, , drop = FALSE], B), 2, a0, "+"))
    }

    on.exit(.isotwas_cache$memo <- outer_memo, add = TRUE)
    if (par && !is.null(n.cores) && n.cores > 1) {
        res <- .mclapply_seeded(seq_len(nfolds), run_fold,
                                mc.cores = min(n.cores, nfolds), seed = seed)
    } else {
        rng <- if (exists(".Random.seed", envir = globalenv(),
                          inherits = FALSE))
            get(".Random.seed", envir = globalenv()) else NULL
        res <- lapply(seq_len(nfolds), run_fold)
        if (!is.null(rng)) assign(".Random.seed", rng, envir = globalenv())
    }
    # mclapply returns a try-error for a fold that failed and NULL for a
    # child that died
    failed <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"),
                     logical(1))
    if (any(failed)) {
        r <- res[[which(failed)[1]]]
        stop("nested cross-validation failed in fold ", which(failed)[1],
             if (!is.null(r)) paste0(": ", as.character(r)))
    }

    pred <- matrix(NA_real_, n, ncol(Y), dimnames = list(NULL, colnames(Y)))
    for (r in res) pred[r$te, ] <- r$pred
    if (anyNA(pred)) stop("nested cross-validation: the folds do not hold ",
                          "out every sample once")
    pred
}

#' Score a model by nested cross-validation
#'
#' Replaces each transcript's predicted, r2 and pvalue with those of the
#' nested cross-validated predictions (see .nested_cv_pred()), and rebuilds
#' the summary. A transcript whose fit to all samples has no weights keeps
#' an R2 of 0. Call it before .drop_null_fits(), which then judges the
#' nested predictions.
#'
#' Every refit returns the coefficients its tuning chose, before
#' .drop_null_fits(), so each method's folds are judged alike.
#'
#' @param model an isotwas_model, transcripts in the column order of Y
#' @param r2_method,floor_r2 how the method scores R2 (see .score_r2())
#' @inheritParams .nested_cv_pred
#' @return the isotwas_model
#' @noRd
.nest_cv <- function(model, X, Y, train, refit, seed, r2_method = 'refit',
                     floor_r2 = FALSE, par = FALSE, n.cores = 1L) {
    Y <- as.matrix(Y)
    pred <- .nested_cv_pred(X, Y, train, refit, seed, par, n.cores)
    for (i in seq_along(model$transcripts)) {
        scored <- .score_r2(Y[, i], pred[, i], method = r2_method)
        r2 <- if (floor_r2) max(0, scored$R2) else scored$R2
        w <- model$transcripts[[i]]$weights
        if (is.null(w) || nrow(w) == 0) r2 <- 0
        model$transcripts[[i]]$predicted <- pred[, i]
        model$transcripts[[i]]$r2 <- r2
        model$transcripts[[i]]$pvalue <- scored$P
        model$summary$r2[i] <- r2
        model$summary$pvalue[i] <- scored$P
    }
    if (is.data.frame(model$best_methods)) {
        model$best_methods$r2 <- model$summary$r2
    }
    model$nested_cv <- TRUE
    model$cv_mode <- "nested"
    model
}
