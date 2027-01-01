#' Nested cross-validation for the fitting methods
#'
#' Plain CV reuses tuning predictions, which can inflate scores.
#' Nested CV retunes on each outer training set before predicting its
#' holdout. Both modes estimate the final weights on all samples.
#'
#' @name nested_cv
#' @keywords internal
#' @noRd
NULL

#' Allow nesting only outside an outer-fold refit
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
    nfolds <- min(nfolds, 10L)
    .with_saved_rng({
        set.seed(seed)
        seeds <- sample.int(.Machine$integer.max, length(train))
        list(seeds = seeds,
             foldid = lapply(seq_along(train), function(k)
                 .isotwas_folds(length(train[[k]]), nfolds, seeds[k])$foldid))
    })
}

#' Nested cross-validated predictions
#'
#' @param X n x p matrix, as the method was given it
#' @param Y n x q matrix, as the method fitted it
#' @param train list, one vector of training-row indices per outer fold
#' @param refit Function of X, Y, folds and seed returning a coefficient
#'   matrix or list(coef, intercept) after tuning.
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

    # A forked worker loses its warnings, so each fold returns its own, and
    # each distinct one is raised once when all folds are done
    run_fold <- function(k) {
        warned <- character()
        tr <- train[[k]]
        te <- setdiff(seq_len(n), tr)
        X_tr <- X[tr, , drop = FALSE]
        Y_tr <- Y[tr, , drop = FALSE]
        # A SNP that does not vary in the training samples cannot be fitted.
        # With none left the fold predicts the training mean, as it does with
        # one left for a method that cannot fit a single column (glmnet).
        keep <- .varying(X_tr)
        B <- matrix(0, ncol(X), ncol(Y))
        a0 <- NULL
        if (length(keep) > 0) {
            # Fits on these rows must not replace the run's shared
            # cross-products
            if (!is.null(outer_memo)) .glmnet_memo_start(outer_memo$compress)
            # A refit that also estimates from other data on these samples
            # (mrce's Omega) takes their row indices as `rows`
            fit <- function() {
                Xk <- X_tr[, keep, drop = FALSE]
                .unnested(if ("rows" %in% names(formals(refit))) {
                    refit(Xk, Y_tr, inner$foldid[[k]], inner$seeds[k], rows = tr)
                } else refit(Xk, Y_tr, inner$foldid[[k]], inner$seeds[k]))
            }
            failed <- function(e) {
                msg <- conditionMessage(e)
                if (length(keep) == 1 &&
                    grepl("2 or more columns", msg, fixed = TRUE)) {
                    warning("only one SNP varies in a training fold and ",
                            "glmnet needs two; the training mean was used",
                            call. = FALSE)
                    return(matrix(0, 1, ncol(Y)))
                }
                stop("nested cross-validation failed in fold ", k, ": ",
                     paste(c(msg, unique(warned)), collapse = "; warning: "),
                     call. = FALSE)
            }
            r <- withCallingHandlers(
                tryCatch(fit(), error = failed),
                warning = function(w) {
                    warned <<- c(warned, conditionMessage(w))
                    invokeRestart("muffleWarning")
                })
            if (is.list(r) && !is.data.frame(r)) {
                a0 <- r$intercept
                r <- r$coef
                stopifnot(length(a0) == ncol(Y))
            }
            r <- as.matrix(r)
            # one SNP's coefficients may come as a vector over responses
            if (length(keep) == 1) r <- t(as.vector(r))
            stopifnot(dim(r) == c(length(keep), ncol(Y)))
            B[keep, ] <- r
        }
        if (is.null(a0)) a0 <- colMeans(Y_tr) - drop(colMeans(X_tr) %*% B)
        list(te = te, warned = warned,
             pred = sweep(.xb_sparse(X[te, , drop = FALSE], B), 2, a0, "+"))
    }

    on.exit(.isotwas_cache$memo <- outer_memo, add = TRUE)
    if (par && !is.null(n.cores) && n.cores > 1) {
        res <- .mclapply_seeded(seq_len(nfolds), run_fold,
                                mc.cores = min(n.cores, nfolds), seed = seed)
    } else {
        # Restore the initial RNG state, including an absent seed.
        res <- .with_saved_rng(lapply(seq_len(nfolds), run_fold))
    }
    for (msg in unique(unlist(lapply(res, `[[`, "warned")))) {
        warning("nested cross-validation: ", msg, call. = FALSE)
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
