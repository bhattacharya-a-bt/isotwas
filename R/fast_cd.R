#' Compiled row-wise coordinate descent
#'
#' What multivariate_sgl, multivariate_mtlasso (fast backend) and
#' multivariate_graph_reg have in common: preparing a training set, solving
#' for given penalties (src/rowcd.c), predicting held-out samples and
#' assembling the model. Penalties and their paths belong to each method.
#'
#' @name fast_cd
#' @keywords internal
#' @noRd
NULL

#' Check and name the inputs
#' @noRd
.cd_inputs <- function(X, Y) {
    X <- as.matrix(X)
    Y <- as.matrix(Y)
    if (!all(is.finite(X)) || !all(is.finite(Y))) {
        stop("X and Y must not contain missing or infinite values")
    }
    if (nrow(X) != nrow(Y) || !length(X) || !length(Y)) {
        stop("X and Y must be non-empty, with one row per sample in both")
    }
    if (is.null(colnames(X))) colnames(X) <- paste0("SNP", seq_len(ncol(X)))
    if (is.null(colnames(Y))) {
        colnames(Y) <- paste0("Transcript", seq_len(ncol(Y)))
    }
    list(X = X, Y = Y)
}

#' Stop unless a tuning argument is finite and in range
#' @param path logical, is a vector allowed?
#' @noRd
.cd_check <- function(x, name, lower = 0, upper = Inf, path = FALSE) {
    if (!is.numeric(x) || !length(x) || (length(x) > 1 && !path) ||
        !all(is.finite(x) & x >= lower & x <= upper)) {
        stop(name, " must be ", if (path) "finite numbers" else "one finite number",
             " from ", signif(lower, 3), " to ", upper, call. = FALSE)
    }
}

#' Factor by which a path starts above the smallest all-zero penalty
#'
#' At that penalty itself, the rounding of X'Y can leave coefficients near
#' 1e-16 in place of zeros.
#' @noRd
.cd_slack <- 1 + 1e-10

#' Training rows per fold: drawn from the current RNG state, or as given
#'
#' Given folds draw nothing: the callers' later draws all set their own seed.
#' @noRd
.cd_folds <- function(n, nfolds, folds) {
    if (is.null(folds)) {
        folds <- caret::createFolds(seq_len(n), k = nfolds, returnTrain = TRUE)
    }
    folds <- .as_folds(folds, n)
    held <- tabulate(folds$foldid, length(folds$train))
    if (any(held == 0 | held == n)) {
        stop("folds: every fold needs training and held-out samples")
    }
    folds$train
}

#' A problem for .cd_solve(), from matrices that are already centred
#'
#' An environment, so that X'X, once .cd_solve() has formed it, serves the
#' later fits to the same samples.
#' @noRd
.cd_data <- function(X, Y) {
    storage.mode(X) <- "double"
    storage.mode(Y) <- "double"
    n <- nrow(X)
    p <- ncol(X)
    list2env(list(X = X, Y = Y, d = colSums(X^2) / n, G = NULL, XtY = NULL,
                  # cost of X'X in the solver's multiplications: n p^2 / 2 of
                  # them, taken as 16 times faster in BLAS than in the
                  # solver's serial loops; see .cd_solve()
                  budget = if (.use_gram(p)) n * p^2 / 2 / 16 else Inf),
             parent = emptyenv())
}

#' Centre (and scale) one training set by its own means (and SDs)
#' @noRd
.cd_train <- function(X, Y, rows = seq_len(nrow(X)), standardize = FALSE) {
    centre <- function(M) {
        # A constant column must be exactly 0: subtracting a rounded mean
        # can leave noise, which scaling would then blow up
        constant <- colSums(M != rep(M[1, ], each = nrow(M))) == 0
        M <- scale(M, center = TRUE, scale = FALSE)
        M[, constant] <- 0
        M
    }
    X <- centre(X[rows, , drop = FALSE])
    Y <- centre(Y[rows, , drop = FALSE])
    x_mean <- attr(X, "scaled:center")
    y_mean <- attr(Y, "scaled:center")
    x_sd <- rep(1, ncol(X))
    if (standardize) {
        x_sd <- sqrt(colSums(X^2) / (nrow(X) - 1))
        x_sd[!(x_sd > 0)] <- 1
        X <- sweep(X, 2, x_sd, "/")
    }
    cd <- .cd_data(X, Y)
    cd$x_mean <- x_mean
    cd$x_sd <- x_sd
    cd$y_mean <- y_mean
    cd
}

#' X %*% B over the rows of B that are not all zero
#'
#' The skipped rows add exact zeros, so the product is X %*% B.
#' @noRd
.xb_sparse <- function(X, B) {
    nz <- which(rowSums(B != 0) > 0)
    X[, nz, drop = FALSE] %*% B[nz, , drop = FALSE]
}

#' Run the compiled solver
#'
#' Sweeps start from the residuals, which needs no X'X: a fit that stays at
#' zero, or takes few sweeps, is done before X'X would pay for itself. Once
#' the sweeps on this training set have cost as much more than covariance
#' ones as forming X'X does, X'X is formed and the fit continues from it.
#' Each fit makes at least one residual sweep first, even with the budget
#' spent, so a path of all-zero fits never forms X'X, however long. The
#' iterates are the same either way.
#'
#' @param cd output of .cd_data() or .cd_train()
#' @param pars numeric c(l1, l2, lg); l2 is the group penalty if L is NULL,
#'   and the ridge penalty otherwise
#' @param L q x q Laplacian, or NULL for the sparse group lasso
#' @param B0 p x q warm start, or NULL for zeros
#'
#' @return list(B, converged)
#' @noRd
.cd_solve <- function(cd, pars, L = NULL, B0 = NULL, max_iter, tol) {
    if (is.null(B0)) B0 <- matrix(0, ncol(cd$X), ncol(cd$Y))
    storage.mode(B0) <- "double"
    if (!is.null(L)) storage.mode(L) <- "double"
    run <- function(B, max_iter) {
        .Call("isotwas_rowcd", cd$X, cd$Y, cd$G, cd$XtY, B, cd$d,
              as.double(pars), L, as.integer(max_iter), as.double(tol),
              cd$budget, PACKAGE = "isotwas")
    }
    fit <- run(B0, max_iter)
    if (is.null(cd$G)) {
        cd$budget <- cd$budget - fit$saved
        if (!fit$converged && fit$iter < max_iter) {
            cd$G <- crossprod(cd$X)
            cd$XtY <- crossprod(cd$X, cd$Y)
            fit <- run(fit$B, max_iter - fit$iter)
        }
    }
    fit[c("B", "converged")]
}

#' Predict new samples from a fit to the training set cd
#' @noRd
.cd_predict <- function(cd, X, B) {
    B <- B / cd$x_sd
    sweep(.xb_sparse(X, B), 2, cd$y_mean - drop(crossprod(B, cd$x_mean)), "+")
}

#' Held-out error along a warm-started path
#'
#' @param pars matrix, one row of .cd_solve() penalties per fit
#' @param X,Y the held-out samples, as the method was given them
#' @return list(mse, converged), mse one row per fit and one column per
#'   transcript
#' @noRd
.cd_path <- function(cd, pars, L = NULL, X, Y, max_iter) {
    mse <- matrix(0, nrow(pars), ncol(Y))
    converged <- TRUE
    B <- NULL
    for (i in seq_len(nrow(pars))) {
        fit <- .cd_solve(cd, pars[i, ], L, B, max_iter, tol = 1e-4)
        B <- fit$B
        converged <- converged && fit$converged
        mse[i, ] <- colMeans((Y - .cd_predict(cd, X, B))^2)
    }
    list(mse = mse, converged = converged)
}

#' Apply a function of the fold number to each fold
#' @noRd
.cd_over_folds <- function(nfolds, fun, par, n.cores, seed, verbose = FALSE) {
    if (par && !is.null(n.cores) && n.cores > 1) {
        return(.mclapply_seeded(seq_len(nfolds), fun,
                                mc.cores = min(n.cores, nfolds), seed = seed))
    }
    lapply(seq_len(nfolds), function(k) {
        if (verbose) cat(sprintf("  Fold %d/%d\n", k, nfolds))
        fun(k)
    })
}

#' Held-out predictions of cold fits at each fold's chosen penalties
#'
#' @param train list, training rows per fold
#' @param pars list, .cd_solve() penalties per fold
#' @return list(pred, converged)
#' @noRd
.cd_cv_pred <- function(X, Y, train, standardize, pars, L = NULL, par,
                        n.cores, seed) {
    fits <- .cd_over_folds(length(train), function(k) {
        cd <- .cd_train(X, Y, train[[k]], standardize)
        fit <- .cd_solve(cd, pars[[k]], L, max_iter = 500, tol = 1e-4)
        list(pred = .cd_predict(cd, X[-train[[k]], , drop = FALSE], fit$B),
             converged = fit$converged)
    }, par, n.cores, seed)
    pred <- matrix(0, nrow(X), ncol(Y))
    for (k in seq_along(train)) pred[-train[[k]], ] <- fits[[k]]$pred
    list(pred = pred, converged = all(vapply(fits, `[[`, NA, "converged")))
}

#' Assemble the isotwas_model
#'
#' A transcript whose weights are all below 1e-8, or whose held-out prediction
#' is constant or not positively correlated with its expression, gets a
#' P-value of 1 and is emptied by .drop_null_fits(); its prediction is kept.
#'
#' @param B p x q coefficients on the scale of X
#' @param pred n x q held-out predictions
#' @param converged,cv_converged did the final fit, and every
#'   cross-validation fit, converge? Recorded, with a warning if not.
#' @noRd
.cd_model <- function(method, X, Y, B, pred, r2_method, floor_r2, nested,
                      converged, cv_converged) {
    transcripts <- lapply(seq_len(ncol(Y)), function(j) {
        null <- max(abs(B[, j])) < 1e-8 || .no_signal(Y[, j], pred[, j])
        scored <- .score_r2(Y[, j], pred[, j], method = r2_method)
        weights <- tibble::tibble(SNP = colnames(X), Weight = B[, j])
        create_transcript_model(
            transcript_id = colnames(Y)[j],
            weights = weights[weights$Weight != 0, ],
            r2 = if (floor_r2) max(0, scored$R2) else scored$R2,
            # the two-sided test would call an anti-correlated prediction
            # significant
            pvalue = if (null) 1 else scored$P,
            predicted = pred[, j])
    })
    names(transcripts) <- colnames(Y)
    model <- create_isotwas_model(method = method, transcripts = transcripts,
                                  n_samples = nrow(X), n_snps = ncol(X))
    model <- .drop_null_fits(model, Y)
    model$coef <- matrix(B, ncol(X), ncol(Y),
                         dimnames = list(colnames(X), colnames(Y)))
    model$nested_cv <- nested
    model$cv_mode <- if (nested) "nested" else "plain"
    model$converged <- converged
    model$cv_converged <- cv_converged
    if (!converged || !cv_converged) {
        warning(method, ": coordinate descent reached its iteration limit in ",
                paste(c("the final fit", "cross-validation")[
                    !c(converged, cv_converged)], collapse = " and "),
                call. = FALSE)
    }
    model
}

#' Coordinate descent in R, to test the compiled solver against
#'
#' @param update function(g, d, b) returning the new row from the
#'   partial-residual gradient, the curvature and the current row
#' @noRd
.cd_reference <- function(X, Y, B, update, max_iter, tol,
                          d = colSums(X^2) / nrow(X)) {
    if (is.null(B)) B <- matrix(0, ncol(X), ncol(Y))
    R <- Y - X %*% B
    for (iter in seq_len(max_iter)) {
        max_change <- 0
        for (j in seq_len(ncol(X))) {
            b <- B[j, ]
            g <- as.vector(crossprod(X[, j], R)) / nrow(X) + d[j] * b
            B[j, ] <- if (d[j] > 0) update(g, d[j], b) else 0
            R <- R - outer(X[, j], B[j, ] - b)
            max_change <- max(max_change, abs(B[j, ] - b))
        }
        if (max_change < tol) break
    }
    B
}

#' @noRd
.soft <- function(g, t) sign(g) * pmax(abs(g) - t, 0)
