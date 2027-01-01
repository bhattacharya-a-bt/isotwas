#' Sparse partial least squares for multivariate_spls and stacking
#'
#' .spls_fit() and .cv_spls() compute what spls::spls() and spls::cv.spls()
#' (2.3-2; select = "pls2", fit = "simpls", kappa = 0.5, no scaling) compute
#' on well-conditioned data, and draw the same folds. They differ where the
#' package breaks down:
#' \itemize{
#'   \item X'Y is normalised by its largest entry, not its median, which is
#'     0 when most SNPs are constant or carry no signal;
#'   \item the direction search keeps the package's tolerance and 100 steps, but
#'     reports a search that cycles or runs out of steps;
#'   \item components stop at the numerical rank of the selected SNPs, or once
#'     they have used up X'Y. pls::simpls.fit() returns NaN or arbitrary
#'     coefficients there (perfect LD, orthogonal SNPs);
#'   \item K and eta are chosen among the pairs that attain the minimum error.
#' }
#'
#' @noRd
NULL

#' Soft threshold at eta times the largest absolute entry (spls:::ust)
#' @noRd
.spls_ust <- function(b, eta) sign(b) * pmax(abs(b) - eta * max(abs(b)), 0)

#' Sparse direction vector (spls:::spls.dv with kappa = 0.5)
#'
#' Thresholded power iteration on M = Z Z'. Only which entries are nonzero
#' matters to the caller.
#'
#' The package divides Z by its median absolute entry, not its largest. c is
#' quadratic in Z, so tol is rescaled by the squared ratio of the two. It
#' applies as is when the median is 0. A tiny positive median can put the
#' threshold below floating-point resolution.
#' @param Z X'Y, not all 0
#' @param tol largest absolute change in c between steps at convergence, on
#'   the package's scale
#' @return list(c, converged); converged is FALSE when the iterates return to
#'   an earlier one (a checkpoint renewed at steps 1, 2, 4, 8, ...) or do not
#'   settle within maxstep
#' @noRd
.spls_dv <- function(Z, eta, tol = 1e-04, maxstep = 100) {
    stopifnot(maxstep >= 1)
    Z <- Z / max(abs(Z))
    if (ncol(Z) == 1) return(list(c = drop(.spls_ust(Z, eta)), converged = TRUE))
    med <- stats::median(abs(Z))
    if (med > 0) tol <- tol * med^2
    M <- function(v) drop(Z %*% crossprod(Z, v))
    # the usual start, M 1, unless it cancels; then the largest row of Z
    a <- M(rep(1, nrow(Z)))
    if (max(abs(a)) <= 1e-10) a <- M(seq_len(nrow(Z)) == which.max(rowSums(Z^2)))
    # the first iterate has none before it to be compared with
    old <- checkpoint <- rep(Inf, nrow(Z))
    for (i in seq_len(maxstep)) {
        c <- .spls_ust(M(a / sqrt(sum(a^2))), eta)
        if (max(abs(c - old)) <= tol) return(list(c = c, converged = TRUE))
        # An exact repeat cycles; a near return may still converge.
        if (identical(c, checkpoint)) break
        if (bitwAnd(i, i - 1L) == 0L) checkpoint <- c
        old <- c
        a <- M(c)
    }
    list(c = c, converged = FALSE)
}

#' SIMPLS coefficients, stopping when no further component exists
#'
#' As pls::simpls.fit(x, y, ncomp) on centred data. Each component lowers the
#' rank of S = x'y, so none is left once S is 0; one whose score x r is
#' negligible for the size of r lies outside the numerical rank of x.
#' @param S crossprod(x, y)
#' @noRd
.simpls_coef <- function(x, y, S, ncomp) {
    beta <- matrix(0, ncol(x), ncol(y))
    V <- matrix(0, ncol(x), 0)
    size_S <- max(abs(S))
    size_x <- sqrt(max(colSums(x^2)))
    for (a in seq_len(ncomp)) {
        if (max(abs(S)) <= 1e-10 * size_S) break
        r <- S %*% eigen(crossprod(S / size_S), symmetric = TRUE)$vectors[, 1]
        r <- r / sqrt(sum(r^2))
        score <- x %*% r
        norm <- sqrt(sum(score^2))
        if (norm <= 1e-07 * size_x) break
        score <- score / norm
        beta <- beta + (r / norm) %*% crossprod(score, y)
        v <- crossprod(x, score)
        v <- v - V %*% crossprod(V, v)
        v <- v / sqrt(sum(v^2))
        V <- cbind(V, v)
        S <- S - v %*% crossprod(v, S)
    }
    beta
}

#' Centre a training set; its X'Y does not depend on eta or K
#' @noRd
.spls_prep <- function(x, y) {
    x <- as.matrix(x)
    y <- as.matrix(y)
    if (anyNA(x) || anyNA(y)) stop("sPLS: X and Y must not have missing values")
    x <- .centre_cols(x)
    y <- .centre_cols(y)
    Z <- crossprod(x$x, y$x)
    # a covariance within rounding error of 0 is no signal to fit
    Z[abs(Z) <= 1e-12 * sqrt(outer(colSums(x$x^2), colSums(y$x^2)))] <- 0
    list(x = x$x, y = y$x, meanx = x$mean, mu = y$mean, Z = Z)
}

#' Fit sPLS with 1 to K components to a prepared training set
#'
#' @return list(betahat, betamat (betahat for each number of components), A
#'   (selected SNPs), intercept, unconverged (direction searches that did not
#'   converge))
#' @noRd
.spls_fit <- function(prep, K, eta) {
    if (eta < 0 || eta >= 1) stop("eta should be between 0 and 1!")
    x <- prep$x
    y <- prep$y
    beta <- matrix(0, ncol(x), ncol(y))
    betamat <- list()
    A <- integer(0)
    unconverged <- 0
    for (k in seq_len(K)) {
        Z <- if (k == 1) prep$Z else
            crossprod(x, y - x[, A, drop = FALSE] %*% beta[A, , drop = FALSE])
        # with no covariance left to explain, more components change nothing
        if (any(prep$Z != 0) && max(abs(Z)) > 1e-10 * max(abs(prep$Z))) {
            dv <- .spls_dv(Z, eta)
            unconverged <- unconverged + !dv$converged
            A <- sort(union(A, which(dv$c != 0)))
            beta[A, ] <- .simpls_coef(x[, A, drop = FALSE], y,
                                      prep$Z[A, , drop = FALSE], k)
        }
        betamat[[k]] <- beta
    }
    list(betahat = beta, betamat = betamat, A = A,
         intercept = prep$mu - drop(crossprod(beta, prep$meanx)),
         unconverged = unconverged)
}

#' Choose K and eta by cross-validation (spls::cv.spls)
#'
#' Draws its folds with the same single call to sample() as cv.spls, unless
#' foldid gives them. Among the (K, eta) pairs with the minimum error, takes
#' the smallest K and then the largest eta.
#' @param foldid optional fold labels 1..fold, one per row
#' @return list(mspemat, eta.opt, K.opt, unconverged)
#' @noRd
.cv_spls <- function(x, y, fold, K, eta, foldid = NULL) {
    x <- as.matrix(x)
    y <- as.matrix(y)
    n <- nrow(x)
    held_out <- if (is.null(foldid)) {
        split(sample(1:n), rep(1:fold, length = n))
    } else {
        split(seq_len(n), foldid)
    }
    unconverged <- 0
    mspemat <- matrix(0, length(eta), length(K),
                      dimnames = list(paste("eta=", eta), paste("K =", K)))
    for (omit in held_out) {
        prep <- .spls_prep(x[-omit, , drop = FALSE], y[-omit, , drop = FALSE])
        newx <- sweep(x[omit, , drop = FALSE], 2, prep$meanx)
        newy <- sweep(y[omit, , drop = FALSE], 2, prep$mu)
        for (i in seq_along(eta)) {
            fit <- .spls_fit(prep, max(K), eta[i])
            unconverged <- unconverged + fit$unconverged
            mspemat[i, ] <- mspemat[i, ] + vapply(fit$betamat[K], function(b)
                mean((newy - newx %*% b)^2), 0) / length(held_out)
        }
    }
    best <- which(mspemat == min(mspemat), arr.ind = TRUE)
    best <- best[order(K[best[, 2]], -eta[best[, 1]])[1], ]
    list(mspemat = mspemat, eta.opt = eta[best[[1]]], K.opt = K[best[[2]]],
         unconverged = unconverged)
}

#' Report direction searches that did not converge
#' @noRd
.spls_warn <- function(unconverged) {
    if (unconverged > 0) {
        warning("sPLS: ", unconverged, " direction search(es) cycled or ran ",
                "out of iterations; their last iterates were used",
                call. = FALSE)
    }
}
