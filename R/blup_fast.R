#' Ridge BLUP for many responses sharing one design
#'
#' For each response y (a column of Y), univariate_blup fits
#' y = 1 b + X u + e with u ~ N(0, s2u I), e ~ N(0, s2e I) and the variances
#' estimated by REML: ridge regression BLUP, which is what
#' rrBLUP::mixed.solve(y, Z = X, K = diag(m)) computes (rrBLUP 4.6.3).
#' mixed.solve redoes its decompositions for every response, although they
#' depend only on X. Here .blup_prep() decomposes X once per design and
#' .blup_solve() finishes each response, in five steps.
#'
#' 1. Centre. Replace X by Xc = X - 1 xbar'. This only moves the intercept
#' (b becomes b + xbar'u), so u, the REML estimate and the fitted values do
#' not change. It makes Xc'1 = 0, which simplifies everything below.
#'
#' 2. Decompose. mixed.solve needs the spectrum of H0 = Z K Z' = Xc Xc' and
#' that of S H0 S, where S = I - 11'/n removes the intercept. Because
#' Xc'1 = 0, S H0 S = H0, so both are the nonzero eigenvalues d2 of Xc Xc'
#' plus zeros. .blup_prep() takes d2 from the smaller of Xc'Xc (n > m,
#' eigenvectors V) and Xc Xc' (n <= m, eigenvectors U), dropping eigenvalues
#' within rounding error of zero.
#'
#' 3. Estimate the variances. With lambda = s2e / s2u, mixed.solve's REML
#' objective depends on y only through omega = U'y, its projections on the
#' eigenvectors for d2, and tail = ||Sy||^2 - sum(omega^2), the part in the
#' n - 1 - length(d2) zero directions. (In the n > m branch,
#' U'y = diag(1 / d) V'Xc'y.) The objective can have several minima, and
#' mixed.solve's single optimize() call can stop at the wrong one or short
#' of an end of its range. .blup_lambda() compares refined grid minima and
#' both endpoints over the same range.
#'
#' 4. Solve. H = H0 + lambda I has 1 as an eigenvector, so the GLS intercept
#' is mean(y), and the marker effects u = Xc'(Xc Xc' + lambda I)^-1 y are
#' \itemize{
#'   \item n > m: u = V diag(1 / (d2 + lambda)) V'Xc'y;
#'   \item n <= m: u = Xc'U diag(1 / (d2 + lambda)) U'y.
#' }
#'
#' 5. Return to the scale of X. u is the same for X and Xc; the intercept
#' for X is mean(y) - xbar'u, so X %*% u + intercept is the fitted value. A
#' monomorphic SNP gets a weight of exactly 0.
#'
#' Where mixed.solve finds the global optimum, fitted values match it to
#' about 1e-6 relative, and weights to the precision of its optimize()
#' search (about 1e-4 relative at worst). In its "cholesky" branch
#' (n > m + 1) mixed.solve adds 1e-6 to the diagonal of K; that rescales H0
#' by 1 + 1e-6, which REML absorbs into lambda, so only the search path
#' differs.
#'
#' Up to isotwas 2.0.0 the prior was K = X'X / (m - 1) on uncentred dosages;
#' NEWS.md says why it was replaced.
#'
#' @noRd
NULL

#' Ridge BLUP weights and intercepts for every column of Y
#'
#' A response with missing values is fitted on its observed rows, as
#' mixed.solve drops them; responses with the same missing rows share one
#' decomposition. A response with no observed values gets weights 0 and an
#' NA intercept.
#'
#' @param Y n x G matrix of responses
#' @param X n x m matrix of SNP dosages, no missing values
#' @return list(weights = m x G matrix of marker effects, on the scale of X;
#'   intercept = length-G vector)
#' @noRd
.blup_fit <- function(Y, X) {
    Y <- as.matrix(Y)
    X <- as.matrix(X)
    if (anyNA(X)) {
        stop("univariate_blup: X has missing values; impute them first")
    }
    if (!anyNA(Y)) return(.blup_solve(.blup_prep(X), Y))

    out <- list(weights = matrix(0, ncol(X), ncol(Y)),
                intercept = rep(NA_real_, ncol(Y)))
    miss <- is.na(Y)
    pattern <- apply(miss, 2, function(z) paste(which(z), collapse = ","))
    for (cols in split(seq_len(ncol(Y)), pattern)) {
        ok <- !miss[, cols[1]]
        if (!any(ok)) next
        fit <- .blup_solve(.blup_prep(X[ok, , drop = FALSE]),
                           Y[ok, cols, drop = FALSE])
        out$weights[, cols] <- fit$weights
        out$intercept[cols] <- fit$intercept
    }
    out
}

#' Centre columns; a constant one becomes exactly 0, with its exact mean
#'
#' @param x numeric matrix with at least one row
#' @return list(x, mean, constant)
#' @noRd
.centre_cols <- function(x) {
    constant <- colSums(x != rep(x[1, ], each = nrow(x))) == 0
    mean <- ifelse(constant, x[1, ], colMeans(x))
    list(x = sweep(x, 2, mean), mean = mean, constant = constant)
}

#' @param X n x m design (SNP dosages), no missing values
#' @return a decomposition for .blup_solve()
#' @noRd
.blup_prep <- function(X) {
    X <- as.matrix(X)
    n <- nrow(X)
    m <- ncol(X)
    if (n < 1) stop("univariate_blup: no samples to fit")
    centred <- .centre_cols(X)
    Xc <- centred$x
    branch <- if (n > m) "XtX" else "XXt"
    e <- eigen(if (branch == "XtX") crossprod(Xc) else tcrossprod(Xc),
               symmetric = TRUE)
    # eigenvalues within rounding error of zero are the directions of H0
    # that mixed.solve gives theta = 0, or as good as
    tol <- max(abs(e$values)) * max(n, m) * .Machine$double.eps * 8
    keep <- which(e$values > tol)
    # Xc has rank n - 1 at most: in the XX' branch the direction 1 must
    # never be kept, even if rounding lifts it above tol
    if (branch == "XXt") keep <- utils::head(keep, n - 1)
    list(branch = branch, n = n, xbar = centred$mean, Xc = Xc,
         mono = centred$constant,
         d2 = e$values[keep], E = e$vectors[, keep, drop = FALSE])
}

#' REML estimate of lambda for one response
#'
#' Minimises mixed.solve's f.REML, with the n_tail theta = 0 directions,
#' whose squared projections sum to tail, summed into one term. The grid
#' can miss narrow minima between points.
#'
#' @param omega.sq squared projections of the response on the eigenvectors
#' @param d2 eigenvalues
#' @param bounds search interval for lambda, as mixed.solve
#' @noRd
.blup_lambda <- function(omega.sq, d2, tail, n_tail, bounds = c(1e-09, 1e+09)) {
    reml <- function(log_lambda) {
        v <- outer(d2, exp(log_lambda), "+")
        (length(d2) + n_tail) *
            log(colSums(omega.sq / v) + tail / exp(log_lambda)) +
            colSums(log(v)) + n_tail * log_lambda
    }
    # Grid points at most 0.5 apart in natural log of lambda, a heuristic
    # maximum spacing: 84 points, including both ends, for the default bounds
    n <- 1L + ceiling(diff(log(bounds)) / 0.5)
    grid <- seq(log(bounds[1]), log(bounds[2]), length.out = n)
    f <- reml(grid)
    valleys <- which(f <= c(Inf, f[-n]) & f <= c(f[-1], Inf))
    refined <- vapply(valleys, function(i) {
        stats::optimize(reml, grid[c(max(i - 1, 1), min(i + 1, n))],
                        tol = 1e-07)$minimum
    }, 0)
    candidates <- c(grid[c(1, n)], refined)
    exp(candidates[which.min(reml(candidates))])
}

#' @param prep output of .blup_prep()
#' @param Y n x G matrix of responses, no missing values
#' @return list(weights = m x G matrix, intercept = length-G vector), as
#'   .blup_fit()
#' @noRd
.blup_solve <- function(prep, Y) {
    d2 <- prep$d2
    centred <- .centre_cols(as.matrix(Y))
    Sy <- centred$x
    n_tail <- prep$n - 1 - length(d2)
    xtx <- prep$branch == "XtX"
    # U'y, or in the X'X branch V'Xc'y = diag(d) U'y
    t_y <- crossprod(prep$E, if (xtx) crossprod(prep$Xc, Sy) else Sy)
    omega.sq <- if (xtx) t_y^2 / d2 else t_y^2
    ss <- colSums(Sy^2)
    tail <- ss - colSums(omega.sq)
    # an exact fit leaves only rounding error
    tail[n_tail == 0 | tail <= ss * prep$n * .Machine$double.eps * 8] <- 0

    r <- matrix(0, length(d2), ncol(Sy))
    # no genetic variation, or a constant response: u = 0
    for (k in which(!centred$constant & length(d2) > 0)) {
        lambda <- .blup_lambda(omega.sq[, k], d2, tail[k], n_tail)
        r[, k] <- t_y[, k] / (d2 + lambda)
    }
    u <- prep$E %*% r
    if (!xtx) u <- crossprod(prep$Xc, u)
    u[prep$mono, ] <- 0
    list(weights = unname(u),
         intercept = unname(centred$mean) - drop(crossprod(u, prep$xbar)))
}
