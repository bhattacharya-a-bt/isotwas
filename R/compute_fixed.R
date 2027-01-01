#' Multivariate regression with covariance estimate
#'
#' Fit multivariate lasso at a fixed penalty and response precision.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param lam2 numeric, lambda penalty for LASSO
#' @param Omega matrix, symmetric precision of Y
#' @param tol.in numeric, tolerance for objective difference
#' @param maxit.in int, maximum number of iterations
#' @param silent logical
#'
#' @return list of MRCE estimates
#'
#' @keywords internal
#' @export
compute_fixed = function(X,
                         Y,
                         lam2,
                         Omega,
                         tol.in,
                         maxit.in,
                         silent){

    prob = .mrce_problem(.mrce_moments(X, Y), Omega)
    if (is.matrix(lam2)) lam2 = lam2[prob$snps, prob$txs, drop = FALSE]
    # constant SNPs and responses keep zero coefficients
    B = matrix(0, ncol(X), ncol(Y))
    B[prob$snps, prob$txs] = .mrce_solve(prob, lam2, tol.in, maxit.in)$Bhat
    list(Bhat = B, muhat = as.numeric(prob$my - crossprod(B, prob$mx)),
         Omega = Omega, mx = prob$mx, my = prob$my)
}

#' Multivariate regression with covariance estimate (precomputed matrices)
#'
#' Optimized version that accepts precomputed XtX and XtY*Omega matrices
#' to avoid redundant computation in cross-validation loops.
#'
#' @param xtx matrix, precomputed crossprod(X) after centering
#' @param xtyom matrix, precomputed crossprod(X,Y) \%*\% Omega after centering
#' @param tolmult numeric, precomputed sum(crossprod(Y)*Omega) for tolerance scaling
#' @param n int, number of samples
#' @param p int, number of SNPs
#' @param q int, number of isoforms
#' @param lam2 numeric, lambda penalty for LASSO
#' @param Omega matrix, symmetric precision used to compute \code{xtyom}
#'   and \code{tolmult}
#' @param tol.in numeric, tolerance for objective difference
#' @param maxit.in int, maximum number of iterations
#' @param silent logical
#' @param B0 matrix, initial coefficient matrix for warm starts (NULL for zeros)
#' @param mx vector, precomputed column means of X
#' @param my vector, precomputed column means of Y
#'
#' @return list of MRCE estimates
#'
#' @keywords internal
#' @export
compute_fixed_precomputed = function(xtx,
                                     xtyom,
                                     tolmult,
                                     n,
                                     p,
                                     q,
                                     lam2,
                                     Omega,
                                     tol.in,
                                     maxit.in,
                                     silent,
                                     B0 = NULL,
                                     mx,
                                     my){

    .fixed_precomputed(xtx, xtyom, tolmult, n, p, q, lam2,
                       .mrce_precision(Omega, q), tol.in, maxit.in, silent,
                       B0, mx, my)
}

#' compute_fixed_precomputed() for an Omega from .mrce_precision()
#' @noRd
.fixed_precomputed = function(xtx, xtyom, tolmult, n, p, q, lam2, Omega,
                              tol.in, maxit.in, silent, B0, mx, my){

    # rblasso() would recycle inputs of the wrong size
    if (any(dim(xtx) != p) || any(dim(xtyom) != c(p, q)) ||
        any(dim(Omega) != q) ||
        (is.matrix(lam2) && any(dim(lam2) != c(p, q)))) {
        stop("xtx, xtyom, Omega and lam2 must match p = ", p, " and q = ", q)
    }
    nlam = if (is.matrix(lam2)) n * lam2 else matrix(n * lam2, p, q)

    tol_scaled = tol.in * tolmult

    new.B = rblasso(s = xtx,
                    m = xtyom,
                    om = Omega,
                    nlam = nlam,
                    n = n,
                    B0 = B0,
                    soft = NULL,
                    tol = tol_scaled,
                    maxit = maxit.in,
                    quiet = silent)$B

    muhat = as.numeric(my - crossprod(new.B, mx))

    return(list(Bhat = new.B,
                muhat = muhat,
                Omega = Omega,
                mx = mx,
                my = my))
}
