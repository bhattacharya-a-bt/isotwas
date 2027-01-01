#' Compute residuals for Z-scores
#'
#' Remove a fitted common SNP effect from transcript scores using generalized
#' least squares.
#'
#' @param zscores numeric, vector of Z-scores
#' @param swld matrix, second result of \code{\link{estimate_cor}} with
#'   intercept enabled.
#' @param wcor numeric, correlation matrix from estimate_cor
#'
#' @return A list of residual scores and the intercept Z-score. A degenerate
#'   design leaves the scores unchanged and the intercept statistic missing.
#'
#'
#' @export
get_resid = function(zscores, swld, wcor){
    zscores = drop(zscores)
    swld = as.matrix(swld)
    wcor = as.matrix(wcor)
    .check_scores(zscores)
    .check_wcor(wcor, length(zscores))
    if (!is.numeric(swld) || nrow(swld) != length(zscores) || !ncol(swld) ||
        !all(is.finite(swld))){
        stop('swld must be a finite matrix with one row per Z-score')
    }
    eig = .wcor_eigen(wcor)
    .residualize(.project_support(as.numeric(zscores), wcor, eig), swld, eig)
}

# GLS fit of an intercept to Z-scores whose covariance has decomposition eig.
.residualize = function(zscores, swld, eig){
    intercept = rowSums(swld)
    ### directions kept by the default tolerance of MASS::ginv
    keep = eig$values > sqrt(.Machine$double.eps) * max(eig$values)
    vectors = eig$vectors[, keep, drop = F]
    x = drop(crossprod(vectors, intercept))
    ### an intercept that cancels, or lies outside the support, cannot be
    ### estimated; with one dimension of support it would absorb the signal
    if (sum(keep) < 2 ||
        sum(x^2) <= .Machine$double.eps * sum(rowSums(abs(swld))^2)){
        warning('Intercept is degenerate; Z-scores were not residualized')
        return(list(matrix(zscores, nrow = 1),
                    matrix(NA_real_)))
    }
    x = x/sqrt(eig$values[keep])
    y = drop(crossprod(vectors, zscores))/sqrt(eig$values[keep])
    alpha = sum(x * y)/sum(x^2)
    s2 = sum((y - alpha * x)^2)/(sum(keep)-1)
    ### without residual variation the intercept has no standard error
    inter_z = if (s2 <= 1e-12 * sum(y^2)) NA_real_ else
        alpha * sqrt(sum(x^2)/s2)
    null = eig$vectors[, eig$null, drop = F]
    intercept = intercept - drop(null %*% crossprod(null, intercept))
    list(matrix(zscores - alpha * intercept, nrow = 1),
         matrix(inter_z))
}

# Eigendecomposition of a feature correlation; null marks its null space. The
# tolerance covers rounding in wcor, yet is small enough that the scores of
# near-duplicates kept apart by real variance are not called contradictory.
.wcor_eigen = function(wcor){
    eig = eigen(wcor, symmetric = T)
    if (min(eig$values) < -sqrt(.Machine$double.eps)){
        stop('Feature correlation is not positive semidefinite; check the LD')
    }
    eig$tol = max(100, dim(wcor)) * .Machine$double.eps * max(eig$values)
    eig$null = eig$values <= eig$tol
    eig
}

# Scores of linearly dependent features must obey the same dependence. Remove
# departures explained by rounding to about seven significant digits of size,
# and reject larger ones.
.project_support = function(zscores, wcor, eig, size = abs(zscores)){
    if (!any(eig$null)) return(zscores)
    ### copies are compared directly, so no other score can mask them
    copies = which(abs(wcor) >= 1 - eig$tol & upper.tri(wcor), arr.ind = T)
    i = copies[, 1]
    j = copies[, 2]
    clash = abs(zscores[i] - sign(wcor[copies]) * zscores[j]) >
        1e-6 * (1 + size[i] + size[j])

    projector = tcrossprod(eig$vectors[, eig$null, drop = F])
    gap = drop(projector %*% zscores)
    ### rounding in wcor mixes each other direction into the null space in
    ### inverse proportion to its eigenvalue
    other = drop(crossprod(eig$vectors[, !eig$null, drop = F], zscores))
    mixing = eig$tol * sum(abs(other)/eig$values[!eig$null])
    allowed = 1e-6 * (1 + drop(abs(projector) %*% size)) + mixing
    if (any(clash) || any(abs(gap) > allowed)){
        stop('Z-scores contradict the linear dependence between features; ',
             'check their signs and order')
    }
    zscores - gap
}
