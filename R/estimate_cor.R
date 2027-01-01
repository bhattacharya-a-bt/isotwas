#' Compute correlation for fine-mapping
#'
#' Calculate the correlation of genetically predicted expression under LD.
#'
#' @param wmat numeric, matrix of weights
#' @param ldmat numeric, matrix of linkage disequilibrium
#' @param intercept logical, T/F if including an intercept
#'
#' @return A list containing the transcript correlation and, if requested,
#'   the variance-standardized transposed weights times LD (otherwise NA).
#' @details Use matching SNP order and allele coding. Each transcript must
#'   have positive genetic variance. The function checks the projected
#'   correlation; the full SNP LD matrix must come from a valid reference.
#'
#'
#' @export
estimate_cor = function(wmat,ldmat,intercept=F){
    .estimate_cor(wmat, ldmat, intercept)[1:2]
}

# estimate_cor plus the eigendecomposition that verified the correlation is
# positive semidefinite, for callers that need it again.
.estimate_cor = function(wmat, ldmat, intercept){
    wmat = as.matrix(wmat)
    ldmat = as.matrix(ldmat)
    .check_flag(intercept, 'intercept')
    .check_snp_inputs(wmat, ldmat)
    w = .unit_weights(wmat, ldmat)
    undefined = which(is.na(colSums(w)))
    if (length(undefined)){
        stop('No identifiable genetic variance in weight column(s) ',
             paste(undefined, collapse = ', '),
             '; their correlations are undefined, so remove them')
    }
    wcor = crossprod(w, ldmat %*% w)
    wcor = (wcor + t(wcor))/2
    eig = .wcor_eigen(wcor)
    list(wcor, if (intercept) crossprod(w, ldmat) else NA, eig = eig)
}

# Relative size below which variances and eigenvalues computed from x cannot
# be told from zero. At 1e-12 a standard deviation is 1e-6, the size of the
# rounding in Z-scores printed to seven digits.
.rank_tol = function(x) max(1e-12, dim(x) * .Machine$double.eps)

# Weights scaled so that every column has unit genetic variance. Columns whose
# variance is zero up to rounding become NA.
.unit_weights = function(w, ld){
    dimnames(w) = NULL
    peak = apply(abs(w), 2, max)  # squares of the raw weights may overflow
    w = sweep(w, 2, ifelse(peak > 0, peak, 1), '/')
    variance = colSums(w * (ld %*% w))
    size = colSums(abs(w) * (abs(ld) %*% abs(w)))
    if (any(variance < -sqrt(.Machine$double.eps) * size)){
        stop('LD matrix is not positive semidefinite')
    }
    variance[variance <= .rank_tol(w) * size] = NA
    sweep(w, 2, sqrt(variance), '/')
}

.check_flag = function(x, name){
    if (!is.logical(x) || length(x) != 1 || is.na(x)){
        stop(name, ' must be TRUE or FALSE')
    }
}

# Weights and LD must be finite and conformable. Inputs are positional, so
# all SNP names supplied (with any others in ...) must agree exactly.
.check_snp_inputs = function(w, ld, ...){
    if (!length(w) || nrow(ld) != ncol(ld) || nrow(w) != nrow(ld)){
        stop('Weights and LD must cover the same SNPs')
    }
    if (!all(is.finite(w)) || !all(is.finite(ld))){
        stop('Weights and LD must be finite')
    }
    if (max(abs(ld - t(ld))) > 1e-6) stop('LD matrix is not symmetric')
    ids = Filter(length, list(rownames(w), rownames(ld), colnames(ld), ...))
    if (length(unique(ids)) > 1){
        stop('SNP names of the inputs differ or are in different orders')
    }
}
