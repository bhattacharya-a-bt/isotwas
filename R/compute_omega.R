#' Group means and within-group residuals for the one-way design ~id
#'
#' Equal to the projection onto (or residual from) model.matrix(~id), without
#' forming the (R*N) x (R*N) hat matrix.
#'
#' @param Y.rep matrix, (R*N) x G isoform expression with replicates
#' @param id vector, length nrow(Y.rep), mapping each row to a sample
#' @param what character, 'fitted' for the per-sample means, 'residual' for
#'   the within-sample deviations
#'
#' @return matrix of the same dimension as Y.rep
#'
#' @noRd
.group_project <- function(Y.rep, id, what = c('fitted', 'residual')) {

    what = match.arg(what)

    if (nrow(Y.rep) != length(id)){
        stop("nrow(Y.rep) (", nrow(Y.rep), ") must equal length(id) (",
             length(id), ")")
    }

    # Work from each sample's first replicate, so that a column constant within
    # samples has means and residuals free of rounding error
    grp = match(id, unique(id))
    first = Y.rep[match(grp, grp), , drop = FALSE]
    means = rowsum(Y.rep - first, grp) / as.vector(table(grp))
    fitted = first + means[grp, , drop = FALSE]

    if (what == 'fitted') fitted else Y.rep - fitted
}

#' Columns that are not exactly constant
#'
#' Compares values, since a constant column can have a tiny non-zero sd.
#' Columns with missing values are left out.
#' @noRd
.varying <- function(M) {
    unname(which(apply(M, 2, function(v) min(v) != max(v))))
}

#' Precision-matrix paths estimated from given training rows
#'
#' Replicates are matched to the rows of Y by row name (of Y or X) or row
#' number. An id that is neither is an error, since its order of first
#' appearance need not be the order of the samples. It is also an error if
#' these readings of id disagree, if only some replicates match, or if a row of
#' Y has no replicate.
#'
#' @param X,Y,Y.rep,id,method,nlambda as in compute_isotwas()
#' @param Y_names the column names Y was supplied with. Columns are matched by
#'   position if these or those of Y.rep are NULL, and must agree otherwise.
#' @return function(rows) giving the precision matrices estimated from those
#'   rows of Y and their replicates only. A row given twice (a bootstrap draw)
#'   counts twice. Each distinct set of rows is estimated once.
#' @noRd
.omega_paths <- function(X, Y, Y.rep, id, method, nlambda,
                         Y_names = colnames(Y)) {

    N = nrow(Y)
    if (method != 'mean'){
        if (nrow(Y.rep) != length(id)){
            stop("nrow(Y.rep) (", nrow(Y.rep), ") must equal length(id) (",
                 length(id), ")")
        }
        if (ncol(Y.rep) != ncol(Y) ||
            (!is.null(Y_names) && !is.null(colnames(Y.rep)) &&
             !identical(colnames(Y.rep), Y_names))){
            stop("Y.rep must have the columns of Y, in the same order")
        }
        named = Filter(function(s) any(id %in% s), list(rownames(Y), rownames(X)))
        known = c(named, if (all(id %in% seq_len(N))) list(seq_len(N)))
        rows_of = unique(lapply(known, function(s) match(id, s)))
        if (anyNA(id) || length(rows_of) != 1 || anyNA(rows_of[[1]]) ||
            any(vapply(known, anyDuplicated, integer(1)) > 0) ||
            !all(seq_len(N) %in% rows_of[[1]])){
            stop("id must match each replicate to one row of Y, by row name ",
                 "or row number, without ambiguity, and every row of Y needs ",
                 "a replicate. Use unique row names, or remove them to use ",
                 "row numbers")
        }
        reps = split(seq_along(id), factor(rows_of[[1]], seq_len(N)))
    }

    memo = list()
    function(rows) {
        rows = sort(rows)
        key = paste(rows, collapse = ' ')
        if (is.null(memo[[key]])){
            Yr = draw = NULL
            if (method != 'mean'){
                r = unlist(reps[rows], use.names = FALSE)
                o = order(r)
                Yr = Y.rep[r[o], , drop = FALSE]
                draw = rep(seq_along(rows), lengths(reps[rows]))[o]
            }
            memo[[key]] <<- compute_omega(Y[rows, , drop = FALSE], Yr, NULL,
                                          draw, method, nlambda)$icov
        }
        memo[[key]]
    }
}

#' Compute precision matrix between isoforms
#'
#' The function computes the covariance and precision matrix between
#' columns of the isoform matrix
#'
#' @param Y matrix, matrix of G mean isoform expression across columns
#' @param Y.rep matrix, matrix of G isoform expression with replicates
#' @param R int, number of replicates
#' @param id vector, vector of sample ids showing rep to id
#' @param method character, one of 'replicates', 'residuals' or 'mean'; see
#'   Details.
#' @param verbose logical
#' @param nlambda int, number of matrices to produce in terms of sparsity
#'
#' @details
#' \code{'mean'} runs the graphical lasso on \code{Y}.
#'
#' \code{'replicates'} (the default) runs it on each sample's mean across
#' replicates in \code{Y.rep}, so within-sample variation is removed. With
#' \code{R = 1} it is identical to \code{'mean'}.
#'
#' \code{'residuals'} runs it on the within-sample deviations from those
#' means, the isoform-level technical covariance that replicates carry. It
#' needs at least two replicates per sample.
#'
#' @return covariance and/or precision matrix list in huge form
#'
#' @importFrom huge huge
#'
#' @export
compute_omega <- function(Y,
                          Y.rep,
                          R,
                          id,
                          method = c('replicates','residuals','mean'),
                          nlambda = 15,
                          verbose = F){

    method = match.arg(method)

    if (method == 'residuals'){
        grp_sizes = as.vector(table(match(id, unique(id))))
        if (any(grp_sizes < 2)){
            stop("method = 'residuals' needs >= 2 replicates per sample; ",
                 sum(grp_sizes < 2), " of ", length(grp_sizes),
                 " samples have fewer, and their within-sample covariance is ",
                 "unidentifiable. Use method = 'mean' if replicates are ",
                 "genuinely unavailable.")
        }
    }
    Z = switch(method,
               mean = Y,
               replicates = .group_project(Y.rep, id, 'fitted'),
               residuals = .group_project(Y.rep, id, 'residual'))
    if (anyNA(Z)) stop("expression has missing values")

    # huge rejects constant columns. They have no covariance, so estimate the
    # path on the others and give them identity rows. With no column left, a
    # placeholder keeps the huge form.
    vary = .varying(Z)
    G = ncol(Z)
    fit = huge::huge(if (length(vary) == 0) as.matrix(seq_len(nrow(Z)))
                     else Z[, vary, drop = FALSE],
                     method = 'glasso', nlambda = nlambda, verbose = verbose)
    if (length(vary) < G){
        fill = function(M, full){
            if (length(vary) > 0) full[vary, vary] = as.matrix(M)
            full
        }
        fit$icov = lapply(fit$icov, fill, full = diag(G))
        fit$path = lapply(fit$path, fill, full = matrix(0, G, G))
        fit$sparsity = 2 * fit$df / max(1, G * (G - 1))
        fit$data = Z
    }
    fit
}
