#' Test a gene association conditional on isoforms
#'
#' Compare the marginal gene association with the association remaining
#' after accounting for each nonempty subset of the supplied isoforms.
#'
#' @param w_gene vector, weights for gene
#' @param w_iso matrix, weights for significant isoforms
#' @param ld matrix, LD matrix
#' @param z vector, GWAS Z-scores
#' @param gene_name character, gene name
#' @param tx_name character vector, transcript labels in column order of
#'   \code{w_iso}.
#'
#' @return Data frame of marginal and conditional tests with Z-scores and
#'   two-sided P-values. Undefined tests give a warning and missing values.
#' @details Use the same SNP order and allele coding throughout. The test
#' projects the gene predictor onto the conditioning predictors under LD,
#' then standardizes the residual score by its own standard deviation.
#' The number of subsets grows exponentially; supply at most 20 isoforms.
#' Both entry points use this test.
#'
#' @importFrom MASS ginv
#'
#' @export
conditional_test <- function(w_gene,
                             w_iso,
                             ld,
                             z,
                             gene_name,
                             tx_name){

    ### every subset is tested, so refuse before copying or enumerating
    if (NCOL(w_iso) > 20){
        stop('conditional_test supports at most 20 isoforms; ',
             'supply only the significant ones')
    }
    gene_name = .check_labels(gene_name, 1, 'gene_name must be one label')
    tx_name = .check_labels(tx_name, NCOL(w_iso),
                            'tx_name must distinctly name every column of w_iso')
    w_iso = as.matrix(w_iso)
    ld = as.matrix(ld)
    if (length(w_gene) != nrow(w_iso)){
        stop('Gene weights are not the same length as iso weights')
    }
    if (length(w_gene) != length(z)){
        stop('Gene weights are not the same length as GWAS z-scores')
    }
    if (length(w_gene) != nrow(ld)){
        stop('Gene weights are not the same length as LD')
    }
    z = drop(z)
    .check_scores(z)
    w_all = cbind(as.numeric(w_gene), w_iso)
    .check_snp_inputs(w_all, ld, rownames(w_iso), names(drop(w_gene)),
                      names(z))
    z = as.numeric(z)

    ### unit-variance predictors. One without variance is a constant: it has no
    ### Z-score, and conditioning on it changes nothing
    w_all = .unit_weights(w_all, ld)
    defined = !is.na(colSums(w_all))
    w_all[, !defined] = 0
    ld_w = ld %*% w_all
    wcor = crossprod(w_all, ld_w)
    wcor = (wcor + t(wcor))/2
    z_twas = colSums(w_all * z)
    if (any(defined)){
        wcor_defined = wcor[defined, defined, drop = FALSE]
        .project_support(z_twas[defined], wcor_defined,
                         .wcor_eigen(wcor_defined),
                         size = colSums(abs(w_all) * abs(z))[defined])
    }
    z_twas[!defined] = NA

    ### Z-score of the gene predictor left after projecting out the isoforms.
    ### Residual weights keep its variance accurate for near-duplicates, which
    ### the default ginv tolerance would drop from the conditioning set.
    tol = .rank_tol(w_all)
    ld_size = abs(ld) %*% abs(w_all)
    roundoff = sum(dim(w_all)) * .Machine$double.eps
    conditional_z = function(iso){
        beta = MASS::ginv(wcor[iso, iso, drop = FALSE], tol = tol) %*%
            wcor[iso, 1]
        w = w_all[, 1] - w_all[, iso, drop = FALSE] %*% beta
        ### ld %*% w from the cached products, unless their rounding error could
        ### matter: it does not shrink when w is small through cancellation
        variance = sum(w * (ld_w[, 1] - ld_w[, iso, drop = FALSE] %*% beta))
        error = roundoff * sum(abs(w) * (ld_size[, 1] +
            ld_size[, iso, drop = FALSE] %*% abs(beta)))
        if (!isTRUE(error <= 1e-10 * variance)) variance = sum(w * (ld %*% w))
        rounding = max(1e-12, .Machine$double.eps * (1 + sum(abs(beta)))^2)
        if (!defined[1] || variance <= rounding) return(NA_real_)
        sum(w * z) / sqrt(variance)
    }

    k = ncol(w_iso)
    sets = unlist(lapply(seq_len(k), function(l)
        utils::combn(k, l, simplify = FALSE)), recursive = FALSE)
    conditional = vapply(sets, function(s)
        paste0(gene_name, ', conditional on ',
               paste(tx_name[s], collapse = ', ')), '')
    Z =c(z_twas, vapply(sets, function(s) conditional_z(s + 1), 0))
    if (anyNA(Z)){
        warning('Z is undefined (NA) for tests with zero predictor or ',
                'residual variance')
    }

    data.frame(Test = c(paste0('Overall: ', c(gene_name, tx_name)),
                        conditional),
               Z = unname(Z),
               P = 2*pnorm(-abs(unname(Z))))
}

# Labels as character: n distinct, non-missing and non-empty values.
.check_labels = function(x, n, message){
    if (length(x) != n || !(is.null(x) || is.atomic(x))) stop(message)
    x = as.character(x)
    if (anyNA(x) || !all(nzchar(x)) || anyDuplicated(x)) stop(message)
    x
}
