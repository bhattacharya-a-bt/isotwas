#' Fine-mapping and clustering SEs with SUR
#'
#' Select SNPs with SuSiE and fit a multivariate regression with
#' sample-clustered standard errors.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G mean isoform expression across columns
#' @param Y.rep matrix, replicate expression, one block per replicate in
#'   the same sample order as X and Y.
#' @param R int or NULL, number of replicates per sample.
#' @param id vector, sample ID for each row of Y.rep. IDs define clusters;
#'   they do not reorder the rows.
#' @param verbose logical
#' @param tx_names vector, character vector of tx names in order of columns of Y
#' @param coverage numeric, coverage of credible set
#'
#' @return A list of coefficients (\code{Coef}), standard errors (\code{SE})
#'   and residual variances (\code{Error_Var}).
#'
#' @importFrom susieR susie
#' @importFrom estimatr lm_robust
#'
#' @keywords internal
#' @export
finemap_regress <- function(X,
                            Y,
                            Y.rep,
                            R,
                            id,
                            verbose = F,
                            tx_names = NULL,
                            coverage = .9){

    # lm_robust draws from the RNG although the fit does not use the draws.
    # Restore the caller's state, after any draws made by its arguments
    restore <- .rng_restorer(X, Y, Y.rep, id)
    on.exit(restore(), add = TRUE)
    .finemap_regress(X, Y, Y.rep, R, id, verbose, tx_names, coverage)
}

# finemap_regress without restoring the RNG, so that successive fits within
# compute_finemap_regress continue one stream
.finemap_regress <- function(X, Y, Y.rep, R, id, verbose, tx_names, coverage){

    G = ncol(Y)
    N = nrow(Y)
    P = ncol(X)
    if (is.null(R)){
        R = mean(table(as.factor(id)))
    }

    if (!is.null(colnames(Y))){
        tx_names = colnames(Y)
    }

    Y = as.data.frame(Y)
    if (!is.null(tx_names)){
        colnames(Y) = tx_names
    }

    susie.fit = list()
    for (i in 1:ncol(Y)){

        susie.fit =
            rlist::list.append(susie.fit,
                               susieR::susie(Matrix::Matrix(X,sparse = T),
                                             Y[,i],
                                             estimate_residual_variance = TRUE,
                                             estimate_prior_variance = FALSE,
                                             scaled_prior_variance = 0.1,
                                             verbose = verbose,
                                             coverage = coverage))

    }

    cs.all = sort(unique(unlist(sapply(susie.fit,
                                       function(x) unlist(x$sets$cs)))))
    if (length(cs.all) <= 1){
        # Add the top two SNPs per transcript, breaking ties in column order.
        top = vapply(susie.fit, function(x) order(-x$pip)[1:2], integer(2))
        cs.all = unique(c(cs.all, sort(top[1,]), if (P > 1) sort(top[2,])))
    }

    X.design = do.call(rbind, replicate(R, X[,cs.all,drop=FALSE],
                                        simplify=FALSE))
    X.design = as.data.frame(X.design)
    total = as.data.frame(cbind(Y.rep,
                                X.design,
                                id))
    colnames(total)[1:G] = colnames(Y)
    fmla = as.formula(paste0('cbind(',
                             paste0('`',
                                    paste(colnames(Y),collapse = '`,`'),
                                    '`'),
                             ') ~ ',
                             paste0('`',paste(colnames(X[,cs.all,drop=FALSE]),
                                              collapse = '`+`'),'`')))

    regression = estimatr::lm_robust(formula = fmla,
                                     data = total,
                                     clusters = total$id)


    # terms with non-syntactic names, e.g. 1:123:A:G, come back in backticks
    strip = function(est){
        est = as.matrix(est)
        rownames(est) = gsub('^`|`$','',rownames(est))
        est
    }

    return(list(Coef = strip(regression$coefficients),
                SE = strip(regression$std.error),
                Error_Var = diag(cov(total[,1:G] - regression$fitted.values))))


}
