#' Score one causal configuration
#'
#' Combine the Bayes factor for a transcript subset with its configuration prior.
#'
#' @param zscores numeric, vector of Z-scores
#' @param idx_set integer or character vector, distinct transcript IDs or indices.
#' @param wcor numeric, correlation matrix from estimate_cor
#' @param prior_chisq numeric, total prior effect variance for a nonempty set.
#' @param prb numeric, prior inclusion probability per transcript.
#' @param use_log logical, return the log weight.
#'
#' @return One prior-weighted Bayes factor, on the log scale by default.
#' @details Each of the \eqn{k} included transcripts has an independent
#' zero-mean Gaussian effect with variance \code{prior_chisq / k}.
#' Use \code{\link{twas_finemap}} to normalize over configurations.
#'
#'
#' @export
bayes_factor = function(zscores,
                        idx_set,
                        wcor,
                        prior_chisq = 40,
                        prb = 1e-3,
                        use_log = T){
    zscores = drop(zscores)
    wcor = as.matrix(wcor)
    .check_prior(prior_chisq, prb)
    .check_flag(use_log, 'use_log')
    .check_scores(zscores)
    .check_wcor(wcor, length(zscores))
    idx = .match_features(idx_set, zscores, wcor)
    zscores = .project_support(as.numeric(zscores), wcor, .wcor_eigen(wcor))

    cur_bf = .log_weight(zscores, idx, wcor, prior_chisq, prb)
    if (use_log) return(cur_bf)
    if (cur_bf > log(.Machine$double.xmax)){
        stop('The Bayes factor overflows; use use_log = TRUE')
    }
    exp(cur_bf)
}

# Log Bayes factor against the null plus log prior of the causal set idx.
# Callers validate the inputs, once per locus.
.log_weight = function(zscores, idx, wcor, prior_chisq, prb){
    nc = length(idx)
    log_prior = nc * log(prb) + (length(zscores)-nc) * log1p(-prb)
    if (nc == 0) return(log_prior)
    cur_chi2 = prior_chisq/nc
    ### integrating effects ~ N(0, cur_chi2 I) leaves I + cur_chi2 W, which
    ### is positive definite even when W is singular
    cur_chol = chol(diag(nc) + cur_chi2 * wcor[idx,idx,drop=F])
    rotated = backsolve(cur_chol, zscores[idx], transpose = T)
    log_prior - sum(log(diag(cur_chol))) + .5 * cur_chi2 * sum(rotated^2)
}

.check_prior = function(prior_chisq, prb){
    number = function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
    if (!number(prior_chisq) || prior_chisq < 0){
        stop('prior_chisq must be finite and non-negative')
    }
    if (!number(prb) || prb <= 0 || prb >= 1){
        stop('prb must lie strictly between 0 and 1')
    }
}

# The upper bound keeps squared scores within double range.
.check_scores = function(zscores){
    if (!is.numeric(zscores) || !length(zscores) || !is.null(dim(zscores)) ||
        !all(is.finite(zscores)) || max(abs(zscores)) > 1e100){
        stop('Z-scores must be a non-empty vector of finite numbers')
    }
}

.check_wcor = function(wcor, m){
    if (!is.numeric(wcor) || !identical(dim(wcor), c(m, m)) ||
        !all(is.finite(wcor))){
        stop('wcor must be a finite matrix with one row and column per Z-score')
    }
    if (max(abs(wcor - t(wcor)), abs(diag(wcor) - 1)) > 1e-6){
        stop('wcor must be symmetric with a unit diagonal')
    }
}

# Positions of distinct features given by index or by name. A name must mean
# the same position in every input that carries names.
.match_features = function(idx_set, zscores, wcor){
    if (!length(idx_set)) return(integer(0))
    at = list(idx_set)
    if (is.character(idx_set)){
        ids = Filter(length, list(names(zscores), rownames(wcor),
                                  colnames(wcor)))
        at = unique(lapply(ids, function(id){
            if (sum(id %in% idx_set) == length(idx_set)) match(idx_set, id)
        }))
    }
    idx = if (length(at) == 1) at[[1]]
    if (!is.numeric(idx) || !all(idx %in% seq_along(zscores)) ||
        anyDuplicated(idx)){
        stop('idx_set must hold distinct positions, or names that identify ',
             'the same features in zscores and wcor')
    }
    idx
}
