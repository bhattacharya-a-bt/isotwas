# Weight is a column in subset() expressions across the transcript fitters.
#' @importFrom stats as.formula cov median
#' @noRd
NULL
utils::globalVariables("Weight")

"%^%" <- function(x, n) {
    with(eigen(x), vectors %*% (values^n * t(vectors)))
    }

.onUnload <- function (libpath) { library.dynam.unload("isotwas", libpath)}

#' Methods compute_isotwas can run, in comparison-column order
#'
#' Each fitting function labels its output $method with its name here.
#'
#' @return character vector of method names
#'
#' @noRd
isotwas_methods <- function() {
    c('mrce_lasso', 'multi_enet', 'joinet', 'spls',
      'sgl', 'mtlasso', 'stacking', 'graph_reg', 'univariate')
}

#' Capture the RNG state now, to be restored later
#'
#' The returned function restores \code{.Random.seed} when one existed, and
#' removes it when none did. (Restoring only when a seed existed would leak a
#' freshly created \code{.Random.seed} into a caller that had none.) Entry
#' points register it with \code{on.exit}, so that it also runs on error.
#'
#' Arguments are lazy: evaluate those that may draw, such as
#' \code{seed = sample.int(100, 1)}, before saving the state. Otherwise the
#' restore would undo the caller's own draws.
#'
#' @param ... Caller inputs to evaluate before saving the state.
#' @return function of no arguments that restores the captured state
#'
#' @noRd
.rng_restorer <- function(...) {
    invisible(list(...))
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
    function() {
        if (had) {
            assign(".Random.seed", old, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(),
                           inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        }
        invisible()
    }
}

#' Run an expression with the caller's RNG state restored on exit
#'
#' See \code{.rng_restorer}; the state is restored even if \code{expr} errors.
#'
#' @param expr expression to evaluate
#' @return the value of \code{expr}
#'
#' @noRd
.with_saved_rng <- function(expr) {
    restore <- .rng_restorer()
    on.exit(restore(), add = TRUE)
    expr
}

#' mclapply with reproducible, core-count-independent per-job seeds
#'
#' Each job gets its own seed drawn from \code{seed}, so results do not depend
#' on mc.cores (RNGkind("L'Ecuyer-CMRG") alone would). The caller's RNG state
#' is restored on exit.
#'
#' @param X vector or list to iterate over
#' @param FUN function applied to each element
#' @param ... further arguments to FUN
#' @param mc.cores int, passed to parallel::mclapply; NULL runs serially
#' @param seed int, the seed the per-job seeds are derived from
#'
#' @return list, as parallel::mclapply; an error if any job failed
#'
#' @noRd
.mclapply_seeded <- function(X, FUN, ..., mc.cores = 1L, seed) {
    if (is.null(mc.cores)) mc.cores <- 1L
    .with_saved_rng({
        set.seed(seed)
        job_seeds <- sample.int(.Machine$integer.max, length(X))

        .check_jobs(parallel::mclapply(seq_along(X), function(k) {
            set.seed(job_seeds[k])
            FUN(X[[k]], ...)
        }, mc.cores = mc.cores))
    })
}

#' Stop if a parallel job failed
#'
#' mclapply returns a try-error for a job that failed and NULL for one whose
#' worker died. Jobs that shared the worker are marked alike, so the message
#' does not name the job.
#'
#' @param res list returned by parallel::mclapply, for jobs that never
#'   return NULL
#' @return res
#'
#' @noRd
.check_jobs <- function(res) {
    errors <- Filter(function(r) inherits(r, "try-error"), res)
    if (length(errors) > 0) {
        stop("parallel worker failed: ",
             conditionMessage(attr(errors[[1]], "condition")), call. = FALSE)
    }
    if (any(vapply(res, is.null, logical(1)))) {
        stop("parallel worker died without returning a result", call. = FALSE)
    }
    res
}

calc.mse <- function(obs, pred){
    if(is.vector(obs)) obs <- as.matrix(obs)
    if(is.vector(pred)) pred <- as.matrix(pred)

    n <- nrow(obs)
    rss <- colSums((obs - pred)^2, na.rm = TRUE)
    rss/n
}

calc.r2 <- function(i,obs,pred){

    r2 = summary(stats::lm(obs[,i]~pred[,i]))$adj.r.sq
    ct = stats::cor.test(obs[,i],pred[,i])
    if (is.na(r2) || .no_signal(obs[,i], pred[,i])){r2 = 0}
    p = ct$p.value
    return(list(R2 = r2,
                P = p))

}

#' Does a prediction carry no signal?
#'
#' TRUE when the prediction is constant or not positively correlated with the
#' observation. lm(obs ~ pred) refits the slope, so without this an
#' anti-correlated prediction scores a positive R-squared.
#'
#' @noRd
.no_signal <- function(obs, pred) {
    ok <- is.finite(obs) & is.finite(pred)
    if (sum(ok) < 3 || !(stats::sd(pred[ok]) > 0) || !(stats::sd(obs[ok]) > 0)) {
        return(TRUE)
    }
    stats::cor(obs[ok], pred[ok]) <= 0
}

#' Is a transcript's fit null: negligible weights, or no signal?
#' @noRd
.null_fit <- function(weights, obs, pred, tol = 1e-8) {
    length(weights) == 0 || max(abs(weights)) < tol || is.null(pred) ||
        .no_signal(obs, pred)
}

#' Empty the transcript models of a fit that carry no signal
#'
#' A transcript whose cross-validated prediction has no signal (see
#' .no_signal()), or whose weights are all below \code{tol} in absolute value,
#' is given no weights and an R-squared of 0. One that came without weights
#' has a positive R-squared capped at 0, but keeps a negative or NA one, which
#' is the method's own score (see floor_r2). Every transcript without weights
#' keeps its held-out predictions and, unless \code{reset_pvalue} is FALSE,
#' gets a p-value of 1. One without a winner (see get_best_isotwas()) keeps
#' its NA label and scores.
#'
#' @param model an isotwas_model
#' @param Y matrix, the expression the model was fitted to, one column per
#'   transcript in the order of model$transcripts
#' @param tol numeric, weights below this are treated as zero
#' @param reset_pvalue logical, set the p-value of a transcript without
#'   weights to 1; FALSE keeps the one the model came with
#'
#' @return the isotwas_model, with its summary updated
#'
#' @noRd
.drop_null_fits <- function(model, Y, tol = 1e-8, reset_pvalue = TRUE) {
    Y <- as.matrix(Y)
    for (i in seq_along(model$transcripts)) {
        tm <- model$transcripts[[i]]
        w <- tm$weights
        if (!is.null(tm$method) && is.na(tm$method)) {
            # no winner; .nest_cv() has scored its fold means
            model$transcripts[[i]]$r2 <- model$summary$r2[i] <- NA_real_
            model$transcripts[[i]]$pvalue <- model$summary$pvalue[i] <- NA_real_
            next
        }
        if (NROW(w) > 0) {
            if (!.null_fit(w$Weight, Y[, i], tm$predicted, tol)) next
            model$transcripts[[i]]$weights <- w[0, , drop = FALSE]
            model$transcripts[[i]]$r2 <- 0
            model$summary$r2[i] <- 0
            model$summary$n_snps_selected[i] <- 0L
        } else {
            # already empty: cap at 0; min() keeps a negative or NA score
            model$transcripts[[i]]$r2 <- min(tm$r2, 0)
            model$summary$r2[i] <- min(model$summary$r2[i], 0)
        }
        if (reset_pvalue) {
            model$transcripts[[i]]$pvalue <- 1
            model$summary$pvalue[i] <- 1
        }
    }
    model
}


#' Score a prediction against an observation
#'
#' "refit" is calc.r2(): the adjusted R-squared of lm(obs ~ pred), which
#' refits the intercept and slope, so it measures how well the prediction
#' tracks the observation whatever its scale. A constant or not positively
#' correlated prediction scores 0. Every method scores this way by default.
#'
#' "oos" is the adjusted out-of-sample R-squared 1 - ss_res/ss_tot, which
#' mrce_lasso, sgl, mtlasso, stacking and graph_reg used before, and still use
#' under compute_isotwas(r2_scale = 'legacy'). It also penalises a prediction
#' that is shifted or wrongly scaled, so on the same prediction it is never
#' above "refit", and it is negative when the prediction is worse than the
#' mean. Comparing "oos" scores with "refit" ones biases selection toward the
#' methods scored by "refit".
#'
#' Samples with a missing observation are left out. An infinite observation, or
#' a nonfinite prediction for an observed sample, gives R2 = NA, which cannot
#' be selected.
#'
#' @param obs numeric vector, observed values
#' @param pred numeric vector, predicted values
#' @param method character, "refit" or "oos"
#' @param pvalue logical, compute P; FALSE skips the cor.test and returns
#'   P = NA, for callers that use only R2
#'
#' @return list(R2, P)
#'
#' @noRd
.score_r2 <- function(obs, pred, method = c("refit", "oos"), pvalue = TRUE) {

    method <- match.arg(method)
    keep <- !is.na(obs)
    obs <- obs[keep]
    pred <- pred[keep]
    if (!all(is.finite(obs), is.finite(pred))) {
        return(list(R2 = NA_real_, P = if (pvalue) 1 else NA_real_))
    }
    n <- length(obs)
    # no residual degrees of freedom, and cor.test() needs 3 pairs
    if (n < 3) return(list(R2 = 0, P = if (pvalue) 1 else NA_real_))

    if (method == "refit") {
        # summary.lm() warns about a constant obs, so check for signal first
        r2 <- if (.no_signal(obs, pred)) 0 else
            summary(stats::lm(obs ~ pred))$adj.r.sq
    } else {
        ss_res <- sum((obs - pred)^2)
        ss_tot <- sum((obs - mean(obs))^2)
        if (ss_tot > 0) {
            r2_raw <- 1 - ss_res / ss_tot
            r2 <- 1 - (1 - r2_raw) * (n - 1) / (n - 2)
        } else {
            r2 <- 0
        }
    }

    p <- if (!pvalue) {
        NA_real_
    } else if (stats::sd(pred) > 0 && stats::sd(obs) > 0) {
        stats::cor.test(obs, pred)$p.value
    } else {
        1
    }

    list(R2 = r2, P = p)
}


#' R2 of a model that may be selected, NA for one that may not
#'
#' A candidate needs a finite R2 and at least one weight.
#'
#' @noRd
.eligible_r2 <- function(r2, weights) {
    if (length(r2) == 1 && is.finite(r2) && NROW(weights) > 0) r2 else NA_real_
}

#' Column of the first maximum in each row, NA for a row that is all NA
#' @noRd
.first_best <- function(scores) {
    apply(scores, 1, function(x) which.max(x)[1])
}

get_best <- function(list_mods, G = G, empty_r2 = -Inf){
    # Handle new isotwas_model objects
    if (length(list_mods) > 0 && inherits(list_mods[[1]], "isotwas_model")) {
        return(get_best_isotwas(list_mods, G, empty_r2 = empty_r2))
    }

    # Legacy behavior for old list format
    r2 <- sapply(list_mods, function(y) {
        vapply(y, function(x) .eligible_r2(x$R2, x$Model), numeric(1))
    })
    best <- .first_best(matrix(r2, nrow = G))
    lapply(seq_len(G), function(i) {
        if (!is.na(best[i])) return(list_mods[[best[i]]][[i]])
        out <- list_mods[[1]][[i]]
        out$Model <- out$Model[0, , drop = FALSE]
        out$R2 <- out$P <- NA_real_
        out
    })
}

#' Resolve a transcript's method label through a nested ensemble
#'
#' A nested ensemble (the univariate entry) carries a $best_methods table;
#' its leaf label is used in place of the parent's "best".
#'
#' @param mod an isotwas_model, possibly carrying a $best_methods table
#' @param tx character, transcript id
#' @param fallback character, the label to use when mod is a flat method
#'
#' @return character, the leaf method name
#'
#' @noRd
.leaf_method <- function(mod, tx, fallback) {
    bm <- mod$best_methods
    if (is.null(bm) || !is.data.frame(bm) || !"transcript" %in% names(bm)) {
        return(fallback)
    }
    hit <- match(tx, bm$transcript)
    if (is.na(hit)) return(fallback)
    leaf <- bm$best_method[hit]
    if (is.na(leaf) || !nzchar(leaf)) fallback else leaf
}

#' Select best model per transcript from multiple isotwas_model objects
#'
#' @param model_list list, isotwas_model objects
#' @param G int, number of transcripts
#' @param empty_r2 numeric, display value for ineligible models. Selection requires
#'   a finite score and nonempty weights regardless of this value.
#'
#' @return An isotwas_model with the best model per transcript
get_best_isotwas <- function(model_list, G, empty_r2 = -Inf) {
    tx_names <- unique(unlist(lapply(model_list,
                                     function(m) names(m$transcripts))))
    method_names <- sapply(model_list, function(m) m$method)

    # R2 of the selectable models: rows = transcripts, cols = methods
    r2_mat <- matrix(NA_real_, G, length(model_list),
                     dimnames = list(tx_names, method_names))
    for (j in seq_along(model_list)) {
        for (tx in tx_names) {
            fit <- model_list[[j]]$transcripts[[tx]]
            r2_mat[tx, j] <- .eligible_r2(fit$r2, fit$weights)
        }
    }
    best_idx <- .first_best(r2_mat)

    # Build combined model with best per transcript. One without a winner
    # keeps the predictions of its first fit, but no weights, score or label.
    best_transcripts <- lapply(stats::setNames(tx_names, tx_names), function(tx) {
        j <- best_idx[[tx]]
        if (!is.na(j)) {
            fit <- model_list[[j]]$transcripts[[tx]]
            fit$method <- .leaf_method(model_list[[j]], tx, method_names[[j]])
            return(fit)
        }
        fits <- lapply(model_list, function(m) m$transcripts[[tx]])
        fit <- Filter(Negate(is.null), fits)[[1]]
        fit$weights <- tibble::tibble(SNP = character(), Weight = numeric())
        fit$r2 <- fit$pvalue <- NA_real_
        fit$method <- NA_character_
        fit
    })

    # Sample/SNP counts from first model
    result <- create_isotwas_model(
        method = "best",
        transcripts = best_transcripts,
        n_samples = model_list[[1]]$n_samples,
        n_snps = model_list[[1]]$n_snps_total
    )

    # Add comparison info; empty_r2 is only how an unselectable model is shown
    r2_mat[is.na(r2_mat)] <- empty_r2
    result$r2_comparison <- r2_mat
    result$best_methods <- data.frame(
        transcript = tx_names,
        best_method = vapply(best_transcripts, function(x) x$method, ""),
        r2 = result$summary$r2,
        row.names = NULL,
        stringsAsFactors = FALSE
    )

    return(result)
}

cluster_weight = function(x){
  if (length(x) == 0){return(list(sum = 0,
                                  index = NA))}
  if (length(x) == 1){return(list(sum = 0,
                                  index = 1))}
  p = stats::p.adjust(stats::pnorm(
    as.numeric(scale(x)),
    lower.tail=F),
    'fdr')
  if (sum(p < 0.05) > 0){
    return(list(sum = sum(p < 0.05),
                index = which(p < 0.05)))
  }
  if (sum(p < .25) > 0){
    return(list(sum = sum(p < 0.25),
                index = which(p < 0.25)))
  }
  if (sum(p < .25) == 0){
    return(list(sum = length(x),
                index = 1:length(x)))
  }
}


#' Should X'X be held in memory?
#'
#' The faster solvers (univariate_susie, and the coordinate descent behind
#' multivariate_sgl, multivariate_mtlasso and multivariate_graph_reg) work
#' from the p x p matrix X'X when it is affordable. Above
#' getOption('isotwas.gram_max_p', 5000) SNPs they work from X instead.
#'
#' @noRd
.use_gram <- function(p) {
    p <= getOption("isotwas.gram_max_p", 5000)
}


#' Cross-validation folds shared by every method
#'
#' compute_isotwas draws one set of folds and passes it to every method, so
#' their cross-validated R2, which get_best_isotwas compares, come from the
#' same splits. The draw, set.seed(seed) then
#' caret::createFolds(1:n, k = nfolds, returnTrain = TRUE), is the one
#' univariate_blup, univariate_susie, compute_mrce, multivariate_sgl,
#' multivariate_graph_reg, multivariate_spls and multivariate_mtlasso made
#' for themselves, so their results do not change. The caller's RNG state is
#' restored on exit.
#'
#' @param n number of samples
#' @param nfolds number of folds
#' @param seed seed for the draw
#' @return an isotwas_folds object (see .as_folds)
#' @noRd
.isotwas_folds <- function(n, nfolds, seed) {
    .with_saved_rng({
        set.seed(seed)
        .as_folds(caret::createFolds(1:n, k = nfolds, returnTrain = TRUE), n)
    })
}

#' Normalise user- or compute_isotwas-supplied folds
#'
#' @param folds Optional training indices per fold (list) or one fold label
#'   (1 to K) per sample. Also accepts an isotwas_folds object.
#' @param n number of rows
#' @return NULL, or an isotwas_folds list(train, foldid, nfolds): train as
#'   given (or which(foldid != k)), foldid[i] the fold row i is held out in
#' @noRd
.as_folds <- function(folds, n) {
    if (is.null(folds) || inherits(folds, "isotwas_folds")) {
        if (!is.null(folds) && length(folds$foldid) != n) {
            stop("folds are for ", length(folds$foldid), " samples, not ", n)
        }
        return(folds)
    }
    if (is.list(folds)) {
        train <- lapply(folds, as.integer)
        foldid <- integer(n)
        for (k in seq_along(train)) {
            held <- setdiff(seq_len(n), train[[k]])
            if (any(foldid[held] != 0L)) {
                stop("folds: every sample must be held out in exactly one fold")
            }
            foldid[held] <- k
        }
        if (any(foldid == 0L)) {
            stop("folds: every sample must be held out in exactly one fold")
        }
    } else {
        foldid <- as.integer(folds)
        if (length(foldid) != n || anyNA(foldid) ||
            !setequal(foldid, seq_len(max(foldid)))) {
            stop("folds: a fold label vector must give each of the ", n,
                 " samples one of the labels 1..K")
        }
        train <- lapply(seq_len(max(foldid)), function(k) which(foldid != k))
    }
    if (length(train) < 2) stop("folds: at least 2 folds are needed")
    structure(list(train = train, foldid = foldid, nfolds = length(train)),
              class = "isotwas_folds")
}
