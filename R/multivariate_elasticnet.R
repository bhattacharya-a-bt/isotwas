#' Multivariate elastic net on all columns with row-wise penalty
#'
#' The function trains multivariate elastic net models for all
#' isoform transcripts jointly
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param Omega matrix, precision matrix of Y
#' @param scale logical, T/F to scale Y by Omega
#' @param alpha numeric, reserved for compatibility. The fit compares 0, 0.5 and 1.
#' @param nfolds int, number of CV folds
#' @param verbose logical
#' @param par logical, uses mclapply to parallelize model fit
#' @param n.cores int, number of parallel cores
#' @param tx_names vector, character vector of tx names in order of columns of Y
#' @param seed int, random seed
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample.
#'
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#'
#' @details
#' In nested mode each outer training set selects lambda and each
#' transcript's alpha before predicting its holdout. Final weights use all
#' samples. In plain mode each transcript's P-value uses the predictions
#' for its winning alpha. This two-sided correlation test describes the
#' returned predictions even when the final weights are discarded.
#' Check \code{n_snps_selected} before using a model.
#'
#' @return An isotwas_model with transcript weights and CV predictions.
#'
#' @importFrom glmnet cv.glmnet
#' @importFrom doParallel registerDoParallel
#' @importFrom pbapply pbapply
#' @importFrom tibble tibble
#' @importFrom rlist list.append
#'
#' @export
multivariate_elasticnet <- function(X,
                                    Y,
                                    Omega,
                                    scale = F,
                                    alpha = 0.5,
                                    nfolds = 5,
                                    verbose = T,
                                    par = F,
                                    n.cores = NULL,
                                    tx_names = NULL,
                                    seed,
                                    folds = NULL,
                                    cv_mode = c("plain", "nested")){
                                    cv_mode <- match.arg(cv_mode)

    if (!is.null(colnames(Y))){
        tx_names = colnames(Y)
    }

    if (scale){
        Y = Y %*% solve((Omega %^% .5))
    }

    Y = as.data.frame(Y)
    if (!is.null(tx_names)){
        colnames(Y) = tx_names
    }
    if (is.null(colnames(X))) colnames(X) = paste0("SNP", seq_len(ncol(X)))

    restore <- .rng_restorer(X, folds, seed)
    on.exit(restore(), add = TRUE)

    # cv.glmnet(x = X, y = Y, family = 'mgaussian', standardize = FALSE,
    # keep = TRUE) for alpha = 0, 0.5 and 1, reproduced by .cv_glmnet on
    # compressed rows (see glmnet_compress.R). Each cv.glmnet call drew its
    # own folds, sample(rep(seq(nfolds), length = N)), in this order. Given
    # folds (compute_isotwas's shared ones), all three alphas use them.
    set.seed(seed)
    Ym = as.matrix(Y)
    N = nrow(X)
    if (is.null(folds)) {
        foldids = lapply(1:3, function(i) sample(rep(seq(nfolds), length = N)))
    } else {
        folds = .as_folds(folds, N)
        foldids = rep(list(folds$foldid), 3)
        nfolds = folds$nfolds
    }
    # The full-data design serves all three alphas; a fold design serves
    # every alpha that uses its fold set.
    designs = list(NULL, NULL, NULL)
    if (.glmnet_compress_on(N - max(tabulate(foldids[[1]])), ncol(X),
                            ncol(Ym))) {
        g = .gram_full_memo(X, Ym)
        full = .gram_design(g)
        cv_designs = function(f) .glmnet_cv_designs(X, Ym, f, g = g,
                                                    full = full)
        designs = if (!is.null(folds)) {
            rep(list(cv_designs(foldids[[1]])), 3)
        } else {
            lapply(foldids, cv_designs)
        }
    }
    cores = if (par && !is.null(n.cores)) n.cores else 1L
    alphas = c(0, .5, 1)
    models = lapply(1:3, function(a) {
        .cv_glmnet(X, Ym, foldids[[a]], family = 'mgaussian',
                   alpha = alphas[a], standardize = FALSE,
                   designs = designs[[a]], n.cores = cores)
    })
    # Predictions and weights of each alpha at its own lambda.min
    preds = lapply(models, function(m) m$fit.preval[,,which.min(m$cvm)])
    coefs = lapply(models, function(m) {
        sapply(coef(m, s = 'lambda.min'), function(b) b[-1])
    })

    # A null fit scores 0, so it would beat a real one whose adjusted R2 is
    # negative, only to be emptied by .drop_null_fits(). If every alpha is
    # null, take the first.
    r2_mat = matrix(nrow = ncol(Y), ncol = 3)
    usable = r2_mat
    for (a in 1:3) {
        r2_mat[, a] = unlist(sapply(1:ncol(Y),calc.r2,Y,preds[[a]])[1,])
        usable[, a] = !sapply(1:ncol(Y), function(t) {
            .null_fit(coefs[[a]][, t], Ym[, t], preds[[a]][, t])
        })
    }
    best_alpha = .first_best(ifelse(usable, r2_mat, NA))
    best_alpha[is.na(best_alpha)] = 1L

    # Use each transcript's winning alpha; constant predictions carry no signal.
    pred_pvalue = function(obs, pred) {
      sdo = stats::sd(obs); sdp = stats::sd(pred)
      if (!is.finite(sdo) || !is.finite(sdp) || sdo == 0 || sdp == 0) 1
      else stats::cor.test(obs, pred)$p.value
    }

    # Build output using isotwas_model class
    transcripts <- list()
    coef_mat <- matrix(0, ncol(X), ncol(Y),
                       dimnames = list(colnames(X), colnames(Y)))
    for (i in 1:ncol(Y)){
        tx_name <- colnames(Y)[i]
        a <- best_alpha[i]
        best_pred <- preds[[a]][, i]
        weights <- tibble::tibble(SNP = colnames(X), Weight = coefs[[a]][, i])
        coef_mat[, i] <- weights$Weight
        weights <- subset(weights, Weight != 0)

        transcripts[[tx_name]] <- create_transcript_model(
          transcript_id = tx_name,
          weights = weights,
          r2 = r2_mat[i, a],
          pvalue = pred_pvalue(as.numeric(Y[, i]), best_pred),
          predicted = best_pred
        )
    }

    result <- create_isotwas_model(
      method = "multi_enet",
      transcripts = transcripts,
      n_samples = nrow(X),
      n_snps = ncol(X)
    )
    result$coef <- coef_mat
    nested <- .cv_nested(cv_mode)
    result$nested_cv <- FALSE
    result$cv_mode <- if (nested) "nested" else "plain"

    if (nested) {
        # lambda and alpha chosen on each fold's training samples (see
        # nested_cv.R); Y is already scaled by Omega if scale = TRUE
        train = if (is.null(folds)) .isotwas_folds(N, nfolds, seed)$train
                else folds$train
        refit = function(X_tr, Y_tr, foldid, s) {
            multivariate_elasticnet(X_tr, Y_tr, Omega = Omega, scale = FALSE,
                                    verbose = FALSE, seed = s, folds = foldid, cv_mode = "plain")$coef
        }
        result = .nest_cv(result, X, Ym, train, refit, seed,
                          par = par, n.cores = n.cores)
    }

    # A plain P-value always tests the returned predictions, even if pruned
    result <- .drop_null_fits(result, Y, reset_pvalue = nested)

    return(result)


}
