#' Multivariate sparse partial least squares
#'
#' Predict transcripts jointly with sparse partial least squares.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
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
#' The full-data fit chooses K (up to 3) and eta with the supplied or
#' generated folds. Plain CV scores those choices on the same folds.
#' Nested CV retunes on new inner folds within each outer training set.
#' These inner folds do not preserve user-defined groups.
#' Component extraction stops at numerical rank. A warning reports direction
#' searches that cycle or reach their iteration limit.
#'
#' @return An isotwas_model with transcript weights and CV predictions.
#'
#' @importFrom tibble tibble
#' @importFrom rlist list.append
#' @importFrom caret createFolds
#' @importFrom stats sd
#'
#' @export
multivariate_spls <- function(X,
                              Y,
                              nfolds = 5,
                              verbose = T,
                              tx_names = NULL,
                              par,
                              n.cores,
                              seed,
                              folds = NULL,
                              cv_mode = c("plain", "nested")){
                              cv_mode <- match.arg(cv_mode)


  if (!is.null(colnames(Y))){
    tx_names = colnames(Y)
  }


  Y = as.data.frame(Y)
  if (!is.null(tx_names)){
    colnames(Y) = tx_names
  }

  X = as.matrix(X)
  if (is.null(colnames(X))) colnames(X) = paste0("SNP", seq_len(ncol(X)))
  X = X[, !.centre_cols(X)$constant, drop = FALSE]
  # colnames() is NULL once every SNP is dropped
  snp_names = as.character(colnames(X))

  restore <- .rng_restorer(folds, seed)
  on.exit(restore(), add = TRUE)

  if (is.null(folds)) {
    set.seed(seed)
    folds = caret::createFolds(1:nrow(Y), k = nfolds, returnTrain = T)
  }
  folds = .as_folds(folds, nrow(Y))
  train.folds = folds$train
  nfolds = folds$nfolds

  Ym = as.matrix(Y)
  tune <- function(X, Y, foldid) {
    .cv_spls(X, Y, K = seq_len(min(ncol(Y), 3)),
             eta = seq(.1,.9,.1), foldid = foldid)
  }
  fit_with <- function(opt, X, Y) {
    .spls_fit(.spls_prep(X, Y), K = opt$K.opt, eta = opt$eta.opt)
  }
  # Tune on the folds that score the model. The seed is reset so that what
  # follows sees the same RNG whether the folds were drawn or supplied.
  set.seed(seed)
  opt_model = tune(X, Ym, folds$foldid)
  model_out = fit_with(opt_model, X, Ym)
  coef_mat = model_out$betahat
  unconverged = opt_model$unconverged + model_out$unconverged

  nested <- .cv_nested(cv_mode)
  if (nested) {
    # K and eta chosen on each fold's training samples (see nested_cv.R)
    refit <- function(X.tr, Y.tr, foldid, s) {
      set.seed(s)
      opt <- tune(X.tr, Y.tr, foldid)
      fit <- fit_with(opt, X.tr, Y.tr)
      .spls_warn(opt$unconverged + fit$unconverged)
      fit$betahat
    }
    pred = .nested_cv_pred(X, Ym, train.folds, refit, seed,
                           par = par, n.cores = n.cores)
  } else {
    run_fold <- function(tr) {
      fit_with(opt_model, X[tr, , drop = FALSE], Ym[tr, , drop = FALSE])
    }
    fits <- if (par && !is.null(n.cores) && n.cores > 1) {
      .mclapply_seeded(train.folds, run_fold,
                       mc.cores = min(n.cores, nfolds), seed = seed)
    } else {
      lapply(train.folds, run_fold)
    }

    pred = matrix(ncol = ncol(Y), nrow = nrow(Y))
    for (k in seq_along(fits)) {
      test_idx = setdiff(1:nrow(Y), train.folds[[k]])
      pred[test_idx,] = sweep(X[test_idx, , drop = FALSE] %*% fits[[k]]$betahat,
                              2, fits[[k]]$intercept, "+")
      unconverged = unconverged + fits[[k]]$unconverged
    }
  }
  .spls_warn(unconverged)

  # Build output using isotwas_model class
  transcripts <- list()
  for (i in 1:ncol(Y)){
    tx_name <- colnames(Y)[i]
    scored <- .score_r2(Ym[, i], pred[, i])
    weights <- tibble::tibble(
      SNP = snp_names,
      Weight = coef_mat[, i]
    )
    weights <- subset(weights, Weight != 0)

    transcripts[[tx_name]] <- create_transcript_model(
      transcript_id = tx_name,
      weights = weights,
      r2 = scored$R2,
      pvalue = scored$P,
      predicted = pred[, i]
    )
  }

  result <- create_isotwas_model(
    method = "spls",
    transcripts = transcripts,
    n_samples = nrow(X),
    n_snps = ncol(X)
  )
  result$coef <- matrix(coef_mat, ncol = ncol(Y),
                        dimnames = list(snp_names, colnames(Y)))

  result$nested_cv <- nested
  result$cv_mode <- if (nested) "nested" else "plain"
  result <- .drop_null_fits(result, Y)

  return(result)

}
