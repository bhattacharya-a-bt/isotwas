#' Multivariate Multi-Task LASSO
#'
#' Predict transcripts jointly using a shared set of SNPs with the L21 penalty.
#'
#' @param X matrix, design matrix of SNP dosages (n x p)
#' @param Y matrix, matrix of isoform expression across columns (n x q)
#' @param regularization character, penalty: "L21" selects shared SNPs, "Trace"
#'   fits a low-rank model, and "Lasso" fits a joint lasso.
#' @param lambda numeric or NULL, regularization parameter. If NULL, selected by CV.
#' @param lambda_seq numeric vector or NULL, sequence of lambda values to try in CV.
#'   If NULL, automatically generates a sequence.
#' @param nlambda int, number of lambda values if lambda_seq is NULL
#' @param lambda_min_ratio numeric, ratio of minimum to maximum penalty in (0, 1].
#' @param Lam2 numeric, ridge penalty parameter (for RMTL backend). Default 0.
#' @param nfolds int, number of CV folds
#' @param standardize logical, standardize X before fitting. Default FALSE.
#' @param verbose logical, print progress
#' @param seed int, random seed
#' @param par logical, use parallel processing for CV folds
#' @param n.cores int, number of cores for parallel processing
#' @param backend character, use "fast" for L21 (default). Trace and Lasso
#'   require "rmtl".
#'
#' @param r2_method character, "refit" (default) uses adjusted R-squared from
#'   lm(obs ~ pred); "oos" uses 1 - SS_res/SS_tot.
#' @param floor_r2 logical, clamp a negative R-squared to 0, as earlier
#'   versions did. Default FALSE.
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample. The rmtl backend draws its own.
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#'
#' @details
#' In nested mode each outer training set selects lambda before predicting
#' its holdout. Final weights use all samples.
#'
#' @return isotwas_model object containing:
#'   \itemize{
#'     \item transcripts: list of transcript_model objects with weights, R2,
#'       pvalues and the regularization each was fitted with
#'     \item best_lambda: optimal lambda from CV
#'     \item regularization: type of regularization used
#'   }
#'
#' @details
#' The L21 regularization solves:
#' \deqn{\min_W \frac{1}{2n}||Y - XW||_F^2 + \lambda ||W||_{2,1}}
#'
#' where \eqn{||W||_{2,1} = \sum_j ||W_j||_2} is the sum of L2 norms of rows,
#' encouraging entire rows (SNPs) to be zero or non-zero together.
#'
#' Fast L21 uses training means and optional training SNP scales. Automatic
#' paths compare fractions of the training maximum; supplied penalties remain
#' absolute. Empty fits and predictions without positive correlation receive a
#' nominal P-value of one. Inspect \code{converged} and \code{cv_converged}
#' for final and cross-validation fits.
#'
#' @export
multivariate_mtlasso <- function(X,
                                  Y,
                                  regularization = c("L21", "Trace", "Lasso"),
                                  lambda = NULL,
                                  lambda_seq = NULL,
                                  nlambda = 20,
                                  lambda_min_ratio = 0.01,
                                  Lam2 = 0,
                                  nfolds = 5,
                                  standardize = FALSE,
                                  verbose = FALSE,
                                  seed = 123,
                                  par = FALSE,
                                  n.cores = 1,
                                  backend = c("fast", "rmtl"),
                                  r2_method = c("refit", "oos"),
                                  floor_r2 = FALSE,
                                  folds = NULL,
                                  cv_mode = c("plain", "nested")) {
  cv_mode <- match.arg(cv_mode)

  r2_method <- match.arg(r2_method)
  regularization <- match.arg(regularization)
  backend <- match.arg(backend)

  # Fast backend only supports L21

  if (backend == "fast" && regularization != "L21") {
    if (verbose) cat("Note: Fast backend only supports L21. Switching to RMTL.\n")
    backend <- "rmtl"
  }

  restore <- .rng_restorer(X, Y, folds, seed, lambda, lambda_seq)
  on.exit(restore(), add = TRUE)

  if (backend == "fast") {
    return(.mtlasso_fast(X, Y, lambda = lambda, lambda_seq = lambda_seq,
                         nlambda = nlambda, lambda_min_ratio = lambda_min_ratio,
                         nfolds = nfolds, standardize = standardize,
                         verbose = verbose, seed = seed,
                         par = par, n.cores = n.cores,
                         r2_method = r2_method, floor_r2 = floor_r2,
                         folds = folds, cv_mode = cv_mode))
  } else {
    return(.mtlasso_rmtl(X, Y, regularization = regularization,
                         Lam1_seq = lambda_seq, Lam2 = Lam2,
                         nfolds = nfolds, verbose = verbose,
                         seed = seed, par = par, n.cores = n.cores,
                         r2_method = r2_method, floor_r2 = floor_r2,
                         cv_mode = cv_mode))
  }
}


#' Fast Multi-Task LASSO with L21 penalty
#'
#' Custom implementation optimized for the case where all tasks share the same X.
#' Uses block coordinate descent with group soft-thresholding.
#'
#' @keywords internal
.mtlasso_fast <- function(X, Y, lambda = NULL, lambda_seq = NULL,
                          nlambda = 20, lambda_min_ratio = 0.01,
                          nfolds = 5, standardize = FALSE,
                          verbose = FALSE, seed = 123,
                          par = FALSE, n.cores = 1,
                          r2_method = c("refit", "oos"),
                          floor_r2 = FALSE, folds = NULL,
                          cv_mode = c("plain", "nested")) {

  r2_method <- match.arg(r2_method)
  cv_mode <- match.arg(cv_mode)
  if (!is.null(lambda)) .cd_check(lambda, "lambda")
  if (!is.null(lambda_seq)) .cd_check(lambda_seq, "lambda_seq", path = TRUE)
  .cd_check(nlambda, "nlambda", lower = 1)
  .cd_check(lambda_min_ratio, "lambda_min_ratio", .Machine$double.xmin, 1)
  set.seed(seed)
  input <- .cd_inputs(X, Y)
  X <- input$X
  Y <- input$Y
  train <- .cd_folds(nrow(X), nfolds, folds)

  # A given lambda_seq is used as it is. Otherwise every training set anchors
  # the path at its own lambda_max = max_j ||X_j'Y|| / n, so the folds share
  # relative positions.
  lambda_path <- function(cd) {
    if (!is.null(lambda_seq)) return(lambda_seq)
    .cd_slack * sqrt(max(rowSums((crossprod(cd$X, cd$Y) / nrow(cd$X))^2))) *
      exp(seq(0, log(lambda_min_ratio), length.out = nlambda))
  }
  # the sparse group lasso row update without its L1 part
  pars <- function(lambda) cbind(0, lambda, 0)

  cd <- .cd_train(X, Y, standardize = standardize)
  full_path <- lambda_path(cd)
  cv_mse <- NULL
  cv_converged <- TRUE
  if (!is.null(lambda)) {
    best_lambda <- lambda
    fold_lambda <- rep(lambda, length(train))
    if (verbose) cat(sprintf("Using provided lambda: %.6f\n", best_lambda))
  } else {
    if (verbose) cat("Running cross-validation...\n")
    tuned <- .cd_over_folds(length(train), function(k) {
      cd <- .cd_train(X, Y, train[[k]], standardize)
      path <- lambda_path(cd)
      fit <- .cd_path(cd, pars(path), X = X[-train[[k]], , drop = FALSE],
                      Y = Y[-train[[k]], , drop = FALSE], max_iter = 200)
      list(mse = rowMeans(fit$mse), converged = fit$converged, lambda = path)
    }, par, n.cores, seed, verbose)
    cv_mse <- Reduce(`+`, lapply(tuned, `[[`, "mse")) / length(train)
    cv_converged <- all(vapply(tuned, `[[`, NA, "converged"))
    best <- which.min(cv_mse)
    best_lambda <- full_path[best]
    fold_lambda <- vapply(tuned, function(f) f$lambda[best], 0)
    if (verbose) cat(sprintf("Best lambda: %.6f (index %d, CV MSE: %.4f)\n",
                             best_lambda, best, cv_mse[best]))
  }

  if (verbose) cat("Fitting final model...\n")
  final <- .cd_solve(cd, pars(best_lambda), max_iter = 1000, tol = 1e-5)

  nested <- .cv_nested(cv_mode)
  if (nested) {
    # lambda chosen on each fold's training samples (see nested_cv.R)
    refit <- function(X_tr, Y_tr, foldid, s) {
      .mtlasso_fast(X_tr, Y_tr, lambda = lambda, lambda_seq = lambda_seq,
                    nlambda = nlambda, lambda_min_ratio = lambda_min_ratio,
                    standardize = standardize, seed = s,
                    r2_method = r2_method, folds = foldid, cv_mode = "plain")$coef
    }
    pred <- .nested_cv_pred(X, Y, train, refit, seed,
                            par = par, n.cores = n.cores)
  } else {
    cv <- .cd_cv_pred(X, Y, train, standardize, lapply(fold_lambda, pars),
                      par = par, n.cores = n.cores, seed = seed)
    pred <- cv$pred
    cv_converged <- cv_converged && cv$converged
  }

  result <- .cd_model("mtlasso", X, Y, final$B / cd$x_sd, pred, r2_method,
                      floor_r2, nested, final$converged, cv_converged)
  result$transcripts <- lapply(result$transcripts, function(tx) {
    tx$regularization <- "L21"
    tx
  })
  result$regularization <- "L21"
  result$best_lambda <- best_lambda
  result$lambda_seq <- full_path
  result$backend <- "fast"
  result$cv_mse <- cv_mse
  result
}


#' Fit L21-penalized multi-task regression via block coordinate descent
#'
#' Compiled; see .fit_mtl_l21_r for the R reference it reproduces. XtY is
#' accepted for compatibility and not used. XtX_diag, when given, is the
#' curvature X_j'X_j / n of each row update.
#'
#' @keywords internal
.fit_mtl_l21 <- function(X, Y, lambda, XtX_diag = NULL, XtY = NULL,
                         W_init = NULL, max_iter = 500, tol = 1e-4) {
  cd <- .cd_data(X, Y)
  if (!is.null(XtX_diag)) cd$d <- as.double(XtX_diag)
  .cd_solve(cd, c(0, lambda, 0), B0 = W_init,
            max_iter = max_iter, tol = tol)$B
}

#' L21 multi-task regression by block coordinate descent: R reference
#'
#' Kept to test the compiled solver against. XtY is not used.
#' @keywords internal
#' @noRd
.fit_mtl_l21_r <- function(X, Y, lambda, XtX_diag = colSums(X^2) / nrow(X),
                           XtY = NULL, W_init = NULL, max_iter = 500, tol = 1e-4) {
  .cd_reference(X, Y, W_init, function(g, d, b) {
    norm <- sqrt(sum(g^2))
    if (norm > lambda) (1 - lambda / norm) * g / d else 0 * g
  }, max_iter, tol, XtX_diag)
}


#' RMTL backend for Multi-Task LASSO
#'
#' Uses the RMTL package. Slower but supports Trace and Lasso regularization.
#'
#' @keywords internal
.mtlasso_rmtl <- function(X, Y, regularization = "L21",
                          Lam1_seq = NULL, Lam2 = 0,
                          nfolds = 5, verbose = FALSE, seed = 123,
                          par = FALSE, n.cores = 1,
                          r2_method = c("refit", "oos"),
                          floor_r2 = FALSE,
                          cv_mode = c("plain", "nested")) {

  r2_method <- match.arg(r2_method)
  cv_mode <- match.arg(cv_mode)
  Lam1_seq_given <- Lam1_seq
  set.seed(seed)
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Y)
  tx_names <- colnames(Y)
  snp_names <- colnames(X)

  if (is.null(tx_names)) {
    tx_names <- paste0("Transcript", 1:q)
    colnames(Y) <- tx_names
  }
  if (is.null(snp_names)) {
    snp_names <- paste0("SNP", 1:p)
    colnames(X) <- snp_names
  }

  # RMTL format: list of X matrices and Y vectors
  X_list <- lapply(1:q, function(i) as.matrix(X))
  Y_list <- lapply(1:q, function(i) Y[, i])

  if (is.null(Lam1_seq)) {
    Lam1_seq <- 10^seq(1, -3, length.out = 15)
  }

  if (verbose) cat("Running RMTL cross-validation...\n")

  cv_result <- tryCatch({
    RMTL::cvMTL(
      X = X_list, Y = Y_list,
      type = "Regression",
      Regularization = regularization,
      Lam1_seq = Lam1_seq,
      Lam2 = Lam2,
      opts = list(init = 0, tol = 1e-4, maxIter = 500),
      nfolds = nfolds,
      stratify = FALSE,
      parallel = par,
      ncores = n.cores
    )
  }, error = function(e) {
    stop("RMTL failed: ", e$message)
  })

  best_lambda <- cv_result$Lam1.min
  if (verbose) cat(sprintf("Best lambda: %.6f\n", best_lambda))

  # Fit final model
  if (verbose) cat("Fitting final model...\n")
  final_model <- RMTL::MTL(
    X = X_list, Y = Y_list,
    type = "Regression",
    Regularization = regularization,
    Lam1 = best_lambda,
    Lam2 = Lam2,
    opts = list(init = 0, tol = 1e-5, maxIter = 1000)
  )

  W <- final_model$W
  intercepts <- final_model$C

  nested <- .cv_nested(cv_mode)
  if (nested) {
    # lambda chosen on each fold's training samples (see nested_cv.R)
    refit <- function(X_tr, Y_tr, foldid, s) {
      fit <- .mtlasso_rmtl(X_tr, Y_tr, regularization = regularization,
                           Lam1_seq = Lam1_seq_given, Lam2 = Lam2,
                           nfolds = max(foldid), seed = s,
                           r2_method = r2_method, cv_mode = "plain")
      # RMTL predicts with its own intercept C, as predict.MTL does; its
      # solver stops early, so C can differ from mean(Y) - mean(X) W by
      # about 1e-2 SD
      list(coef = fit$coef, intercept = as.numeric(fit$intercepts))
    }
    cv_preds <- .nested_cv_pred(X, Y, .isotwas_folds(n, nfolds, seed)$train,
                                refit, seed, par = par, n.cores = n.cores)
  } else {
    # CV predictions: RMTL refitted to each fold at the chosen lambda
    cv_folds <- caret::createFolds(1:n, k = nfolds, returnTrain = TRUE)
    cv_preds <- matrix(0, nrow = n, ncol = q)

    if (verbose) cat("Computing CV predictions...\n")

    for (fold_idx in 1:nfolds) {
      train_idx <- cv_folds[[fold_idx]]
      test_idx <- setdiff(1:n, train_idx)

      X_train_list <- lapply(1:q, function(i) as.matrix(X[train_idx, , drop = FALSE]))
      Y_train_list <- lapply(1:q, function(i) Y[train_idx, i])
      X_test <- X[test_idx, , drop = FALSE]

      fold_model <- tryCatch({
        RMTL::MTL(
          X = X_train_list, Y = Y_train_list,
          type = "Regression",
          Regularization = regularization,
          Lam1 = best_lambda,
          Lam2 = Lam2,
          opts = list(init = 0, tol = 1e-4, maxIter = 500)
        )
      }, error = function(e) NULL)

      if (!is.null(fold_model)) {
        cv_preds[test_idx, ] <- as.matrix(X_test) %*% fold_model$W +
          matrix(fold_model$C, nrow = length(test_idx), ncol = q, byrow = TRUE)
      }
    }
  }

  # R² and p-values
  r2_vec <- numeric(q)
  p_vec <- numeric(q)

  for (j in 1:q) {
    y <- Y[, j]
    pred <- cv_preds[, j]

    scored <- .score_r2(y, pred, method = r2_method)
    r2_vec[j] <- if (floor_r2) max(0, scored$R2) else scored$R2
    p_vec[j] <- scored$P
  }

  # Build output
  transcripts <- list()
  for (j in 1:q) {
    tx_name <- tx_names[j]
    weights_df <- tibble::tibble(
      SNP = snp_names,
      Weight = W[, j]
    )
    weights_df <- subset(weights_df, Weight != 0)

    transcripts[[tx_name]] <- create_transcript_model(
      transcript_id = tx_name,
      weights = weights_df,
      r2 = r2_vec[j],
      pvalue = p_vec[j],
      predicted = cv_preds[, j]
    )
    transcripts[[tx_name]]$regularization <- regularization
  }

  result <- create_isotwas_model(
    method = "mtlasso",
    transcripts = transcripts,
    n_samples = n,
    n_snps = p
  )

  result$coef <- matrix(W, p, q, dimnames = list(snp_names, tx_names))
  result$regularization <- regularization
  result$best_lambda <- best_lambda
  result$Lam2 <- Lam2
  result$intercepts <- intercepts
  result$backend <- "rmtl"

  result$nested_cv <- nested
  result$cv_mode <- if (nested) "nested" else "plain"
  result <- .drop_null_fits(result, Y)

  return(result)
}


#' Multivariate Multi-Task LASSO with multiple regularization comparison
#'
#' Runs MTLASSO with different regularization types and returns the best model
#' based on cross-validated MSE.
#'
#' @param X matrix, design matrix of SNP dosages (n x p)
#' @param Y matrix, matrix of isoform expression across columns (n x q)
#' @param regularizations character vector, regularization types to compare
#' @param nfolds int, number of CV folds
#' @param verbose logical, print progress
#' @param seed int, random seed
#' @param par logical, use parallel processing for CV folds
#' @param n.cores int, number of cores for parallel processing
#'
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#' @return isotwas_model object with best regularization
#'
#' @export
multivariate_mtlasso_cv <- function(X,
                                     Y,
                                     regularizations = c("L21", "Trace", "Lasso"),
                                     nfolds = 5,
                                     verbose = FALSE,
                                     seed = 123,
                                     par = FALSE,
                                     n.cores = 1,
                                     cv_mode = c("plain", "nested")) {

  cv_mode <- match.arg(cv_mode)

  # names an unnamed Y as the fits do, so transcripts can be looked up in it
  input <- .cd_inputs(X, Y)
  X <- input$X
  Y <- input$Y

  best_mse <- Inf
  best_model <- NULL

  for (reg in regularizations) {
    if (verbose) cat(sprintf("Trying regularization: %s\n", reg))

    # Use fast backend for L21, RMTL for others
    backend <- if (reg == "L21") "fast" else "rmtl"

    model <- tryCatch({
      multivariate_mtlasso(
        X = X, Y = Y,
        regularization = reg,
        nfolds = nfolds,
        verbose = FALSE,
        seed = seed,
        par = par,
        n.cores = n.cores,
        backend = backend,
        cv_mode = cv_mode
      )
    }, error = function(e) {
      if (verbose) cat(sprintf("  Failed: %s\n", e$message))
      NULL
    })

    if (!is.null(model)) {
      mse <- mean(sapply(model$transcripts, function(tx) {
        y <- Y[, tx$transcript_id]
        pred <- tx$predicted
        mean((y - pred)^2)
      }))

      if (verbose) cat(sprintf("  Mean MSE: %.4f, Mean R2: %.4f\n",
                               mse, mean(model$summary$r2)))

      if (is.finite(mse) && mse < best_mse) {
        best_mse <- mse
        best_model <- model
      }
    }
  }

  if (is.null(best_model)) {
    stop("All regularization types failed or gave no finite cross-validated error")
  }

  if (verbose) cat(sprintf("Best regularization: %s\n", best_model$regularization))

  return(best_model)
}
