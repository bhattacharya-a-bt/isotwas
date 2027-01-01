#' Multivariate Sparse Group LASSO
#'
#' Select shared SNPs and transcript-specific effects with sparse group lasso.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param alpha numeric, mixing parameter between group and individual sparsity (0-1)
#'   alpha=1 is pure LASSO, alpha=0 is pure group LASSO
#' @param nlambda int, number of lambda values to try
#' @param lambda_min_ratio numeric, ratio of minimum to maximum penalty in (0, 1].
#' @param nfolds int, number of CV folds
#' @param standardize logical, standardize X before fitting
#' @param verbose logical
#' @param seed int, random seed
#' @param par logical, use parallel processing for CV folds
#' @param n.cores int, number of cores for parallel processing
#' @param r2_method character, "refit" (default) uses adjusted R-squared from
#'   lm(obs ~ pred); "oos" uses 1 - SS_res/SS_tot.
#' @param floor_r2 logical, clamp a negative R-squared to 0, as earlier
#'   versions did. Default FALSE.
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample.
#'
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#'
#' @details
#' Each fold estimates training means and optional SNP scales and evaluates
#' the same fractions of its maximum penalty. The selected fraction determines
#' the full-sample penalty. Empty fits and predictions without positive
#' correlation receive a nominal P-value of one.
#'
#' @return An isotwas_model with final and CV convergence flags
#'   (\code{converged}, \code{cv_converged}).
#'
#' @export
multivariate_sgl <- function(X,
                              Y,
                              alpha = 0.5,
                              nlambda = 20,
                              lambda_min_ratio = 0.01,
                              nfolds = 5,
                              standardize = FALSE,
                              verbose = FALSE,
                              seed = 123,
                              par = FALSE,
                              n.cores = 1,
                              r2_method = c("refit", "oos"),
                              floor_r2 = FALSE,
                              folds = NULL,
                              cv_mode = c("plain", "nested")) {
  cv_mode <- match.arg(cv_mode)

  r2_method <- match.arg(r2_method)
  .cd_check(alpha, "alpha", upper = 1)
  .cd_check(nlambda, "nlambda", lower = 1)
  .cd_check(lambda_min_ratio, "lambda_min_ratio", .Machine$double.xmin, 1)
  restore <- .rng_restorer(X, Y, folds, seed)
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  input <- .cd_inputs(X, Y)
  X <- input$X
  Y <- input$Y
  train <- .cd_folds(nrow(X), nfolds, folds)

  # Every training set anchors the path at its own lambda_max, so the folds
  # share relative positions, and best_lambda is the full-data value at the
  # chosen one
  lambda_path <- function(cd) {
    .cd_slack * .compute_lambda_max_sgl(cd$X, cd$Y, alpha) *
      exp(seq(0, log(lambda_min_ratio), length.out = nlambda))
  }

  if (verbose) cat("Running cross-validation for lambda selection...\n")
  tuned <- .cd_over_folds(length(train), function(k) {
    cd <- .cd_train(X, Y, train[[k]], standardize)
    lambda <- lambda_path(cd)
    fit <- .cd_path(cd, .sgl_pars(lambda, alpha),
                    X = X[-train[[k]], , drop = FALSE],
                    Y = Y[-train[[k]], , drop = FALSE], max_iter = 500)
    c(fit, list(lambda = lambda))
  }, par, n.cores, seed, verbose)

  cv_mse <- Reduce(`+`, lapply(tuned, `[[`, "mse")) / length(train)
  best <- which.min(rowMeans(cv_mse))

  if (verbose) cat("Fitting final model...\n")
  cd <- .cd_train(X, Y, standardize = standardize)
  lambda_seq <- lambda_path(cd)
  best_lambda <- lambda_seq[best]
  if (verbose) cat(sprintf("Best lambda: %.6f (index %d)\n", best_lambda, best))
  final <- .cd_solve(cd, .sgl_pars(best_lambda, alpha),
                     max_iter = 1000, tol = 1e-5)

  cv_converged <- all(vapply(tuned, `[[`, NA, "converged"))
  nested <- .cv_nested(cv_mode)
  if (nested) {
    # The penalty chosen on each fold's training samples (see nested_cv.R)
    refit <- function(X_tr, Y_tr, foldid, s) {
      multivariate_sgl(X_tr, Y_tr, alpha = alpha, nlambda = nlambda,
                       lambda_min_ratio = lambda_min_ratio,
                       standardize = standardize, seed = s,
                       r2_method = r2_method, folds = foldid, cv_mode = "plain")$coef
    }
    pred <- .nested_cv_pred(X, Y, train, refit, seed,
                            par = par, n.cores = n.cores)
  } else {
    cv <- .cd_cv_pred(X, Y, train, standardize,
                      lapply(tuned, function(f) .sgl_pars(f$lambda[best], alpha)),
                      par = par, n.cores = n.cores, seed = seed)
    pred <- cv$pred
    cv_converged <- cv_converged && cv$converged
  }

  result <- .cd_model("sgl", X, Y, final$B / cd$x_sd, pred, r2_method, floor_r2,
                      nested, final$converged, cv_converged)
  result$alpha <- alpha
  result$best_lambda <- best_lambda
  result$cv_mse <- cv_mse
  result$lambda_seq <- lambda_seq
  result
}


#' Compute lambda_max for Sparse Group LASSO
#'
#' The smallest lambda at which no SNP enters: with g a row of X'Y / n, the
#' largest root over rows of ||soft(g, alpha lambda)|| = (1 - alpha) lambda.
#' It lies between the largest |g| and the largest row norm.
#' @keywords internal
.compute_lambda_max_sgl <- function(X, Y, alpha) {
  G <- abs(crossprod(X, Y)) / nrow(X)
  norms <- sqrt(rowSums(G^2))
  lower <- max(G)
  upper <- max(norms)
  # a row's root is at most its norm
  G <- G[norms >= lower, , drop = FALSE]
  excess <- function(lambda) {
    sqrt(max(rowSums(pmax(G - alpha * lambda, 0)^2))) - (1 - alpha) * lambda
  }
  if (excess(lower) <= 0) return(lower)
  if (excess(upper) >= 0) return(upper)
  root <- stats::uniroot(excess, c(lower, upper), tol = 1e-12 * upper)
  min(upper, root$root + 1e-12 * upper)
}


#' Fit Sparse Group LASSO using coordinate descent
#'
#' Compiled; see .fit_sgl_r for the R reference it reproduces.
#' @keywords internal
.fit_sgl <- function(X, Y, lambda, alpha, B_init = NULL, max_iter = 500, tol = 1e-4) {
  .cd_solve(.cd_data(X, Y), .sgl_pars(lambda, alpha),
            B0 = B_init, max_iter = max_iter, tol = tol)$B
}

#' Penalties of the sparse group lasso row update, one row per lambda
#' @noRd
.sgl_pars <- function(lambda, alpha) cbind(alpha * lambda, (1 - alpha) * lambda, 0)

#' Sparse group lasso by coordinate descent: R reference implementation
#'
#' Kept to test the compiled solver against.
#' @keywords internal
#' @noRd
.fit_sgl_r <- function(X, Y, lambda, alpha, B_init = NULL, max_iter = 500, tol = 1e-4) {
  .cd_reference(X, Y, B_init, function(g, d, b) {
    s <- .soft(g, alpha * lambda)
    norm <- sqrt(sum(s^2))
    group <- (1 - alpha) * lambda
    if (norm > group) (1 - group / norm) * s / d else 0 * s
  }, max_iter, tol)
}


#' Cross-validated Sparse Group LASSO with automatic alpha selection
#'
#' Runs SGL over a grid of alpha values and selects the best combination
#' of alpha and lambda via cross-validation.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param alpha_seq numeric vector, sequence of alpha values to try
#' @param nlambda int, number of lambda values per alpha
#' @param nfolds int, number of CV folds
#' @param verbose logical
#' @param seed int, random seed
#' @param par logical, use parallel processing for CV folds
#' @param n.cores int, number of cores for parallel processing
#'
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#' @return isotwas_model object with best alpha and lambda
#' @details Nested CV retunes lambda for each alpha. Selecting alpha on the
#' same predictions used for scoring can still inflate performance.
#'
#' @export
multivariate_sgl_cv <- function(X,
                                 Y,
                                 alpha_seq = c(0.1, 0.5, 0.9),
                                 nlambda = 15,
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

  for (alpha in alpha_seq) {
    if (verbose) cat(sprintf("Trying alpha = %.2f\n", alpha))

    model <- multivariate_sgl(
      X = X, Y = Y,
      alpha = alpha,
      nlambda = nlambda,
      nfolds = nfolds,
      verbose = FALSE,
      seed = seed,
      par = par,
      n.cores = n.cores,
      cv_mode = cv_mode
    )

    # Compute mean MSE from CV predictions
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

  if (is.null(best_model)) {
    stop("multivariate_sgl_cv: no alpha gave a finite cross-validated error")
  }

  if (verbose) cat(sprintf("Best alpha: %.2f\n", best_model$alpha))

  return(best_model)
}
