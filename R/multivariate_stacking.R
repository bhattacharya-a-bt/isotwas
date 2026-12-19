#' Multivariate Super Learner Stacking
#'
#' Combines predictions from multiple base methods using optimal weights
#' learned via cross-validation. This meta-learner approach typically
#' improves upon the best single method.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param Y.rep matrix, matrix of G isoform expression with replicates (optional)
#' @param R int, number of replicates (optional)
#' @param id vector, vector of sample ids (optional)
#' @param Omega matrix, precision matrix of Y (optional, computed if not provided)
#' @param base_methods character vector, methods to use as base learners.
#'   Available: "multi_enet", "univariate_enet", "ridge", "lasso", "spls"
#' @param nfolds_stack int, number of CV folds for stacking weights
#' @param verbose logical
#' @param seed int, random seed
#' @param folds optional cross-validation folds: a list with one vector of
#'   training-row indices per fold, or a vector of fold labels 1..K, one per
#'   sample. NULL (the default) draws them from \code{seed} as before;
#'   compute_isotwas passes every method the same folds.
#'   They replace the nfolds_stack folds for the stacking weights; the
#'   3-fold tuning of the base learners is unchanged.
#' @details With \code{cv_mode = "nested"} the cross-validated R-squared comes from nested cross-validation:
#'   each fold chooses the base learners' penalties and the stacking weights by
#'   cross-validation within its own training samples, and predicts its held-
#'   out samples with that fit. The weights are the fit to all samples.
#' @param parallel logical, use parallel processing for base methods
#' @param n.cores int, number of cores for parallel processing
#'
#' @param r2_method character, how the cross-validated R-squared is scored:
#'   "refit" (the default), the adjusted R-squared of lm(obs ~ pred) that
#'   calc.r2() and the other methods use, or "oos", the direct out-of-sample
#'   R-squared 1 - SS_res/SS_tot that this method used before.
#'   compute_isotwas() passes "oos" under \code{r2_scale = 'legacy'}.
#' @param floor_r2 logical, clamp a negative R-squared to 0, as earlier
#'   versions did. Default FALSE.
#' @param cv_mode character, cross-validation scoring mode: "plain" (the
#'   default) reuses the held-out predictions of the tuning cross-validation
#'   itself; "nested" reruns the whole tuning procedure within each outer
#'   fold and scores those predictions. See Details.
#' @return isotwas_model object with stacked predictions
#'
#' @export
multivariate_stacking <- function(X,
                                   Y,
                                   Y.rep = NULL,
                                   R = NULL,
                                   id = NULL,
                                   Omega = NULL,
                                   base_methods = c("multi_enet", "univariate_enet", "ridge", "lasso"),
                                   nfolds_stack = 5,
                                   verbose = FALSE,
                                   seed = 123,
                                   parallel = FALSE,
                                   n.cores = 1,
                                   r2_method = c("refit", "oos"),
                                   floor_r2 = FALSE,
                                   folds = NULL,
                                   cv_mode = c("plain", "nested")) {
                                   cv_mode <- match.arg(cv_mode)

  r2_method <- match.arg(r2_method)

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

  # Compute Omega if needed and not provided
  if (is.null(Omega) && !is.null(Y.rep)) {
    if (verbose) cat("Computing Omega...\n")
    omega_list <- compute_omega(Y, Y.rep, R, id, method = "mean",
                                nlambda = 5, verbose = FALSE)
    Omega <- omega_list$icov[[length(omega_list$icov)]]
  } else if (is.null(Omega)) {
    Omega <- diag(q)
  }

  # Tune each base learner once per call, by a quick CV on these samples,
  # rather than once per stacking fold
  if (verbose) cat("Pre-computing optimal hyperparameters...\n")
  dz <- .stack_designs(X, Y)
  param_cache <- .precompute_hyperparams(X, Y, base_methods, seed, dz)

  # Create CV folds for stacking
  stack_folds <- caret::createFolds(1:n, k = nfolds_stack, returnTrain = TRUE)
  if (!is.null(folds)) {
    folds <- .as_folds(folds, n)
    stack_folds <- folds$train
    nfolds_stack <- folds$nfolds
  }

  # Initialize prediction matrices for each base method
  base_preds <- list()
  for (method in base_methods) {
    base_preds[[method]] <- matrix(0, nrow = n, ncol = q)
  }

  if (verbose) cat("Generating base learner predictions via CV...\n")

  # Get CV predictions from each base method
  for (fold_idx in 1:nfolds_stack) {
    if (verbose) cat(sprintf("  Fold %d/%d\n", fold_idx, nfolds_stack))

    train_idx <- stack_folds[[fold_idx]]
    test_idx <- setdiff(1:n, train_idx)

    X_train <- X[train_idx, , drop = FALSE]
    Y_train <- Y[train_idx, , drop = FALSE]
    X_test <- X[test_idx, , drop = FALSE]
    # build this fold's compressed design once, before any fork; it serves
    # every glmnet base method
    dz(test_idx, q)

    # Fit all base methods (optionally in parallel)
    if (parallel && n.cores > 1 && length(base_methods) > 1) {
      fold_preds <- .mclapply_seeded(base_methods, function(method) {
        .fit_base_method_fast(method, X_train, Y_train, X_test,
                              param_cache[[method]], seed + fold_idx,
                              dz, test_idx)
      }, mc.cores = min(n.cores, length(base_methods)), seed = seed + fold_idx)
      names(fold_preds) <- base_methods
    } else {
      fold_preds <- lapply(base_methods, function(method) {
        .fit_base_method_fast(method, X_train, Y_train, X_test,
                              param_cache[[method]], seed + fold_idx,
                              dz, test_idx)
      })
      names(fold_preds) <- base_methods
    }

    for (method in base_methods) {
      base_preds[[method]][test_idx, ] <- fold_preds[[method]]
    }
  }

  if (verbose) cat("Learning stacking weights...\n")

  # Learn stacking weights for each transcript using NNLS
  stack_weights <- matrix(0, nrow = length(base_methods), ncol = q)
  rownames(stack_weights) <- base_methods
  colnames(stack_weights) <- tx_names

  final_preds <- matrix(0, nrow = n, ncol = q)

  for (j in 1:q) {
    # Build design matrix of base predictions for this transcript
    Z <- sapply(base_methods, function(m) base_preds[[m]][, j])

    # Non-negative least squares for weights
    weights <- .nnls_weights_fast(Z, Y[, j])
    stack_weights[, j] <- weights

    # Final stacked prediction
    final_preds[, j] <- Z %*% weights
  }

  if (verbose) cat("Fitting final models on full data...\n")

  # Fit final models on full data for each base method (using cached params)
  final_base_models <- list()
  for (method in base_methods) {
    final_base_models[[method]] <- .fit_base_method_coef(
      method, X, Y, param_cache[[method]], seed, dz
    )
  }

  # Combine base model weights using stacking weights
  stacked_weights_list <- .combine_base_weights(
    final_base_models, stack_weights, base_methods, tx_names, snp_names
  )

  coef_mat <- matrix(0, p, q, dimnames = list(snp_names, tx_names))
  for (m_idx in seq_along(base_methods)) {
    coef_mat <- coef_mat + sweep(final_base_models[[base_methods[m_idx]]], 2,
                                 stack_weights[m_idx, ], "*")
  }

  nested <- .cv_nested(cv_mode)
  if (nested) {
    # The base learners' penalties and the stacking weights chosen on each
    # fold's training samples (see nested_cv.R)
    refit <- function(X_tr, Y_tr, foldid, s) {
      multivariate_stacking(X_tr, Y_tr, Omega = Omega,
                            base_methods = base_methods, seed = s,
                            r2_method = r2_method, folds = foldid, cv_mode = "plain")$coef
    }
    final_preds <- .nested_cv_pred(X, Y, stack_folds, refit, seed,
                                   par = parallel, n.cores = n.cores)
  }

  # Compute R² and p-values for stacked predictions
  r2_vec <- numeric(q)
  p_vec <- numeric(q)

  for (j in 1:q) {
    y <- Y[, j]
    pred <- final_preds[, j]

    scored <- .score_r2(y, pred, method = r2_method)
    r2_vec[j] <- if (floor_r2) max(0, scored$R2) else scored$R2
    p_vec[j] <- scored$P
  }

  # Build output
  transcripts <- list()
  for (j in 1:q) {
    tx_name <- tx_names[j]
    weights_df <- stacked_weights_list[[j]]

    transcripts[[tx_name]] <- create_transcript_model(
      transcript_id = tx_name,
      weights = weights_df,
      r2 = r2_vec[j],
      pvalue = p_vec[j],
      predicted = final_preds[, j]
    )
    transcripts[[tx_name]]$stack_weights <- stack_weights[, j]
  }

  result <- create_isotwas_model(
    method = "stacking",
    transcripts = transcripts,
    n_samples = n,
    n_snps = p
  )

  result$coef <- coef_mat
  result$base_methods <- base_methods
  result$stack_weights_matrix <- stack_weights

  result$nested_cv <- nested
  result$cv_mode <- if (nested) "nested" else "plain"
  result <- .drop_null_fits(result, Y)

  return(result)
}


#' Precompute optimal hyperparameters for each method
#' @keywords internal
.precompute_hyperparams <- function(X, Y, base_methods, seed, dz = NULL) {
  param_cache <- list()
  q <- ncol(Y)
  N <- nrow(X)
  # cv.glmnet(nfolds = 3) drew sample(rep(seq(3), length = N)); .cv_glmnet
  # reproduces it on compressed rows when dz provides them. multi_enet,
  # ridge and lasso draw the same tuning folds, as does the first
  # univariate_enet transcript; the full-data design serves every fit.
  cv_designs <- function(foldid, q_fit, memo = TRUE) {
    if (is.null(dz)) return(NULL)
    list(full = dz(integer(0), q_fit),
         folds = lapply(1:3, function(i) dz(which(foldid == i), q_fit, memo)))
  }

  for (method in base_methods) {
    set.seed(seed)

    if (method %in% c("multi_enet", "ridge", "lasso")) {
      alpha <- switch(method,
                      "multi_enet" = 0.5,
                      "ridge" = 0,
                      "lasso" = 1)

      # Quick 3-fold CV to get lambda
      foldid <- sample(rep(seq(3), length = N))
      fit <- .cv_glmnet(X, Y, foldid, family = "mgaussian", alpha = alpha,
                        standardize = FALSE,
                        designs = cv_designs(foldid, q))
      param_cache[[method]] <- list(lambda = fit$lambda.min)

    } else if (method == "univariate_enet") {
      # For univariate, get lambda for each transcript
      lambdas <- sapply(1:q, function(j) {
        foldid <- sample(rep(seq(3), length = N))
        fit <- .cv_glmnet(X, Y[, j], foldid, family = "gaussian", alpha = 0.5,
                          designs = cv_designs(foldid, 1L, memo = j == 1),
                          j = j)
        fit$lambda.min
      })
      param_cache[[method]] <- list(lambda = lambdas)

    } else if (method == "spls") {
      # Pre-compute optimal K and eta via quick CV
      # Use coarser grid for speed: K in 1:min(q,3), eta in c(0.1, 0.5, 0.9)
      max_K <- min(q, 3)
      X_clean <- X[, apply(X, 2, sd) != 0, drop = FALSE]

      opt <- tryCatch({
        spls::cv.spls(
          x = X_clean, y = Y,
          fold = 3,  # Quick 3-fold CV
          K = 1:max_K,
          eta = c(0.1, 0.5, 0.9),  # Coarser grid
          scale.x = FALSE, scale.y = FALSE,
          plot.it = FALSE
        )
      }, error = function(e) {
        list(K.opt = 1, eta.opt = 0.5)
      })

      param_cache[[method]] <- list(K = opt$K.opt, eta = opt$eta.opt)
    }
  }

  return(param_cache)
}


#' Fast base method fitting using pre-computed hyperparameters
#' @keywords internal
.fit_base_method_fast <- function(method, X_train, Y_train, X_test, params, seed,
                                  dz = NULL, drop = NULL) {
  q <- ncol(Y_train)
  n_test <- nrow(X_test)
  preds <- matrix(0, nrow = n_test, ncol = q)
  mg <- function(alpha) .stack_mgaussian(X_train, Y_train, alpha,
                                         params$lambda, dz, drop)

  tryCatch({
    if (method == "multi_enet") {
      fit <- mg(0.5)
      pred_list <- predict(fit, newx = X_test, s = params$lambda)
      for (j in 1:q) {
        preds[, j] <- pred_list[, j, 1]
      }

    } else if (method == "univariate_enet") {
      for (j in 1:q) {
        fit <- .stack_gaussian(X_train, Y_train, j, params$lambda[j], dz, drop)
        preds[, j] <- predict(fit, newx = X_test, s = params$lambda[j])
      }

    } else if (method == "ridge") {
      fit <- mg(0)
      pred_list <- predict(fit, newx = X_test, s = params$lambda)
      for (j in 1:q) {
        preds[, j] <- pred_list[, j, 1]
      }

    } else if (method == "lasso") {
      fit <- mg(1)
      pred_list <- predict(fit, newx = X_test, s = params$lambda)
      for (j in 1:q) {
        preds[, j] <- pred_list[, j, 1]
      }

    } else if (method == "spls") {
      # Filter zero-variance columns
      train_sd <- apply(X_train, 2, sd)
      test_sd <- apply(X_test, 2, sd)
      keep_cols <- which(train_sd != 0 & test_sd != 0)

      if (length(keep_cols) > 0) {
        fit <- spls::spls(
          x = X_train[, keep_cols, drop = FALSE],
          y = Y_train,
          K = params$K,
          eta = params$eta,
          scale.x = FALSE, scale.y = FALSE
        )
        preds <- predict(fit, X_test[, keep_cols, drop = FALSE])
      }
    }
  }, error = function(e) {
    # Return zeros on error
  })

  return(preds)
}


#' Get coefficients from base method using pre-computed hyperparameters
#' @keywords internal
.fit_base_method_coef <- function(method, X, Y, params, seed, dz = NULL) {
  q <- ncol(Y)
  p <- ncol(X)
  coef_mat <- matrix(0, nrow = p, ncol = q)
  mg <- function(alpha) .stack_mgaussian(X, Y, alpha, params$lambda, dz,
                                         integer(0))

  tryCatch({
    if (method == "multi_enet") {
      fit <- mg(0.5)
      for (j in 1:q) {
        coef_mat[, j] <- as.numeric(coef(fit)[[j]])[-1]
      }

    } else if (method == "univariate_enet") {
      for (j in 1:q) {
        fit <- .stack_gaussian(X, Y, j, params$lambda[j], dz, integer(0))
        coef_mat[, j] <- as.numeric(coef(fit))[-1]
      }

    } else if (method == "ridge") {
      fit <- mg(0)
      for (j in 1:q) {
        coef_mat[, j] <- as.numeric(coef(fit)[[j]])[-1]
      }

    } else if (method == "lasso") {
      fit <- mg(1)
      for (j in 1:q) {
        coef_mat[, j] <- as.numeric(coef(fit)[[j]])[-1]
      }

    } else if (method == "spls") {
      # Filter zero-variance columns
      keep_cols <- which(apply(X, 2, sd) != 0)

      if (length(keep_cols) > 0) {
        fit <- spls::spls(
          x = X[, keep_cols, drop = FALSE],
          y = Y,
          K = params$K,
          eta = params$eta,
          scale.x = FALSE, scale.y = FALSE
        )
        coef_spls <- coef(fit)
        coef_mat[keep_cols, ] <- coef_spls
      }
    }
  }, error = function(e) {
    # Return zeros on error
  })

  return(coef_mat)
}


#' Combine base model weights using stacking weights
#' @keywords internal
.combine_base_weights <- function(final_base_models, stack_weights,
                                   base_methods, tx_names, snp_names) {
  q <- length(tx_names)
  p <- length(snp_names)

  result <- list()

  for (j in 1:q) {
    combined_coef <- rep(0, p)

    for (m_idx in seq_along(base_methods)) {
      method <- base_methods[m_idx]
      w <- stack_weights[m_idx, j]
      if (w > 0) {
        combined_coef <- combined_coef + w * final_base_models[[method]][, j]
      }
    }

    weights_df <- tibble::tibble(
      SNP = snp_names,
      Weight = combined_coef
    )
    weights_df <- subset(weights_df, Weight != 0)

    result[[j]] <- weights_df
  }

  return(result)
}


#' Fast non-negative least squares for stacking weights
#' @keywords internal
.nnls_weights_fast <- function(Z, y) {
  n_methods <- ncol(Z)

  # Simple closed-form solution with projection to non-negative
  # Faster than iterative optimization for small n_methods
  ZtZ <- crossprod(Z)
  Zty <- crossprod(Z, y)

  # Try direct solve first
  weights <- tryCatch({
    solve(ZtZ + diag(1e-6, n_methods), Zty)
  }, error = function(e) {
    rep(1 / n_methods, n_methods)
  })

  # Project to non-negative
  weights <- pmax(weights, 0)

  # Normalize to sum to 1
  if (sum(weights) > 0) {
    weights <- weights / sum(weights)
  } else {
    weights <- rep(1 / n_methods, n_methods)
  }

  return(as.vector(weights))
}


.stack_glmnet_methods <- c("multi_enet", "univariate_enet", "ridge", "lasso")

#' Compressed designs for stacking's glmnet fits
#'
#' Returns a function dz(drop, q_fit, keep) giving the compressed design
#' (glmnet_compress.R) of the rows left after dropping `drop`: one already
#' built for these rows, or a new one when compression is on for fits with
#' q_fit responses, or NULL. Designs are kept for
#' reuse unless keep = FALSE: the base methods share the stacking folds,
#' and multi_enet, ridge, lasso and the first univariate_enet transcript
#' share one set of 3-fold tuning folds (each is drawn right after
#' set.seed(seed)).
#' @noRd
.stack_designs <- function(X, Y) {
  n <- nrow(X)
  p <- ncol(X)
  g <- NULL
  memo <- list()
  function(drop, q_fit, keep = TRUE) {
    key <- paste0("d", paste(sort(drop), collapse = ","))
    if (!is.null(memo[[key]])) return(memo[[key]])
    if (!.glmnet_compress_on(n - length(drop), p, q_fit)) return(NULL)
    if (is.null(g)) g <<- .gram_full_memo(X, Y)
    d <- .gram_design(g, drop)
    if (keep) memo[[key]] <<- d
    d
  }
}

#' glmnet(x, y, family = 'mgaussian', alpha, lambda, standardize = FALSE)
#' on the rows left after dropping `drop`, compressed when dz allows
#' @noRd
.stack_mgaussian <- function(X, Y, alpha, lambda, dz, drop) {
  d <- if (is.null(dz)) NULL else dz(drop, ncol(Y))
  if (is.null(d)) {
    return(glmnet::glmnet(x = X, y = Y, family = "mgaussian", alpha = alpha,
                          lambda = lambda, standardize = FALSE))
  }
  .glmnet_compressed(d, family = "mgaussian", alpha = alpha,
                     standardize = FALSE, lambda = lambda)
}

#' glmnet(x, y = Y[, j], alpha = 0.5, lambda) on the rows left after
#' dropping `drop`, compressed when dz allows
#' @noRd
.stack_gaussian <- function(X, Y, j, lambda, dz, drop) {
  d <- if (is.null(dz)) NULL else dz(drop, 1L)
  if (is.null(d)) {
    return(glmnet::glmnet(x = X, y = Y[, j], alpha = 0.5, lambda = lambda))
  }
  .glmnet_compressed(d, j, "gaussian", alpha = 0.5, lambda = lambda)
}
