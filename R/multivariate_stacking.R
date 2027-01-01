#' Multivariate Super Learner Stacking
#'
#' Combine held-out predictions by least squares with nonnegative weights
#' summing to one for each transcript.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param Y.rep,R,id,Omega matrix, int, vector and matrix, respectively, or
#'   NULL, retained for compatibility.
#' @param base_methods character vector, methods to use as base learners.
#'   Available: "multi_enet", "univariate_enet", "ridge", "lasso", "spls"
#' @param nfolds_stack int, number of CV folds for stacking weights
#' @param verbose logical
#' @param seed int, random seed
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample. Applies to stacking weights only.
#' @param parallel logical, use parallel processing for base methods
#' @param n.cores int, number of cores for parallel processing
#'
#' @param r2_method character, "refit" (default) uses adjusted R-squared from
#'   lm(obs ~ pred); "oos" uses 1 - SS_res/SS_tot.
#' @param floor_r2 logical, clamp a negative R-squared to 0, as earlier
#'   versions did. Default FALSE.
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#'
#' @details
#' In nested mode each outer training set selects the base learners'
#' penalties and stacking weights before predicting its holdout. Final
#' weights use all samples.
#'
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

  restore <- .rng_restorer(X, Y, folds, seed)
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  X <- as.matrix(X)
  Y <- as.matrix(Y)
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

  # Tune each base learner once per call, by a quick CV on these samples,
  # rather than once per stacking fold
  if (verbose) cat("Pre-computing optimal hyperparameters...\n")
  dz <- .stack_designs(X, Y)
  params <- lapply(base_methods, .tune_stack_base, X, Y, seed, dz)
  if (all(vapply(params, function(x) all(is.na(x)), NA)) &&
      !isTRUE(all(.centre_cols(Y)$constant))) {
    # .nested_cv_pred() looks for glmnet's reason in a fold with one SNP
    stop("multivariate_stacking: no base method could be tuned",
         if (p == 1 && !"spls" %in% base_methods)
           ": glmnet needs a matrix with 2 or more columns")
  }

  # Create CV folds for stacking
  if (is.null(folds)) {
    stack_folds <- caret::createFolds(1:n, k = nfolds_stack, returnTrain = TRUE)
  } else {
    folds <- .as_folds(folds, n)
    stack_folds <- folds$train
    nfolds_stack <- folds$nfolds
  }

  if (verbose) cat("Generating base learner predictions via CV...\n")

  M <- length(base_methods)
  oof <- array(0, c(n, q, M))
  notes <- character()
  for (fold_idx in 1:nfolds_stack) {
    if (verbose) cat(sprintf("  Fold %d/%d\n", fold_idx, nfolds_stack))

    train_idx <- stack_folds[[fold_idx]]
    test_idx <- setdiff(1:n, train_idx)
    X_train <- X[train_idx, , drop = FALSE]
    Y_train <- Y[train_idx, , drop = FALSE]
    # build this fold's compressed design once, before any fork; it serves
    # every glmnet base method
    dz(test_idx, q)

    fit_base <- function(m) {
      .fit_stack_base(base_methods[m], X_train, Y_train, params[[m]],
                      dz, test_idx)
    }
    # Fit all base methods (optionally in parallel)
    fits <- if (parallel && !is.null(n.cores) && n.cores > 1 && M > 1) {
      .mclapply_seeded(1:M, fit_base, mc.cores = min(n.cores, M),
                       seed = seed + fold_idx)
    } else {
      lapply(1:M, fit_base)
    }

    for (m in 1:M) {
      oof[test_idx, , m] <- sweep(X[test_idx, , drop = FALSE] %*% fits[[m]]$coef,
                                  2, fits[[m]]$intercept, "+")
      notes <- c(notes, sprintf("fold %d: %s", fold_idx, fits[[m]]$notes))
    }
  }

  if (verbose) cat("Learning stacking weights and fitting final models...\n")

  stack_weights <- matrix(0, nrow = M, ncol = q,
                          dimnames = list(base_methods, tx_names))
  final_preds <- matrix(0, nrow = n, ncol = q)
  for (j in 1:q) {
    Z <- matrix(oof[, j, ], n)
    stack_weights[, j] <- .simplex_weights(Z, Y[, j])
    final_preds[, j] <- Z %*% stack_weights[, j]
  }

  # The base fits to all samples, combined with the stacking weights
  coef_mat <- matrix(0, p, q, dimnames = list(snp_names, tx_names))
  for (m in 1:M) {
    fit <- .fit_stack_base(base_methods[m], X, Y, params[[m]], dz, integer(0))
    coef_mat <- coef_mat + sweep(fit$coef, 2, stack_weights[m, ], "*")
    notes <- c(notes, sprintf("all samples: %s", fit$notes))
  }
  if (length(notes) > 0) {
    warning("multivariate_stacking: ", paste(notes, collapse = "; "),
            call. = FALSE)
  }

  nested <- .cv_nested(cv_mode)
  if (nested) {
    # The base learners' penalties and the stacking weights chosen on each
    # fold's training samples (see nested_cv.R)
    refit <- function(X_tr, Y_tr, foldid, s) {
      multivariate_stacking(X_tr, Y_tr, base_methods = base_methods, seed = s,
                            r2_method = r2_method, folds = foldid, cv_mode = "plain")$coef
    }
    final_preds <- .nested_cv_pred(X, Y, stack_folds, refit, seed,
                                   par = parallel, n.cores = n.cores)
  }

  # Score the stacked predictions and build output
  transcripts <- list()
  for (j in 1:q) {
    tx_name <- tx_names[j]
    scored <- .score_r2(Y[, j], final_preds[, j], method = r2_method)
    weights_df <- tibble::tibble(SNP = snp_names, Weight = unname(coef_mat[, j]))
    weights_df <- subset(weights_df, Weight != 0)

    transcripts[[tx_name]] <- create_transcript_model(
      transcript_id = tx_name,
      weights = weights_df,
      r2 = if (floor_r2) max(0, scored$R2) else scored$R2,
      pvalue = scored$P,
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


#' Elastic-net mixing of the glmnet base methods
#'
#' univariate_enet fits each transcript alone, the others all jointly.
#' @noRd
.stack_alpha <- c(multi_enet = 0.5, univariate_enet = 0.5, ridge = 0, lasso = 1)

#' Tune one base method by a quick 3-fold CV
#'
#' @param dz output of .stack_designs()
#' @return the lambda (for univariate_enet one per transcript, NA for one
#'   that is constant or could not be tuned), or list(K, eta) for spls. NA,
#'   with a warning, if the method could not be tuned.
#' @noRd
.tune_stack_base <- function(method, X, Y, seed, dz) {
  set.seed(seed)
  or_warn <- function(expr, what) tryCatch(expr, error = function(e) {
    warning("multivariate_stacking: tuning ", what, " failed (",
            conditionMessage(e), "); it will predict the training mean",
            call. = FALSE)
    NA_real_
  })
  # cv.glmnet(nfolds = 3) drew sample(rep(seq(3), length = N)). multi_enet,
  # ridge and lasso draw the same tuning folds, as does the first
  # univariate_enet transcript; the full-data design serves every fit.
  tune_lambda <- function(j = NULL) {
    y <- if (is.null(j)) Y else Y[, j]
    foldid <- sample(rep(seq(3), length = nrow(X)))
    if (all(y == y[1])) return(NA_real_)
    keep <- is.null(j) || j == 1
    .cv_glmnet(X, y, foldid, alpha = .stack_alpha[[method]],
               family = if (is.null(j)) "mgaussian" else "gaussian",
               standardize = !is.null(j),
               designs = list(full = dz(integer(0), NCOL(y)),
                              folds = lapply(1:3, function(i)
                                dz(which(foldid == i), NCOL(y), keep))),
               j = if (is.null(j)) 1L else j)$lambda.min
  }

  if (method == "univariate_enet") {
    vapply(seq_len(ncol(Y)), function(j) {
      or_warn(tune_lambda(j), paste(method, "for", colnames(Y)[j]))
    }, 0)
  } else if (method == "spls") {
    or_warn({
      # Coarser grid than multivariate_spls for speed
      opt <- .cv_spls(X, Y, fold = 3, K = seq_len(min(ncol(Y), 3)),
                      eta = c(0.1, 0.5, 0.9))
      .spls_warn(opt$unconverged)
      list(K = opt$K.opt, eta = opt$eta.opt)
    }, method)
  } else {
    or_warn(if (method %in% names(.stack_alpha)) tune_lambda()
            else stop("unknown base method"), method)
  }
}


#' Fit one tuned base method
#'
#' The stacking folds and the final weights both use this fit. A method that
#' was not tuned, or fails here, predicts the training mean, as does a
#' transcript that is constant in these rows.
#'
#' @param params output of .tune_stack_base()
#' @param drop rows of the full data that X and Y leave out, for dz
#' @return list(coef, intercept, notes); notes has any failure and the fit's
#'   warnings, which a forked worker would lose
#' @noRd
.fit_stack_base <- function(method, X, Y, params, dz, drop) {
  y <- .centre_cols(Y)
  coef <- matrix(0, ncol(X), ncol(Y))
  intercept <- y$mean
  notes <- character()

  # glmnet on compressed rows when dz allows; (p + 1) x responses, with the
  # intercept in the first row
  glmnet_coef <- function(y, family, lambda, standardize, j = 1L) {
    alpha <- .stack_alpha[[method]]
    d <- dz(drop, NCOL(y))
    fit <- if (is.null(d)) {
      glmnet::glmnet(X, y, family = family, alpha = alpha, lambda = lambda,
                     standardize = standardize)
    } else {
      .glmnet_compressed(d, j, family, alpha = alpha,
                         standardize = standardize, lambda = lambda)
    }
    B <- stats::coef(fit)
    if (is.list(B)) sapply(B, as.numeric) else as.matrix(B)
  }

  fit <- function() {
    if (method == "spls") {
      if (is.list(params)) {
        s <- .spls_fit(.spls_prep(X, Y), params$K, params$eta)
        .spls_warn(s$unconverged)
        coef <<- s$betahat
        intercept <<- s$intercept
      }
      return()
    }
    B <- rbind(intercept, coef)
    if (method == "univariate_enet") {
      for (j in which(!is.na(params) & !y$constant)) {
        B[, j] <- glmnet_coef(Y[, j], "gaussian", params[j], TRUE, j)
      }
    } else if (!is.na(params) && !all(y$constant)) {
      B <- glmnet_coef(Y, "mgaussian", params, FALSE)
    }
    coef <<- unname(B[-1, , drop = FALSE])
    intercept <<- B[1, ]
  }
  tryCatch(withCallingHandlers(fit(), warning = function(w) {
    notes <<- c(notes, paste(method, "warned:", conditionMessage(w)))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    notes <<- c(notes, paste0(method, " failed (", conditionMessage(e),
                              "), so the training mean was used"))
  })
  list(coef = coef, intercept = intercept, notes = notes)
}


#' Convex combination of the columns of Z closest to y
#'
#' Minimises |y - Z w|^2 over w >= 0, sum(w) = 1. Some minimiser is the
#' least-squares affine combination of affinely independent columns, so the
#' best nonnegative one over all column subsets is exact, with duplicated or
#' collinear columns too. Ties go to the smallest subset, then to the first,
#' so a repeated column gets no weight and is skipped. That leaves at most 63
#' subsets: of the 5 base methods, and the training mean for unknown ones.
#' @noRd
.simplex_weights <- function(Z, y) {
  cols <- which(!duplicated(Z, MARGIN = 2))
  subsets <- unlist(lapply(seq_along(cols), function(k)
    utils::combn(length(cols), k, function(i) cols[i], simplify = FALSE)),
    recursive = FALSE)
  best <- Inf
  for (s in subsets) {
    # sum(w) = 1 is built in: regress y - z_1 on the z_k - z_1
    b <- numeric()
    if (length(s) > 1) {
      qr_s <- qr(Z[, s[-1], drop = FALSE] - Z[, s[1]])
      if (qr_s$rank < length(s) - 1) next
      b <- qr.coef(qr_s, y - Z[, s[1]])
    }
    w <- c(1 - sum(b), b)
    if (any(w < 0)) next
    rss <- sum((y - Z[, s, drop = FALSE] %*% w)^2)
    # an exact fit leaves only rounding error, which must not decide ties
    size <- sum((abs(y) + abs(Z[, s, drop = FALSE]) %*% w)^2)
    if (rss <= 1e-28 * size) rss <- 0
    if (rss < best * (1 - 1e-12)) {
      best <- rss
      weights <- replace(numeric(ncol(Z)), s, w)
    }
  }
  weights
}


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
