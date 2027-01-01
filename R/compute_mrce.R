#' Multivariate regression with covariance estimate
#'
#' Fit multivariate lasso with a fixed or training-specific response precision.
#'
#' @param X matrix, design matrix of SNP dosages
#' @param Y matrix, matrix of G isoform expression across columns
#' @param lambda vector, lambda penalty vector for LASSO to tune on
#' @param Omega matrix, fixed precision. Supply exactly one of \code{Omega}
#'   and \code{omega_provider}.
#' @param omega_provider function or NULL, returns a precision matrix for a
#'   vector of training row indices in the original sample order.
#' @param nfolds int, number of CV folds
#' @param tol.in numeric, tolerance for objective difference
#' @param maxit.in int, maximum number of iteractions
#' @param verbose logical
#' @param seed int, random seed
#' @param nlambda int, number of lambda value for parameter selection
#' @param parallel logical, whether to parallelize CV folds
#' @param n.cores int, number of cores for parallelization
#' @param r2_method character, "refit" (default) uses adjusted R-squared from
#'   lm(obs ~ pred); "oos" adjusts 1 - SS_res/SS_tot for one predictor. Mean
#'   score selects lambda.
#' @param floor_r2 logical, clamp a negative R-squared to 0, as earlier
#'   versions did. Default FALSE.
#' @param fold_cache list or NULL, internal fold indices, which must match the
#'   folds of this call. Leave NULL.
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample.
#'
#' @param cv_mode character, "plain" (default) scores held-out tuning
#'   predictions; "nested" retunes within each outer training set.
#'
#' @details
#' Supply a provider if precision is estimated from the training data.
#' Each precision matrix must be symmetric and positive definite on the
#' responses that vary in its training set. If positive definiteness fails
#' in a fold or the full fit, that candidate has no usable penalty:
#' \code{best_lambda} is NA and its weights are zero.
#' Automatic paths compare common fractions of each training set's maximum
#' penalty. Supplied penalties stay absolute. Nested scoring retunes within
#' each outer training set. Final weights use all samples.
#'
#' Training sets are fitted one at a time. Each needs a dense SNP
#' cross-product of about \eqn{8p^2} bytes for \eqn{p} varying SNPs, reused
#' across penalties and released before the next one. The cross-product of all
#' samples is computed last. Parallel fits hold up to one per worker.
#'
#' The caller's random number state is restored on exit.
#'
#' @return an isotwas_model, with the lambda path in \code{lambda}, the chosen
#'   value in \code{best_lambda}, and in \code{cv_r2} the cross-validated
#'   R-squared of each transcript (rows) at each lambda (columns), whose column
#'   means chose it. In nested mode the transcript scores use outer predictions.
#'
#' @export
compute_mrce = function(X,
                        Y,
                        lambda = NULL,
                        nlambda = 20,
                        Omega,
                        nfolds = 5,
                        tol.in,
                        maxit.in,
                        verbose,
                        seed,
                        parallel = FALSE,
                        n.cores = NULL,
                        r2_method = c("refit", "oos"),
                        floor_r2 = FALSE,
                        fold_cache = NULL,
                        folds = NULL,
                        cv_mode = c("plain", "nested"),
                        omega_provider = NULL){

  if (!missing(Omega)) force(Omega)
  restore <- .rng_restorer(X, Y, folds, lambda, seed)
  on.exit(restore(), add = TRUE)
  r2_method = match.arg(r2_method)
  nested = .cv_nested(match.arg(cv_mode))
  # omega_provider(rows) returns the precision matrix for a fit to those rows
  # of Y. A supplied Omega is used for every fit.
  has_omega = !missing(Omega) && !is.null(Omega)
  if (has_omega == !is.null(omega_provider)) {
    stop("supply exactly one of Omega and omega_provider")
  }
  if (has_omega) omega_provider = function(rows) Omega
  if (is.null(colnames(Y))) colnames(Y) = paste0("Transcript_", seq_len(ncol(Y)))

  if (nrow(X) != nrow(Y)) stop("X and Y must have the same number of rows")
  set.seed(seed)
  # A provider may use random numbers, so it must start from the state that
  # drawing the folds leaves, even when the drawn folds are not used
  if (is.null(folds) || !has_omega) {
    drawn = caret::createFolds(seq_len(nrow(Y)), k = nfolds, returnTrain = TRUE)
    if (is.null(folds)) folds = drawn
  }
  folds = .as_folds(folds, nrow(Y))
  train.folds = folds$train
  if (is.null(fold_cache)) {
    fold_cache = .mrce_fold_cache(X, Y, nfolds, seed, folds)
  } else if (!identical(train.folds, fold_cache$train.folds)) {
    stop("fold_cache was built with different folds")
  }

  fit = function(X, Y, omega, cache, ...) {
    .mrce_fit(X, Y, omega, cache, lambda = lambda, nlambda = nlambda,
              tol.in = tol.in, maxit.in = maxit.in, r2_method = r2_method,
              floor_r2 = floor_r2, ...)
  }
  result = fit(X, Y, omega_provider, fold_cache, verbose = verbose, seed = seed,
               n.cores = if (parallel && !is.null(n.cores)) n.cores else 1)

  if (nested) {
    # lambda chosen on each fold's training samples (see nested_cv.R)
    refit = function(X_tr, Y_tr, foldid, s, rows) {
      fit(X_tr, Y_tr, function(r) omega_provider(rows[r]),
          .mrce_fold_cache(X_tr, Y_tr, nfolds, s, foldid))$coef
    }
    result = .nest_cv(result, X, Y, train.folds, refit, seed,
                      r2_method = r2_method, floor_r2 = floor_r2,
                      par = parallel, n.cores = n.cores)
  }

  .drop_null_fits(result, Y)
}

#' Best MRCE fit per transcript over a path of Omegas
#'
#' Each Omega is estimated from the training rows of the fit that uses it.
#' Under nesting, each outer training set chooses lambda and each transcript's
#' Omega together.
#'
#' @param omega_path function(rows) from .omega_paths()
#' @param n_omega number of precision matrices omega_path() returns
#' @param folds NULL or an isotwas_folds object
#' @param empty_r2 score of a model without weights (see get_best_isotwas())
#' @param ... lambda, nlambda, tol.in and maxit.in for .mrce_fits()
#' @noRd
.mrce_select <- function(X, Y, omega_path, n_omega, nfolds, folds, seed,
                         empty_r2, nested, r2_method, floor_r2, par, n.cores,
                         ...) {

  if (is.null(folds)) folds <- .isotwas_folds(nrow(Y), nfolds, seed)
  fit_omegas <- function(Xs, Ys, rows, folds_s, seed_s, cores = 1) {
    cache <- .mrce_fold_cache(Xs, Ys, nfolds, seed_s, folds_s)
    # Estimate every path before any fork, so that nested refits share it
    for (tr in cache$train.folds) omega_path(rows[tr])
    omega_path(rows)
    fits <- .mrce_fits(Xs, Ys,
                       function(tr) omega_path(rows[tr])[seq_len(n_omega)],
                       cache, r2_method = r2_method, floor_r2 = floor_r2,
                       n.cores = cores, seed = seed_s, ...)
    # A fit without signal still has weights and scores 0, which would beat
    # a usable candidate with a negative adjusted R2
    lapply(fits, .drop_null_fits, Ys)
  }

  fits <- fit_omegas(X, Y, seq_len(nrow(Y)), folds, seed,
                     if (par && !is.null(n.cores)) n.cores else 1)
  if (!nested) {
    return(get_best(fits, G = ncol(Y), empty_r2 = empty_r2))
  }

  # The same choice on an outer training set: a fit without weights or a
  # finite R2 is no candidate, and a transcript without candidates gets none
  refit <- function(X_tr, Y_tr, foldid, s, rows) {
    fits <- fit_omegas(X_tr, Y_tr, rows, foldid, s)
    B <- matrix(0, ncol(X_tr), ncol(Y_tr))
    for (j in seq_len(ncol(Y_tr))) {
      best <- which.max(vapply(fits, function(f) {
        .eligible_r2(f$summary$r2[j], f$transcripts[[j]]$weights)
      }, numeric(1)))
      if (length(best) > 0) B[, j] <- fits[[best]]$coef[, j]
    }
    B
  }
  # The chosen fit is judged again, on the nested predictions
  best <- get_best(fits, G = ncol(Y), empty_r2 = empty_r2)
  best <- .nest_cv(best, X, Y, folds$train, refit, seed, r2_method = r2_method,
                   floor_r2 = floor_r2, par = par, n.cores = n.cores)
  best <- .drop_null_fits(best, Y)
  best$best_methods$r2 <- best$summary$r2
  best
}

#' lapply over folds, forking when n.cores > 1
#' @noRd
.mrce_lapply <- function(x, f, n.cores, seed) {
  if (n.cores <= 1) return(lapply(x, f))
  res <- .mclapply_seeded(x, f, mc.cores = min(n.cores, length(x)), seed = seed)
  # a failed worker returns a try-error, a dead one NULL
  failed <- which(!vapply(res, is.list, logical(1)))
  if (length(failed) > 0) stop("an MRCE worker failed: ", res[[failed[1]]])
  res
}

#' .mrce_fits() for a single candidate
#'
#' @param omega function(rows) giving the precision matrix for those rows
#' @return an isotwas_model
#' @noRd
.mrce_fit <- function(X, Y, omega, cache, ...) {
  .mrce_fits(X, Y, function(rows) list(omega(rows)), cache, ...)[[1]]
}

#' Choose lambda by cross-validation and fit MRCE to all rows, per candidate
#'
#' All candidates are fitted to one training set before the next, so that they
#' share its moments and each process holds one SNP cross-product at a time.
#'
#' @param omegas function(rows) giving the list of the candidates' precision
#'   matrices for those rows
#' @param cache from .mrce_fold_cache() on X and Y
#' @param lambda penalties used as given in every fit. NULL gives each fit
#'   its own path, at fixed fractions of the smallest penalty with no weights,
#'   so that a path position means the same whatever the fit's Omega.
#' @param n.cores,seed folds run in up to n.cores processes
#' @return for each candidate, the isotwas_model compute_mrce() describes,
#'   before nesting and .drop_null_fits(). Without a lambda whose predictions,
#'   and final weights, are finite, best_lambda is NA and the model has no
#'   weights. The same holds if any training set's precision matrix is not
#'   positive definite.
#' @noRd
.mrce_fits <- function(X, Y, omegas, cache, lambda = NULL, nlambda, tol.in,
                       maxit.in, r2_method, floor_r2, verbose = FALSE,
                       n.cores = 1, seed = NULL) {
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Y)
  n_folds <- length(cache$train.folds)
  # NULL if Omega is not positive definite. Other errors stop the fit.
  problem <- function(m, Omega) {
    tryCatch(.mrce_problem(m, Omega), mrce_not_pd = function(e) NULL)
  }
  lambda_path <- function(prob) {
    if (!is.null(lambda)) return(lambda)
    if (is.null(prob)) return(rep(NA_real_, nlambda))
    max(0, abs(prob$xtyom)) / prob$n * 10^seq(0, -4, length.out = nlambda)
  }

  # Held-out predictions along the path, warm-starting each lambda. A constant
  # transcript, or one without weights, is predicted by its training mean.
  predict_path <- function(prob, X.test, means) {
    path <- lambda_path(prob)
    preds <- array(means, c(dim(means), length(path)))
    if (is.null(prob)) {
      preds[] <- NA
      return(preds)
    }
    B <- NULL
    for (l in seq_along(path)) {
      fit <- .mrce_solve(prob, path[l], tol.in, maxit.in, B)
      B <- fit$Bhat
      if (!all(is.finite(B))) {
        preds[, , l] <- NA
        B <- NULL
        next
      }
      # The fit is on centred data, so its intercept goes back in
      nz <- which(rowSums(B != 0) > 0)
      preds[, prob$txs, l] <- X.test[, nz, drop = FALSE] %*%
        B[nz, , drop = FALSE] + rep(fit$muhat, each = nrow(means))
    }
    preds
  }
  # Returns no closure, which would keep the fold's moments alive
  run_fold <- function(k) {
    if (verbose) cat("Fold", k, "of", n_folds, "\n")
    train_idx <- cache$train.folds[[k]]
    test_idx <- setdiff(seq_len(n), train_idx)
    m <- .mrce_moments(X[train_idx, , drop = FALSE], Y[train_idx, , drop = FALSE])
    X.test <- X[test_idx, m$snps, drop = FALSE]
    means <- matrix(m$my, length(test_idx), q, byrow = TRUE)
    preds <- lapply(omegas(train_idx), function(Omega) {
      predict_path(problem(m, Omega), X.test, means)
    })
    list(test_idx = test_idx, means = means, preds = preds)
  }
  folds <- .mrce_lapply(seq_len(n_folds), run_fold, n.cores, seed)
  means <- matrix(NA_real_, n, q)
  for (f in folds) means[f$test_idx, ] <- f$means

  full <- .mrce_moments(X, Y)
  full_omegas <- omegas(seq_len(n))
  snp_names <- colnames(X)
  if (is.null(snp_names)) snp_names <- paste0("SNP", seq_len(p))
  score <- function(j, pred, pvalue = FALSE) {
    if (!(j %in% full$txs)) return(list(R2 = 0, P = 1))
    s <- .score_r2(Y[, j], pred, method = r2_method, pvalue = pvalue)
    if (floor_r2) s$R2 <- max(0, s$R2)
    s
  }

  # Score candidate k's predictions, then fit it to all rows from a cold start
  fit_full <- function(k) {
    prob <- problem(full, full_omegas[[k]])
    path <- lambda_path(prob)
    preds <- array(NA_real_, c(n, q, length(path)))
    for (f in folds) preds[f$test_idx, , ] <- f$preds[[k]]

    cv_r2 <- matrix(NA_real_, q, length(path))
    for (l in seq_along(path)) {
      if (!all(is.finite(preds[, , l]))) next
      for (j in seq_len(q)) cv_r2[j, l] <- score(j, preds[, j, l])$R2
    }
    mean_r2 <- colMeans(cv_r2)
    best <- which.max(replace(mean_r2, !is.finite(mean_r2), NA))[1]
    if (is.null(prob)) best <- NA_integer_

    coef <- matrix(0, p, q, dimnames = list(snp_names, colnames(Y)))
    if (!is.na(best)) {
      B <- .mrce_solve(prob, path[best], tol.in, maxit.in)$Bhat
      if (all(is.finite(B))) coef[prob$snps, prob$txs] <- B else best <- NA_integer_
    }

    transcripts <- list()
    for (j in seq_len(q)) {
      tx <- colnames(Y)[j]
      pred <- if (is.na(best)) means[, j] else preds[, j, best]
      weights <- tibble::tibble(SNP = snp_names, Weight = unname(coef[, j]))
      transcripts[[tx]] <- create_transcript_model(
        transcript_id = tx,
        weights = weights[weights$Weight != 0, ],
        r2 = if (is.na(best)) 0 else cv_r2[j, best],
        pvalue = if (is.na(best)) 1 else score(j, pred, pvalue = TRUE)$P,
        predicted = pred
      )
    }
    result <- create_isotwas_model(method = "mrce_lasso",
                                   transcripts = transcripts,
                                   n_samples = n, n_snps = p)
    result$lambda <- path
    result$best_lambda <- path[best]
    result$cv_r2 <- cv_r2
    result$coef <- coef
    result$nested_cv <- FALSE
    result$cv_mode <- "plain"
    result
  }
  lapply(seq_along(full_omegas), fit_full)
}

#' Check the data of an MRCE fit and draw its folds
#'
#' Holds the training indices only. .mrce_fits() computes the moments of one
#' training set at a time. The caller's RNG state is kept.
#'
#' @return list(train.folds)
#' @noRd
.mrce_fold_cache <- function(X, Y, nfolds, seed, folds = NULL) {
  n <- nrow(X)
  folds <- if (is.null(folds)) .isotwas_folds(n, nfolds, seed)
           else .as_folds(folds, n)
  .mrce_check_data(X, Y)
  list(train.folds = folds$train)
}

#' Stop at missing or infinite values
#' @noRd
.mrce_check_data <- function(X, Y) {
  # .varying() silently leaves out a column with a missing value
  if (anyNA(Y)) stop("Y has missing values")
  if (anyNA(X)) stop("X has missing values")
  if (!all(is.finite(as.matrix(Y)))) stop("Y has infinite values")
  if (!all(is.finite(as.matrix(X)))) stop("X has infinite values")
}

#' Means and centred cross-products of the columns MRCE can fit
#'
#' @return list(n, snps, txs, mx, my, xtx, xty, yty). The means cover every
#'   column, the cross-products only the varying ones, indexed by snps and txs.
#' @noRd
.mrce_moments <- function(X, Y) {
  .mrce_check_data(X, Y)
  snps <- .varying(X)
  txs <- .varying(Y)
  mx <- colMeans(X)
  my <- colMeans(Y)
  Xc <- scale(X[, snps, drop = FALSE], center = mx[snps], scale = FALSE)
  Yc <- scale(Y[, txs, drop = FALSE], center = my[txs], scale = FALSE)
  list(n = nrow(X), snps = snps, txs = txs, mx = mx, my = my,
       xtx = crossprod(Xc), xty = crossprod(Xc, Yc), yty = crossprod(Yc))
}

#' Add an Omega to the moments of a set of rows
#'
#' A constant response has zero residuals once its coefficients are held at
#' zero, so its rows and columns of Omega drop out of the objective.
#' @noRd
.mrce_problem <- function(m, Omega) {
  m$Omega <- .mrce_precision(Omega, length(m$my), m$txs)
  m$xtyom <- m$xty %*% m$Omega
  m$tolmult <- sum(m$yty * m$Omega)
  m
}

#' Validate a q x q Omega and return its part for the responses txs
#'
#' The solvers assume a symmetric Omega. One that differs from its transpose
#' by roundoff, as solve() can return, is averaged with it.
#'
#' Without a positive definite Omega the objective can be unbounded, and the
#' solvers can return huge finite coefficients. That error has the class
#' mrce_not_pd, so that .mrce_fit() can reject the candidate.
#' @noRd
.mrce_precision <- function(Omega, q, txs = seq_len(q)) {
  Omega <- as.matrix(Omega)
  if (any(dim(Omega) != q)) {
    stop("Omega must have a row and a column per transcript")
  }
  if (!is.numeric(Omega)) stop("Omega must be numeric")
  if (!all(is.finite(Omega))) stop("Omega has missing or infinite values")
  storage.mode(Omega) <- "double"
  tOmega <- t(Omega)
  if (any(Omega != tOmega)) {
    # Judge each pair on its own transcripts' scale, which can differ widely
    d <- sqrt(abs(diag(Omega)))
    size <- pmax(outer(d, d), abs(Omega), abs(tOmega))
    if (any(abs(Omega - tOmega) > sqrt(.Machine$double.eps) * size)) {
      stop("Omega must be symmetric")
    }
    Omega <- Omega / 2 + tOmega / 2   # the sum could overflow
  }
  Omega <- Omega[txs, txs, drop = FALSE]
  if (length(txs) > 0 && !.is_pd(Omega)) {
    stop(errorCondition("Omega must be positive definite", class = "mrce_not_pd"))
  }
  Omega
}

#' Whether a finite symmetric matrix is numerically positive definite
#'
#' Judged at unit diagonal, so that the scales of the transcripts do not
#' matter. Roundoff can leave a singular matrix a tiny positive pivot.
#' @noRd
.is_pd <- function(A) {
  if (any(diag(A) <= 0)) return(FALSE)
  d <- sqrt(diag(A))
  R <- tryCatch(chol(A / d / rep(d, each = nrow(A))), error = function(e) NULL)
  !is.null(R) && min(diag(R))^2 > nrow(A) * .Machine$double.eps
}

#' Solve an MRCE problem at one penalty, for its varying columns
#' @noRd
.mrce_solve <- function(prob, lam2, tol.in, maxit.in, B0 = NULL) {
  .fixed_precomputed(xtx = prob$xtx, xtyom = prob$xtyom,
                     tolmult = prob$tolmult, n = prob$n,
                     p = length(prob$snps), q = length(prob$txs),
                     lam2 = lam2, Omega = prob$Omega, tol.in = tol.in,
                     maxit.in = maxit.in, silent = TRUE, B0 = B0,
                     mx = prob$mx[prob$snps], my = prob$my[prob$txs])
}
