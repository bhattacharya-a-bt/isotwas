#' Multivariate Graph-Regularized Regression
#'
#' Encourage similar SNP effects for transcripts connected in a graph.
#'
#' @param X matrix, design matrix of SNP dosages (n x p)
#' @param Y matrix, matrix of isoform expression across columns (n x q)
#' @param similarity_matrix matrix or NULL, symmetric nonnegative isoform
#'   similarities. NULL uses a zero Laplacian (no graph penalty).
#' @param lambda1 numeric or NULL, fixed elastic net penalty. If NULL, selected by CV.
#' @param lambda_graph numeric or NULL, graph penalty parameter. If NULL, selected by CV.
#' @param alpha numeric, elastic net mixing in [0, 1] (ridge to lasso).
#' @param nlambda int, number of lambda1 values to try in CV
#' @param nlambda_graph int, number of lambda_graph values to try in CV
#' @param lambda_graph_seq numeric vector or NULL, specific lambda_graph values to try.
#'   If NULL, auto-generated.
#' @param normalize_laplacian logical, use normalized Laplacian. Default FALSE.
#' @param nfolds int, number of CV folds
#' @param standardize logical, standardize X before fitting
#' @param verbose logical, print progress
#' @param seed int, random seed
#' @param par logical, use parallel processing. Default FALSE.
#' @param n.cores int or NULL, number of workers. Tuning uses one job per fold.
#'
#' @param r2_method character, "refit" (default) uses adjusted R-squared from
#'   lm(obs ~ pred); "oos" uses 1 - SS_res/SS_tot.
#' @param floor_r2 logical, clamp a negative R-squared to 0, as earlier
#'   versions did. Default FALSE.
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample.
#' @param cv_mode character, "plain" (default) scores held-out tuning predictions;
#'   "nested" retunes within each outer training set.
#'
#' @details
#' For centered \eqn{X} and \eqn{Y}, the weights \eqn{B} minimize
#' \deqn{\frac{1}{2n}\|Y-XB\|_F^2 + \lambda_1 \alpha \|B\|_1 +
#' \frac{\lambda_1 (1-\alpha)}{2} \|B\|_F^2 +
#' \frac{\lambda_g}{2} \mathrm{tr}(B^\top B L),}{
#' ||Y - X B||_F^2 / (2 n) + lambda1 alpha ||B||_1 +
#' lambda1 (1 - alpha) ||B||_F^2 / 2 + lambda_graph tr(B' B L) / 2,}
#' where the default Laplacian is \eqn{L = D - S} for similarity matrix
#' \eqn{S} and diagonal matrix \eqn{D} of its row sums.
#'
#' Derive similarities independently of the held-out outcomes. Each fold uses
#' its own training means, optional SNP scales and automatic elastic net
#' penalty scale.
#' For \code{alpha <= 1e-6}, the automatic path starts at 100 times the
#' mean curvature of varying SNPs. Supplied penalties stay absolute and
#' must be finite and nonnegative. Empty fits and predictions without
#' positive correlation receive a nominal P-value of one.
#'
#' @return An isotwas_model with \code{best_lambda1}, \code{best_lambda_graph},
#'   \code{laplacian} and final and CV convergence flags
#'   (\code{converged}, \code{cv_converged}).
#'
#' @export
multivariate_graph_reg <- function(X,
                                    Y,
                                    similarity_matrix = NULL,
                                    lambda1 = NULL,
                                    lambda_graph = NULL,
                                    alpha = 0.5,
                                    nlambda = 15,
                                    nlambda_graph = 5,
                                    lambda_graph_seq = NULL,
                                    normalize_laplacian = FALSE,
                                    nfolds = 5,
                                    standardize = FALSE,
                                    verbose = FALSE,
                                    seed = 123,
                                    par = FALSE,
                                    n.cores = NULL,
                                    r2_method = c("refit", "oos"),
                                    floor_r2 = FALSE,
                                    folds = NULL,
                                    cv_mode = c("plain", "nested")) {
  cv_mode <- match.arg(cv_mode)

  r2_method <- match.arg(r2_method)
  .cd_check(alpha, "alpha", upper = 1)
  .cd_check(nlambda, "nlambda", lower = 1)
  .cd_check(nlambda_graph, "nlambda_graph", lower = 1)
  if (!is.null(lambda1)) .cd_check(lambda1, "lambda1")
  if (!is.null(lambda_graph)) .cd_check(lambda_graph, "lambda_graph")
  if (!is.null(lambda_graph_seq)) {
    .cd_check(lambda_graph_seq, "lambda_graph_seq", path = TRUE)
  }

  restore <- .rng_restorer(X, Y, similarity_matrix, folds, seed)
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  input <- .cd_inputs(X, Y)
  X <- input$X
  Y <- input$Y
  q <- ncol(Y)

  # Compute Laplacian from similarity matrix
  if (is.null(similarity_matrix)) {
    L <- matrix(0, q, q)
    if (verbose) cat("No similarity matrix provided - no graph penalty\n")
  } else {
    # Validate similarity matrix
    if (!is.matrix(similarity_matrix)) {
      similarity_matrix <- as.matrix(similarity_matrix)
    }
    if (nrow(similarity_matrix) != q || ncol(similarity_matrix) != q) {
      stop("similarity_matrix must be q x q where q = number of isoforms (", q, ")")
    }
    if (!all(is.finite(similarity_matrix))) {
      stop("similarity_matrix must not contain missing or infinite values")
    }
    if (!isSymmetric(similarity_matrix, tol = 1e-8)) {
      warning("similarity_matrix is not symmetric - symmetrizing")
      similarity_matrix <- (similarity_matrix + t(similarity_matrix)) / 2
    }
    if (any(similarity_matrix < 0)) {
      warning("similarity_matrix contains negative values - taking absolute value")
      similarity_matrix <- abs(similarity_matrix)
    }

    # Compute Laplacian: L = D - S
    L <- .compute_laplacian(similarity_matrix, normalize = normalize_laplacian)
    if (verbose) cat("Computed Laplacian from similarity matrix\n")
  }

  # Given penalties are used as they are. Otherwise every training set anchors
  # the lambda1 path at the smallest value giving all zeros on it, so the
  # folds share relative positions. That value grows as 1 / alpha: a ridge
  # (alpha = 0) has none, and near it the whole path would shrink every weight
  # to nothing, or overflow. Those start at 100 times the mean curvature.
  lambda1_path <- function(cd) {
    if (!is.null(lambda1)) return(lambda1)
    anchor <- if (alpha > 1e-6) {
      .cd_slack * max(abs(crossprod(cd$X, cd$Y))) / nrow(cd$X) / alpha
    } else {
      100 * sum(cd$d) / max(1, sum(cd$d > 0))
    }
    anchor * exp(seq(0, log(0.01), length.out = nlambda))
  }
  graph_seq <- if (!is.null(lambda_graph)) lambda_graph else lambda_graph_seq
  if (is.null(graph_seq)) {
    # Scale based on Laplacian eigenvalues. Without a similarity matrix the
    # path has no effect, but keeps its length, and so the shape of cv_results.
    max_eig <- if (is.null(similarity_matrix)) 1 else {
      max(eigen(L, symmetric = TRUE, only.values = TRUE)$values)
    }
    graph_seq <- if (max_eig > 0) {
      c(0, 10^seq(-2, 1, length.out = nlambda_graph - 1) * max_eig)
    } else 0
  }
  pars <- function(l1, lg) cbind(alpha * l1, (1 - alpha) * l1, lg)

  train <- .cd_folds(nrow(X), nfolds, folds)
  cd <- .cd_train(X, Y, standardize = standardize)
  lambda1_seq <- lambda1_path(cd)
  cv_converged <- TRUE
  tune <- is.null(lambda1) || is.null(lambda_graph)
  if (!tune) {
    best_lambda1 <- lambda1
    best_lambda_graph <- lambda_graph
    fold_lambda1 <- rep(lambda1, length(train))
    if (verbose) cat(sprintf("Using provided lambda1=%.4f, lambda_graph=%.4f\n",
                             best_lambda1, best_lambda_graph))
  } else {
    if (verbose) cat("Running cross-validation for parameter selection...\n")
    # One job per fold: its lambda_graph values share the training set's
    # cross-products, each with a warm-started path over lambda1. Without a
    # similarity matrix they all give the same fits: one is run, and
    # cv_results repeats it.
    graph_fits <- if (is.null(similarity_matrix)) graph_seq[1] else graph_seq
    tuned <- .cd_over_folds(length(train), function(k) {
      cd <- .cd_train(X, Y, train[[k]], standardize)
      l1 <- lambda1_path(cd)
      fits <- lapply(graph_fits,function(lg) {
        .cd_path(cd, pars(l1, lg), L, X = X[-train[[k]], , drop = FALSE],
                 Y = Y[-train[[k]], , drop = FALSE], max_iter = 200)
      })
      list(mse = vapply(fits, function(f) rowMeans(f$mse), numeric(length(l1))),
           converged = all(vapply(fits, `[[`, NA, "converged")), lambda1 = l1)
    }, par, n.cores, seed, verbose)
    # lambda1 by lambda_graph
    cv_results <- matrix(Reduce(`+`, lapply(tuned, `[[`, "mse")) / length(train),
                         length(lambda1_seq), length(graph_seq))
    cv_converged <- all(vapply(tuned, `[[`, NA, "converged"))
    best <- which(cv_results == min(cv_results), arr.ind = TRUE)[1, ]
    best_lambda1 <- lambda1_seq[best[1]]
    best_lambda_graph <- graph_seq[best[2]]
    fold_lambda1 <- vapply(tuned, function(f) f$lambda1[best[1]], 0)
    if (verbose) cat(sprintf("Best lambda1: %.6f, Best lambda_graph: %.6f\n",
                             best_lambda1, best_lambda_graph))
  }

  if (verbose) cat("Fitting final model...\n")
  final <- .cd_solve(cd, pars(best_lambda1, best_lambda_graph), L,
                     max_iter = 1000, tol = 1e-5)

  nested <- .cv_nested(cv_mode)
  if (nested) {
    # lambda1 and lambda_graph chosen on each fold's training samples (see
    # nested_cv.R)
    refit <- function(X_tr, Y_tr, foldid, s) {
      multivariate_graph_reg(X_tr, Y_tr, similarity_matrix = similarity_matrix,
                             lambda1 = lambda1, lambda_graph = lambda_graph,
                             alpha = alpha, nlambda = nlambda,
                             nlambda_graph = nlambda_graph,
                             lambda_graph_seq = lambda_graph_seq,
                             normalize_laplacian = normalize_laplacian,
                             standardize = standardize, seed = s,
                             r2_method = r2_method, folds = foldid, cv_mode = "plain")$coef
    }
    pred <- .nested_cv_pred(X, Y, train, refit, seed,
                            par = par, n.cores = n.cores)
  } else {
    cv <- .cd_cv_pred(X, Y, train, standardize,
                      lapply(fold_lambda1, pars, lg = best_lambda_graph),
                      L, par, n.cores, seed)
    pred <- cv$pred
    cv_converged <- cv_converged && cv$converged
  }

  result <- .cd_model("graph_reg", X, Y, final$B / cd$x_sd, pred, r2_method,
                      floor_r2, nested, final$converged, cv_converged)
  result$best_lambda1 <- best_lambda1
  result$best_lambda_graph <- best_lambda_graph
  result$alpha <- alpha
  result$laplacian <- L
  result$similarity_matrix <- similarity_matrix
  if (tune) {
    result$cv_results <- cv_results
    result$lambda1_seq <- lambda1_seq
    result$lambda_graph_seq <- graph_seq
  }
  result
}


#' Compute graph Laplacian from similarity matrix
#'
#' @param S matrix, isoform similarities (symmetric, non-negative)
#' @param normalize logical, compute normalized Laplacian
#' @return Laplacian matrix
#' @keywords internal
.compute_laplacian <- function(S, normalize = FALSE) {
  # Degrees
  d <- rowSums(S)

  if (normalize) {
    # Normalized Laplacian: L = I - D^{-1/2} S D^{-1/2}, with a zero row for a
    # node of degree zero
    d_inv_sqrt <- ifelse(d > 0, 1 / sqrt(d), 0)
    diag(as.numeric(d > 0), nrow(S)) - S * outer(d_inv_sqrt, d_inv_sqrt)
  } else {
    # Unnormalized Laplacian: L = D - S
    diag(d, nrow(S)) - S
  }
}


#' Fit graph-regularized elastic net using coordinate descent
#'
#' Minimize \eqn{\|Y-XB\|_F^2/(2n) + \lambda_1 \alpha \|B\|_1 +
#' \lambda_1 (1-\alpha) \|B\|_F^2/2 + \lambda_g \mathrm{tr}(B'BL)/2}.
#'
#' Compiled; see .fit_graph_reg_r for the R reference it reproduces.
#'
#' @keywords internal
.fit_graph_reg <- function(X, Y, L, lambda1, lambda_graph, alpha,
                           B_init = NULL, max_iter = 500, tol = 1e-4) {
  .cd_solve(.cd_data(X, Y),
            c(lambda1 * alpha, lambda1 * (1 - alpha), lambda_graph), L,
            B0 = B_init, max_iter = max_iter, tol = tol)$B
}

#' Graph-regularised elastic net by coordinate descent: R reference
#'
#' Kept to test the compiled solver against.
#' @keywords internal
#' @noRd
.fit_graph_reg_r <- function(X, Y, L, lambda1, lambda_graph, alpha,
                             B_init = NULL, max_iter = 500, tol = 1e-4) {
  .cd_reference(X, Y, B_init, function(g, d, b) {
    for (cycle in 1:20) {  # ROW_CYCLES in src/rowcd.c
      old <- b
      for (k in seq_along(b)) {
        off <- sum(L[k, -k] * b[-k])
        b[k] <- .soft(g[k] - lambda_graph * off, lambda1 * alpha) /
          (d + lambda1 * (1 - alpha) + lambda_graph * L[k, k])
      }
      if (max(abs(b - old)) < tol / 10) break
    }
    b
  }, max_iter, tol)
}


#' Create similarity matrix from shared exons
#'
#' Helper function to create an isoform similarity matrix based on shared exons.
#' Jaccard similarity divides the size of the intersection by the size of the union.
#'
#' @param exon_list named list, each element is a character vector of exon IDs
#'   for that isoform. Names should match isoform/transcript IDs.
#' @param method character, similarity method: "jaccard" (default), "overlap", or "count"
#'
#' @return symmetric similarity matrix
#'
#' @details
#' Methods:
#' \itemize{
#'   \item "jaccard": Jaccard index = |shared| / |union|
#'   \item "overlap": Overlap coefficient = |shared| / min(|A|, |B|)
#'   \item "count": Raw count of shared exons
#' }
#'
#' @note Similarity here is over exon IDENTIFIERS, so two isoforms score as
#'   dissimilar whenever they share sequence through exons that carry different
#'   IDs -- which is what happens at an alternative 5' or 3' end, where the
#'   exons overlap heavily but are not the same exon. For a measure based on
#'   shared exonic base pairs, use \code{\link{similarity_from_gtf}}.
#'
#' @seealso \code{\link{similarity_from_gtf}}
#'
#' @export
create_similarity_from_exons <- function(exon_list, method = c("jaccard", "overlap", "count")) {
  method <- match.arg(method)

  n <- length(exon_list)
  tx_names <- names(exon_list)
  if (is.null(tx_names)) {
    tx_names <- paste0("Transcript", 1:n)
  }

  S <- matrix(0, n, n)
  rownames(S) <- colnames(S) <- tx_names

  for (i in 1:n) {
    for (j in i:n) {
      exons_i <- exon_list[[i]]
      exons_j <- exon_list[[j]]

      shared <- length(intersect(exons_i, exons_j))

      sim <- switch(method,
        jaccard = shared / length(union(exons_i, exons_j)),
        overlap = shared / min(length(exons_i), length(exons_j)),
        count = shared
      )

      S[i, j] <- sim
      S[j, i] <- sim
    }
  }

  return(S)
}
