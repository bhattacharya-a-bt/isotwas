#' Fit and compare transcript expression models
#'
#' Supply sample-matched genotype and expression matrices. The best
#' model for each transcript is chosen by cross-validated R-squared.
#' Plain CV is the default. Use nested CV to evaluate tuning on outer folds.
#'
#' @param X matrix or data frame, SNP dosages with samples in rows and SNPs in
#'   columns. Unnamed columns receive IDs SNP1, SNP2, and so on.
#' @param Y matrix or data frame, expression with samples in X order and
#'   transcripts in columns.
#' @param Y.rep matrix or data frame, replicate expression in Y column order.
#'   If both Y and Y.rep have transcript names, they must agree.
#' @param R int or NULL, number of replicates.
#' @param id vector, sample ID for each replicate, matching unique sample names
#'   or unambiguous row numbers in the training matrices.
#' @param omega_est character, passed to compute_omega() as its \code{method}:
#'   'replicates', 'residuals' or 'mean'
#' @param r2_scale character, how methods are scored for comparison:
#'   'coherent' (the default) or 'legacy'. See Details.
#' @param omega_nlambda int, number of omegas to generate
#' @param method character vector, method names to compare (see Details).
#' @param similarity_matrix matrix or NULL, isoform similarities for graph_reg.
#'   NULL skips this method.
#' @param predict_nlambda int, number of lambdas in MRCE
#' @param family character, glmnet family
#' @param scale logical, keep FALSE. Scaling by a full-sample precision matrix
#'   before cross-validation is rejected for multi_enet, joinet and univariate
#'   fits.
#' @param alpha numeric, elastic net mixing parameter
#' @param nfolds int, number of CV folds
#' @param verbose logical, print progress messages
#' @param par logical, uses mclapply to parallelize model fit
#' @param n.cores int, number of parallel cores
#' @param tx_names character vector or NULL, unique transcript names matching
#'   the columns of Y.
#' @param seed int, random seed
#' @param return_all logical, return R2 for all models?
#' @param tol.in numeric, tolerance for objective difference
#' @param maxit.in int, maximum number of iterations
#' @param joinet_nfolds_int int, folds for joinet's inner cross-validation.
#' @param sgl_nlambda int, lambda path length for multivariate_sgl
#' @param gene_exp numeric vector or NULL, total gene expression, one finite
#'   value per sample, for the transcript-to-gene model.
#' @param run_all logical, run all methods
#' @param shared_folds logical, use the same CV splits across methods (default
#'   TRUE). FALSE lets each method draw its own. Methods using the same seed
#'   and splitting rule can still draw identical folds.
#' @param folds list, int vector or NULL, training indices per fold (list) or
#'   one fold label (1 to K) per sample. Overrides nfolds and shared_folds.
#' @param univariate_methods character vector, candidates for each transcript:
#'   "enet", "blup", "susie" or a subset. Defaults to all three.
#' @param cv_mode character, "plain" (default) scores held-out tuning
#'   predictions; "nested" retunes within each outer training set.
#'
#' @importFrom glmnet glmnet
#' @importFrom glmnet cv.glmnet
#' @importFrom rlist list.append
#' @importFrom caret createFolds
#' @importFrom stats lm
#' @importFrom stats coef
#'
#' @details
#' \strong{Methods.} A single transcript uses only univariate methods.
#' For multiple transcripts, choose from:
#'   \itemize{
#'     \item "mrce_lasso": MRCE with lasso penalty
#'     \item "multi_enet": Multivariate elastic net
#'     \item "joinet": Joinet stacked elastic net
#'     \item "spls": Sparse partial least squares
#'     \item "sgl": Sparse group lasso
#'     \item "mtlasso": Multi-task lasso (L21 regularization)
#'     \item "stacking": Super learner stacking of multiple methods
#'     \item "graph_reg": Graph-regularized regression (requires similarity_matrix)
#'     \item "univariate": Best of the univariate methods named in
#'       \code{univariate_methods} (by default elastic net, BLUP and SuSiE)
#'   }
#' Create graph similarities with \code{\link{similarity_from_gtf}} or
#' \code{\link{create_similarity_from_exons}}.
#'
#' \strong{Scoring.} Plain CV reuses tuning predictions, which can give
#' optimistic scores. Nested CV requires Gaussian outcomes for univariate
#' elastic net. Both modes use the same supplied folds.
#' Under the default \code{r2_scale = 'coherent'}, every
#' method scores its cross-validated prediction the same way, by the adjusted
#' R-squared of \code{lm(obs ~ pred)} (\code{r2_method = 'refit'} in the
#' fitting functions). A prediction that is constant or not positively
#' correlated with expression scores 0 and its model is emptied. Selection
#' assigns -Inf to a model with no SNPs. A transcript for which every model
#' is empty is labelled NA.
#'
#' \strong{Scope of nested CV.} Each outer training set tunes the method
#' before predicting its holdout. Both modes fit final weights on all
#' samples. Changing modes can change scores, the winning method and
#' downstream transcript-to-gene weights. BLUP and SuSiE tune nothing
#' across folds; joinet already refits within external folds. These three
#' fitters record the mode in \code{cv_mode} but leave their own
#' \code{nested_cv} flag FALSE because they add no outer loop.
#'
#' MRCE estimates precision candidates within each training set. A candidate
#' needs nonnegligible weights and positive prediction correlation on that
#' training set's validation folds to compete for a transcript. Comparing
#' methods on their reported scores can still favor the winner. The
#' transcript-to-gene model uses plain CV in either mode. Transcripts
#' without eligible predictors receive zero gene weight. Successful methods
#' remain in the comparison even when all their scores are missing.
#'
#' With \code{r2_scale = 'legacy'}, mrce_lasso, sgl, mtlasso, stacking and graph_reg score the
#' out-of-sample R-squared 1 - SS_res/SS_tot (\code{r2_method = 'oos'}) and
#' clamp it at 0,
#' while the other methods are scored by \code{lm(obs ~ pred)} and can score
#' below 0. Legacy comparisons display zero for empty models. Only nonempty
#' models with finite scores can win, including those with negative scores.
#'
#' With \code{gene_exp}, the transcript-to-gene model regresses gene
#' expression on the selected models' cross-validated predictions with an
#' elastic net. Each alpha in 0, 0.25, 0.5, 0.75 and 1 gets a cross-validated
#' lambda path on the same folds. A lambda is a candidate if its held-out
#' predictions correlate positively with \code{gene_exp} and glmnet reports a
#' non-zero coefficient (\code{df > 0}) in its fit on all samples. The
#' candidate whose held-out predictions have the highest adjusted R-squared
#' of \code{lm(gene ~ pred)} gives the weights, and that R-squared is
#' reported. A prediction gets weight 0 if its standard deviation is at most
#' \code{getOption('isotwas.tx2gene_min_sd_ratio', 0.01)} times that of
#' \code{gene_exp} (glmnet standardises its predictors, so it would otherwise
#' get a weight of order one over its standard deviation), if it is
#' constant within the training samples of a fold, or if it is not finite
#' (with a warning). The floor assumes
#' \code{gene_exp} is on the scale of the predictions. Without a candidate,
#' the model is not fitted: its weights are 0 and its R-squared NA.
#'
#' joinet is the most expensive method at moderate transcript counts, and most
#' of that time is its inner cross-validation. Lowering
#' \code{joinet_nfolds_int} is the first way to make the method set cheaper.
#'
#' With shared folds (the default) or folds given in \code{folds}, the
#' glmnet-based methods (multi_enet,
#' joinet, stacking and the univariate elastic net) fit on compressed rows:
#' each training set's n rows are replaced by about p + q rows with the same
#' cross-products, built once per run and shared by the methods. The fits
#' agree with those on the original rows to rounding error. Compression
#' applies where it removes enough rows (p + q + 1 at most
#' \code{getOption('isotwas.glmnet_compress_ratio', 0.75)} times the training
#' set size), and never depends on timings, so a rerun gives identical
#' results. It gains most with an optimised BLAS such as OpenBLAS.
#' \code{options(isotwas.glmnet_compress = FALSE)} turns it off;
#' \code{options(isotwas.glmnet_compress = TRUE)} also turns it on with
#' \code{shared_folds = FALSE} and no \code{folds}, and when the methods are
#' called on their own.
#'
#' @return an isotwas_result. Its \code{comparison} table holds each method's
#'   cross-validated R-squared as the method reported it. Selection scores a
#'   model that selected no SNPs as described in Details, so a method can show
#'   the highest R-squared in \code{comparison} without being selected.
#'   \code{univariate_methods} lists the univariate fitters used.
#'   \code{cv_mode_requested} records the request. At the top level,
#'   \code{cv_mode} and \code{nested_cv} report the driver's scoring mode.
#'
#'
#' @export
compute_isotwas <- function(X,
                            Y,
                            gene_exp = NULL,
                            Y.rep,
                            R = NULL,
                            id,
                            omega_est = 'replicates',
                            r2_scale = c('coherent', 'legacy'),
                            omega_nlambda = 10,
                            method = c('mrce_lasso',
                                       'multi_enet',
                                       'joinet',
                                       'spls',
                                       'sgl',
                                       'mtlasso',
                                       'stacking',
                                       'graph_reg',
                                       'univariate'),
                            similarity_matrix = NULL,
                            predict_nlambda = 20,
                            family = 'gaussian',
                            scale = FALSE,
                            alpha = 0.5,
                            nfolds = 5,
                            verbose = TRUE,
                            par = FALSE,
                            n.cores = NULL,
                            tx_names = NULL,
                            seed = NULL,
                            run_all = TRUE,
                            return_all = FALSE,
                            tol.in = 1e-3,
                            maxit.in = 1e3,
                            joinet_nfolds_int = 10,
                            sgl_nlambda = 20,
                            shared_folds = TRUE,
                            folds = NULL,
                            univariate_methods = c('enet', 'blup', 'susie'),
                            cv_mode = c("plain", "nested")) {

  cv_mode <- match.arg(cv_mode)

  # Start timing
  start_time <- Sys.time()

  # ============================================================================
  # INPUT VALIDATION
  # ============================================================================

  # Check X
  if (!is.matrix(X) && !is.data.frame(X)) {
    stop("X must be a matrix or data.frame of SNP dosages")
  }
  X <- as.matrix(X)
  # Some methods (e.g. BLUP) drop the SNP column if X has no column names
  if (is.null(colnames(X))) colnames(X) <- paste0("SNP", seq_len(ncol(X)))

  # Check Y
  if (!is.matrix(Y) && !is.data.frame(Y)) {
    stop("Y must be a matrix or data.frame of isoform expression")
  }
  Y <- as.matrix(Y)

  # Check dimensions match
  if (nrow(X) != nrow(Y)) {
    stop("Dimension mismatch: X has ", nrow(X), " samples but Y has ", nrow(Y),
         " samples. These must match.")
  }

  # Check Y.rep
  if (missing(Y.rep) || is.null(Y.rep)) {
    stop("Y.rep is required. Provide isoform expression with replicates.")
  }
  Y.rep <- as.matrix(Y.rep)

  # Extract dimensions
  N <- nrow(Y)
  P <- ncol(X)
  G <- ncol(Y)

  # Check/compute R
  if (is.null(R)) {
    R <- nrow(Y.rep) / nrow(Y)
    if (R != floor(R)) {
      stop("Cannot determine R: nrow(Y.rep)=", nrow(Y.rep),
           " is not divisible by nrow(Y)=", nrow(Y),
           ". Please specify R explicitly.")
    }
  } else {
    if (nrow(Y.rep) != R * N) {
      stop("Dimension mismatch: Y.rep has ", nrow(Y.rep), " rows but expected ",
           R * N, " rows (R=", R, " x N=", N, ")")
    }
  }

  # Check id
  if (missing(id) || is.null(id)) {
    stop("id is required. Provide a vector mapping replicates to sample IDs.")
  }

  # Check nfolds
  if (nfolds < 2) {
    stop("nfolds must be at least 2 (got ", nfolds, ")")
  }
  if (nfolds > N) {
    warning("nfolds (", nfolds, ") > N (", N, "). Setting nfolds = N for leave-one-out CV.")
    nfolds <- N
  }

  # Check gene_exp before the models are fitted
  if (!is.null(gene_exp) &&
      (length(gene_exp) != N || !all(is.finite(gene_exp)))) {
    stop("gene_exp must have one finite value per sample (N=", N, ")")
  }

  # Inner refits always score plain to stop recursion.
  nested <- .cv_nested(cv_mode)

  # Check univariate_methods
  univariate_all <- c('enet', 'blup', 'susie')
  if (!is.character(univariate_methods) || length(univariate_methods) == 0 ||
      anyNA(univariate_methods) ||
      !all(univariate_methods %in% univariate_all)) {
    stop("univariate_methods must name one or more of: ",
         paste(univariate_all, collapse = ", "))
  }
  univariate_methods <- intersect(univariate_all, univariate_methods)

  r2_scale <- match.arg(r2_scale)
  legacy <- identical(r2_scale, 'legacy')
  floor_r2 <- legacy
  empty_r2 <- if (legacy) 0 else -Inf
  # Every method scores R2 as the adjusted R2 of lm(obs ~ pred), as calc.r2()
  # does; legacy scoring keeps the out-of-sample R2 of the five methods that
  # used it
  r2_method <- if (legacy) 'oos' else 'refit'

  restore <- .rng_restorer(id, similarity_matrix, folds, seed)
  on.exit(restore(), add = TRUE)

  # Set seed
  if (is.null(seed)) {
    seed <- as.integer(Sys.time()) %% 100000L
  }
  set.seed(seed)

  # One set of cross-validation folds for every method that takes them
  cv_folds <- NULL
  if (!is.null(folds)) {
    cv_folds <- .as_folds(folds, N)
  } else if (shared_folds) {
    cv_folds <- .isotwas_folds(N, nfolds, seed)
  }
  if (!is.null(cv_folds)) {
    nfolds <- cv_folds$nfolds
  }

  # The glmnet-based methods share compressed designs built for the same
  # data and rows within this run, and with shared folds they compress by
  # default, since each design then serves several methods (see
  # .glmnet_memo_start)
  .glmnet_memo_start(compress = !is.null(cv_folds))
  on.exit(.glmnet_memo_end(), add = TRUE)

  # Set transcript names
  if (is.null(tx_names)) {
    if (!is.null(colnames(Y))) {
      tx_names <- colnames(Y)
    } else {
      tx_names <- paste0("Transcript_", 1:G)
    }
  }
  # Methods label transcripts by column name or by tx_names, and scores are
  # joined by position, so the labels must be unique and agree
  if (length(tx_names) != G || anyNA(tx_names) || anyDuplicated(tx_names)) {
    stop("transcript names (tx_names, or the column names of Y) must be ",
         "unique and not missing, one per column of Y")
  }
  if (!is.null(colnames(Y)) &&
      !identical(as.character(tx_names), colnames(Y))) {
    stop("tx_names must match the column names of Y, in the same order")
  }
  # Names given to an unnamed Y here are not compared with those of Y.rep
  Y_names <- colnames(Y)
  if (is.null(Y_names)) colnames(Y) <- tx_names

  # ============================================================================
  # DATA SUMMARY
  # ============================================================================

  if (verbose) {
    message("\n", paste(rep("=", 60), collapse = ""))
    message("                    isoTWAS Model Training")
    message(paste(rep("=", 60), collapse = ""))
    message("\nData summary:")
    message("  Samples (N):           ", N)
    message("  SNPs (P):              ", format(P, big.mark = ","))
    message("  Transcripts (G):       ", G)
    message("  Replicates (R):        ", R)
    message("  CV folds:              ", nfolds)
    message("  Random seed:           ", seed)

    # Warnings for potential issues
    if (N < 50) {
      message("\n[!] Note: Small sample size (N=", N, "). Results may be unstable.")
    }
    if (P > 10 * N) {
      message("[!] Note: High-dimensional setting (P >> N). Regularization is important.")
    }
    if (G > 20) {
      message("[!] Note: Many transcripts (G=", G, "). This may take a while.")
    }
  }

  # ============================================================================
  # HANDLE SINGLE TRANSCRIPT CASE
  # ============================================================================

  if (G == 1) {
    if (verbose) {
      message("\n[!] Single transcript detected. Using univariate methods only.")
    }
    method <- c('univariate')
    run_all <- FALSE

    if (scale) {
      warning("scale = TRUE is ignored for a single transcript: ",
              "no isoform covariance is estimated when G = 1.")
      scale <- FALSE
    }
  }

  # ============================================================================
  # DETERMINE METHODS TO RUN
  # ============================================================================

  all_methods <- isotwas_methods()

  if (run_all) {
    method <- all_methods
  } else {
    # Validate method names
    invalid <- setdiff(method, all_methods)
    if (length(invalid) > 0) {
      stop("Unknown method(s): ", paste(invalid, collapse = ", "),
           "\nAvailable methods: ", paste(all_methods, collapse = ", "))
    }
  }

  # Handle graph_reg without similarity matrix
  if ('graph_reg' %in% method && is.null(similarity_matrix)) {
    method <- setdiff(method, 'graph_reg')
    if (verbose) {
      message("[!] Note: graph_reg removed (no similarity_matrix provided)")
    }
  }

  # Validate similarity matrix dimensions if provided
  if (!is.null(similarity_matrix)) {
    if (!is.matrix(similarity_matrix)) {
      stop("similarity_matrix must be a matrix")
    }
    if (nrow(similarity_matrix) != G || ncol(similarity_matrix) != G) {
      stop("similarity_matrix dimensions (", nrow(similarity_matrix), "x",
           ncol(similarity_matrix), ") must match number of transcripts (", G, "x", G, ")")
    }
  }

  n_methods <- length(method)

  # Nested scoring is only implemented for the gaussian univariate elastic
  # net; reject the combination rather than silently scoring it plain.
  if (nested && family != 'gaussian' && 'univariate' %in% method &&
      'enet' %in% univariate_methods) {
    stop("cv_mode = 'nested' with family = '", family, "' is not supported: ",
         "the univariate elastic net implements nested scoring only for ",
         "family = 'gaussian' (use cv_mode = 'plain' or family = 'gaussian')")
  }

  # Scaling Y by an Omega estimated from all samples would carry held-out
  # expression into every training fold.
  if (scale && any(c('multi_enet', 'joinet', 'univariate') %in% method)) {
    stop("scale = TRUE is not supported: it would scale Y by a precision ",
         "matrix estimated from all samples, held-out ones included, before ",
         "cross-validation. Use scale = FALSE.")
  }

  if (verbose) {
    message("\nMethods to run (", n_methods, "):")
    for (m in method) {
      message("  - ", m,
              if (m == 'univariate')
                paste0(" (", paste(univariate_methods, collapse = ", "), ")"))
    }
    message("")
  }

  if ('mrce_lasso' %in% method) {
    omega_est <- match.arg(omega_est, c('replicates', 'residuals', 'mean'))
  }

  # ============================================================================
  # INITIALIZE RESULTS
  # ============================================================================

  # Each method that completes adds its column below
  r2_mat <- data.frame(Transcript = tx_names)

  all_models <- list()
  method_counter <- 0
  failed_methods <- character(0)
  failed_messages <- character(0)

  # ============================================================================
  # RUN PREDICTION METHODS
  # ============================================================================

  if (verbose) {
    message(paste(rep("-", 60), collapse = ""))
    message("Step 1/2: Training prediction models")
    message(paste(rep("-", 60), collapse = ""))
  }

  # Helper function to run a method safely
  run_method <- function(method_name, method_func) {
    method_counter <<- method_counter + 1

    if (verbose) {
      message("\n[", method_counter, "/", n_methods, "] ", method_name)
    }

    method_start <- Sys.time()

    result <- tryCatch({
      method_func()
    }, error = function(e) {
      if (verbose) {
        message("      [ERROR] ", conditionMessage(e))
      }
      failed_methods <<- c(failed_methods, method_name)
      failed_messages <<- c(failed_messages, conditionMessage(e))
      return(NULL)
    })

    if (!is.null(result)) {
      method_time <- round(difftime(Sys.time(), method_start, units = "secs"), 1)
      mean_r2 <- mean(result$summary$r2, na.rm = TRUE)

      if (verbose) {
        message("      [OK] Complete (", method_time, "s) | Mean R2: ", sprintf("%.3f", mean_r2))
      }
    }

    return(result)
  }

  # --- SPLS ---
  if ('spls' %in% method) {
    spls_mod <- run_method("Sparse PLS (spls)", function() {
      multivariate_spls(X = X,
                        Y = Y,
                        nfolds = nfolds,
                        verbose = FALSE,
                        tx_names = tx_names,
                        par = par,
                        n.cores = n.cores,
                        seed = seed,
                        folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(spls_mod)) {
      all_models <- rlist::list.append(all_models, spls_mod)
      r2_mat[, 'spls'] <- spls_mod$summary$r2
    }
  }

  # --- MRCE LASSO ---
  if ('mrce_lasso' %in% method) {
    mrce_mod <- run_method("MRCE Lasso (mrce_lasso)", function() {
      # Only this method uses Omega, one path per training set. It is set up
      # here so that unusable replicates fail this method alone.
      omega_path <- .omega_paths(X, Y, Y.rep, id, omega_est, omega_nlambda,
                                 Y_names)
      .mrce_select(X, Y, omega_path, omega_nlambda,
                   nfolds = nfolds,
                   folds = cv_folds,
                   seed = seed,
                   empty_r2 = empty_r2,
                   nested = nested,
                   r2_method = r2_method,
                   floor_r2 = floor_r2,
                   par = par,
                   n.cores = n.cores,
                   nlambda = predict_nlambda,
                   tol.in = tol.in,
                   maxit.in = maxit.in)
    })
    if (!is.null(mrce_mod)) {
      all_models <- rlist::list.append(all_models, mrce_mod)
      r2_mat[, 'mrce_lasso'] <- mrce_mod$summary$r2
    }
  }

  # --- MULTIVARIATE ELASTIC NET ---
  if ('multi_enet' %in% method) {
    enet_mod <- run_method("Multivariate Elastic Net (multi_enet)", function() {
      multivariate_elasticnet(X = X,
                              Y = Y,
                              Omega = NULL,
                              alpha = alpha,
                              nfolds = nfolds,
                              verbose = FALSE,
                              par = par,
                              n.cores = n.cores,
                              tx_names = tx_names,
                              seed = seed,
                              folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(enet_mod)) {
      all_models <- rlist::list.append(all_models, enet_mod)
      r2_mat[, 'multi_enet'] <- enet_mod$summary$r2
    }
  }

  # --- JOINET ---
  if ('joinet' %in% method) {
    joinet_mod <- run_method("Joinet (joinet)", function() {
      multivariate_joinet(X = X,
                          Y = Y,
                          Omega = NULL,
                          alpha = alpha,
                          nfolds = nfolds,
                          verbose = FALSE,
                          par = par,
                          n.cores = n.cores,
                          tx_names = tx_names,
                          seed = seed,
                          nfolds.int = joinet_nfolds_int,
                          folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(joinet_mod)) {
      all_models <- rlist::list.append(all_models, joinet_mod)
      r2_mat[, 'joinet'] <- joinet_mod$summary$r2
    }
  }

  # --- SPARSE GROUP LASSO ---
  if ('sgl' %in% method) {
    sgl_mod <- run_method("Sparse Group Lasso (sgl)", function() {
      multivariate_sgl(X = X,
                       Y = Y,
                       alpha = alpha,
                       nlambda = sgl_nlambda,
                       nfolds = nfolds,
                       verbose = FALSE,
                       seed = seed,
                       par = par,
                       n.cores = n.cores,
                       r2_method = r2_method,
                       floor_r2 = floor_r2,
                       folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(sgl_mod)) {
      all_models <- rlist::list.append(all_models, sgl_mod)
      r2_mat[, 'sgl'] <- sgl_mod$summary$r2
    }
  }

  # --- MULTI-TASK LASSO ---
  if ('mtlasso' %in% method) {
    mtlasso_mod <- run_method("Multi-task Lasso (mtlasso)", function() {
      multivariate_mtlasso(X = X,
                           Y = Y,
                           regularization = "L21",
                           nfolds = nfolds,
                           verbose = FALSE,
                           seed = seed,
                           par = par,
                           n.cores = n.cores,
                           r2_method = r2_method,
                           floor_r2 = floor_r2,
                           folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(mtlasso_mod)) {
      all_models <- rlist::list.append(all_models, mtlasso_mod)
      r2_mat[, 'mtlasso'] <- mtlasso_mod$summary$r2
    }
  }

  # --- STACKING ---
  if ('stacking' %in% method) {
    stacking_mod <- run_method("Stacking (stacking)", function() {
      multivariate_stacking(X = X,
                            Y = Y,
                            nfolds_stack = nfolds,
                            verbose = FALSE,
                            seed = seed,
                            parallel = par,
                            n.cores = n.cores,
                            r2_method = r2_method,
                            floor_r2 = floor_r2,
                            folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(stacking_mod)) {
      all_models <- rlist::list.append(all_models, stacking_mod)
      r2_mat[, 'stacking'] <- stacking_mod$summary$r2
    }
  }

  # --- GRAPH-REGULARIZED ---
  if ('graph_reg' %in% method) {
    graph_mod <- run_method("Graph-regularized (graph_reg)", function() {
      multivariate_graph_reg(X = X,
                             Y = Y,
                             similarity_matrix = similarity_matrix,
                             alpha = alpha,
                             nfolds = nfolds,
                             verbose = FALSE,
                             seed = seed,
                             par = par,
                             n.cores = n.cores,
                             r2_method = r2_method,
                             floor_r2 = floor_r2,
                             folds = cv_folds, cv_mode = cv_mode)
    })
    if (!is.null(graph_mod)) {
      all_models <- rlist::list.append(all_models, graph_mod)
      r2_mat[, 'graph_reg'] <- graph_mod$summary$r2
    }
  }

  # --- UNIVARIATE ---
  if ('univariate' %in% method) {
    uni_mod <- run_method("Univariate ensemble (univariate)", function() {
      uni_fits <- list()
      if ('enet' %in% univariate_methods) {
        uni_fits$enet <- univariate_elasticnet(X = X,
                                               Y = Y,
                                               Omega = NULL,
                                               family = family,
                                               alpha = alpha,
                                               nfolds = nfolds,
                                               verbose = FALSE,
                                               par = par,
                                               n.cores = n.cores,
                                               tx_names = tx_names,
                                               seed = seed,
                                               folds = cv_folds, cv_mode = cv_mode)
      }
      if ('blup' %in% univariate_methods) {
        uni_fits$blup <- univariate_blup(X = X,
                                         Y = Y,
                                         Omega = NULL,
                                         nfolds = nfolds,
                                         verbose = FALSE,
                                         par = par,
                                         n.cores = n.cores,
                                         tx_names = tx_names,
                                         seed = seed,
                                         folds = cv_folds, cv_mode = cv_mode)
      }
      if ('susie' %in% univariate_methods) {
        uni_fits$susie <- univariate_susie(X = X,
                                           Y = Y,
                                           Omega = NULL,
                                           alpha = alpha,
                                           nfolds = nfolds,
                                           verbose = FALSE,
                                           par = par,
                                           n.cores = n.cores,
                                           tx_names = tx_names,
                                           seed = seed,
                                           folds = cv_folds, cv_mode = cv_mode)
      }

      get_best(unname(uni_fits), G = G, empty_r2 = empty_r2)
    })
    if (!is.null(uni_mod)) {
      all_models <- rlist::list.append(all_models, uni_mod)
      r2_mat[, 'univariate'] <- uni_mod$summary$r2
    }
  }

  # Check if any models succeeded
  if (length(all_models) == 0) {
    stop("All methods failed. Please check your data and parameters.\n",
         paste0("  ", failed_methods, ": ", failed_messages, collapse = "\n"))
  }

  # A method that ran keeps its column even if no transcript has a usable model
  r2_mat <- r2_mat[, c('Transcript', intersect(all_methods, colnames(r2_mat)))]

  # ============================================================================
  # SELECT BEST MODEL
  # ============================================================================

  if (verbose) {
    message("\n", paste(rep("-", 60), collapse = ""))
    message("Step 2/2: Selecting best model")
    message(paste(rep("-", 60), collapse = ""))
  }

  isotwas_mod <- get_best(all_models, G = G, empty_r2 = empty_r2)
  isotwas_mod$nested_cv <- nested
  isotwas_mod$cv_mode <- if (nested) "nested" else "plain"
  colnames(Y) <- tx_names

  # ============================================================================
  # GENE EXPRESSION PREDICTION (optional)
  # ============================================================================

  tx2gene_coef <- NULL

  if (!is.null(gene_exp)) {
    if (verbose) {
      message("\nFitting transcript-to-gene aggregation model...")
    }

    pred_mat <- get_prediction_matrix(isotwas_mod)
    # A transcript without SNPs cannot be predicted in new samples, although
    # its fold means vary, so it must not get a gene weight
    pred_mat[, isotwas_mod$summary$n_snps_selected == 0] <- 0

    if (is.null(cv_folds)) {
      set.seed(seed)
      test.folds <- caret::createFolds(1:nrow(Y),
                                       k = nfolds,
                                       returnTrain = FALSE,
                                       list = FALSE)
    } else {
      test.folds <- cv_folds$foldid
    }

    tx2gene_coef <- .fit_tx2gene(pred_mat, gene_exp, test.folds, tx_names)

    if (verbose) {
      if (is.na(tx2gene_coef$R2[1])) {
        message("  [!] Transcript-to-gene model not fitted: no prediction ",
                "passed the SD floor and correlated positively with gene ",
                "expression")
      } else {
        message("  [OK] Transcript-to-gene R2: ",
                sprintf("%.3f", tx2gene_coef$R2[1]))
      }
    }
  }

  # ============================================================================
  # BUILD RESULT
  # ============================================================================

  result <- create_isotwas_result(
    best_models = isotwas_mod,
    method_results = if (return_all) all_models else NULL,
    comparison_df = r2_mat,
    tx2gene = tx2gene_coef,
    failed_methods = data.frame(method = failed_methods,
                                message = failed_messages,
                                stringsAsFactors = FALSE),
    seed = seed
  )
  # Which fitters the univariate method chose among; a transcript's leaf label
  # alone cannot show that one was left out
  result$univariate_methods <- univariate_methods
  result$nested_cv <- nested
  result$cv_mode <- if (nested) "nested" else "plain"
  result$cv_mode_requested <- cv_mode

  # ============================================================================
  # FINAL SUMMARY
  # ============================================================================

  total_time <- round(difftime(Sys.time(), start_time, units = "secs"), 1)

  if (verbose) {
    message("\n", paste(rep("=", 60), collapse = ""))
    message("                         RESULTS")
    message(paste(rep("=", 60), collapse = ""))

    # Method comparison
    message("\nMethod comparison (mean R2 across transcripts):")
    method_means <- sapply(colnames(r2_mat)[-1], function(m) {
      mean(r2_mat[[m]], na.rm = TRUE)
    })
    method_means <- sort(method_means, decreasing = TRUE, na.last = TRUE)

    for (i in seq_along(method_means)) {
      marker <- if (i == 1 && !is.na(method_means[i])) " <-- BEST" else ""
      message("  ", sprintf("%-15s", names(method_means)[i]),
              sprintf("%.4f", method_means[i]), marker)
    }

    # Best model info
    best_method <- isotwas_mod$method
    best_r2 <- isotwas_mod$summary$r2
    best_mean_r2 <- mean(best_r2, na.rm = TRUE)

    if (all(is.na(best_r2))) {
      message("\n[!] Warning: No transcript has a usable model.")
    } else {
      message("\nBest model: ", best_method)
      message("  Mean R2:  ", sprintf("%.4f", best_mean_r2))
      message("  R2 range: [", sprintf("%.4f", min(best_r2, na.rm = TRUE)),
              ", ", sprintf("%.4f", max(best_r2, na.rm = TRUE)), "]")
    }

    # Per-transcript summary
    if (G <= 10) {
      message("\nPer-transcript R2 (best model):")
      for (i in 1:G) {
        message("  ", sprintf("%-20s", tx_names[i]),
                sprintf("%.4f", isotwas_mod$summary$r2[i]))
      }
    }

    # Warnings
    if (length(failed_methods) > 0) {
      message("\n[!] Warning: ", length(failed_methods), " method(s) failed: ",
              paste(failed_methods, collapse = ", "))
    }

    if (isTRUE(best_mean_r2 < 0.01)) {
      message("\n[!] Warning: Very low R2. The model may not be predictive.")
    }

    message("\nTotal time: ", total_time, " seconds")
    message(paste(rep("=", 60), collapse = ""), "\n")
  }

  return(result)
}


#' Fit the transcript-to-gene aggregation model
#'
#' Implements the transcript-to-gene model described in the Details of
#' \code{compute_isotwas}:
#' \itemize{
#'   \item A prediction enters the fit only if it is finite (otherwise with a
#'     warning), varies within the training samples of every fold, and has a
#'     standard deviation above \code{min_sd_ratio} times that of
#'     \code{gene_exp}. Any other prediction gets weight 0.
#'   \item Each alpha gets a cross-validated lambda path on \code{foldid}. A
#'     lambda is a candidate if its held-out predictions correlate positively
#'     with \code{gene_exp} and glmnet reports a non-zero coefficient
#'     (\code{df > 0}) in its fit on all samples.
#'   \item The candidate with the highest adjusted R2 of its held-out
#'     predictions gives the weights and the R2.
#' }
#'
#' @param pred_mat matrix, cross-validated predictions, one column per
#'   transcript
#' @param gene_exp numeric, gene expression
#' @param foldid integer, a fold label per sample
#' @param tx_names character, transcript names in the column order of pred_mat
#' @param alphas numeric, the elastic net mixing parameters to choose from
#' @param min_sd_ratio numeric, the smallest standard deviation a prediction
#'   may have, as a fraction of the standard deviation of \code{gene_exp}
#'
#' @return data.frame with columns Feature, Weight_tx2gene and R2. Without a
#'   candidate, every weight is 0 and R2 is NA.
#'
#' @noRd
.fit_tx2gene <- function(pred_mat, gene_exp, foldid, tx_names,
                         alphas = c(0, .25, .5, .75, 1),
                         min_sd_ratio = getOption("isotwas.tx2gene_min_sd_ratio",
                                                  1e-2)) {

  pred_mat <- as.matrix(pred_mat)
  n <- length(gene_exp)
  weights <- numeric(length(tx_names))
  no_fit <- data.frame(Feature = tx_names,
                       Weight_tx2gene = weights,
                       R2 = NA_real_)

  gene_sd <- stats::sd(gene_exp)
  if (n < 3 || !is.finite(gene_sd) || gene_sd == 0) {
    return(no_fit)
  }

  finite <- apply(pred_mat, 2, function(x) all(is.finite(x)))
  if (!all(finite)) {
    warning("Transcript-to-gene model: the cross-validated predictions of ",
            paste(tx_names[!finite], collapse = ", "),
            " have missing or infinite values; they get weight 0.")
  }
  # glmnet standardises each column, so a nearly constant one gets a weight of
  # order 1 / sd, and it stops (error 7777) when no column varies within a
  # fold's training samples.
  train <- lapply(unique(foldid), function(k) foldid != k)
  varies_in_folds <- apply(pred_mat, 2, function(x) {
    all(vapply(train, function(tr) any(x[tr] != x[tr][1]), logical(1)))
  })
  pred_sd <- apply(pred_mat, 2, stats::sd)
  keep <- finite & varies_in_folds & pred_sd > min_sd_ratio * gene_sd
  if (!any(keep)) {
    return(no_fit)
  }
  x <- pred_mat[, keep, drop = FALSE]
  # glmnet needs two columns; it leaves a constant one out of the fit
  if (ncol(x) == 1) {
    x <- cbind(x, 0)
  }

  fits <- lapply(alphas, function(a) {
    glmnet::cv.glmnet(x = x,
                      y = gene_exp,
                      foldid = foldid,
                      alpha = a,
                      keep = TRUE,
                      trace.it = FALSE)
  })
  # Adjusted R2 of lm(gene_exp ~ pred), from r. It ignores the sign of r, so
  # lambdas with r <= 0 are excluded, as are those with no non-zero weight.
  scores <- lapply(fits, function(f) {
    r <- suppressWarnings(as.vector(stats::cor(f$fit.preval, gene_exp)))
    r2 <- 1 - (1 - r^2) * (n - 1) / (n - 2)
    r2[is.na(r) | r <= 0 | f$glmnet.fit$df == 0] <- NA
    r2
  })
  best_by_alpha <- vapply(scores, function(s) max(c(-Inf, s), na.rm = TRUE),
                          numeric(1))
  if (all(best_by_alpha == -Inf)) {
    return(no_fit)
  }
  best_alpha <- which.max(best_by_alpha)
  best_lambda <- which.max(scores[[best_alpha]])
  fit <- fits[[best_alpha]]
  coefs <- as.numeric(stats::coef(fit, s = fit$lambda[best_lambda]))[-1]
  weights[keep] <- coefs[seq_len(sum(keep))]

  data.frame(Feature = tx_names,
             Weight_tx2gene = weights,
             R2 = scores[[best_alpha]][best_lambda])
}
