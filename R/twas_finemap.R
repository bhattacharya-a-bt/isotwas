#' Fine-map transcript associations at one locus
#'
#' Estimate transcript posterior inclusion probabilities and a credible set.
#'
#' @param res.df data.frame, TWAS results that at least has Z scores and transcript names
#' @param z character, column name for Z scores
#' @param Omega matrix, matrix of SNP to transcript effect in same order as res.df
#' @param V matrix, LD matrix in the same order as Omega
#' @param max_enum int, maximum transcripts per configuration. Zero fits only the null.
#' @param cutoff numeric, posterior mass target in \eqn{(0,1]}.
#' @param verbose logical, print posterior diagnostics.
#' @param intercept logical, fit a common SNP effect with \code{\link{get_resid}}.
#' @param prior_chisq numeric, total prior effect variance per nonempty configuration.
#' @param prb numeric, prior inclusion probability per transcript.
#'
#' @importFrom utils combn
#'
#' @return Input rows sorted by decreasing \code{pip}, with \code{in_cred_set},
#'   \code{null_posterior}, \code{included_mass} and \code{null_in_cred_set}.
#' @details
#' Match weight columns to input rows by position. Calculate Z-scores with
#' the same SNPs, allele coding and LD, retaining at least seven significant
#' digits. Small rounding errors can be corrected for singular correlations.
#' The returned score column keeps its original name and values. Remove
#' predictors with no genetic variance before computing the scores.
#' The default adjustment fits the intercept and scores residuals using the
#' original correlation. This approximation depends on allele coding and can
#' remove shared signal. Compare with \code{intercept = FALSE}.
#'
#' Probabilities are conditional on the enumerated configurations (at most
#' one million). Keep configurations in descending probability through the
#' group reaching the cutoff, including ties and the null. Their total
#' probability is \code{included_mass}. The union of their transcripts can
#' exceed \code{max_enum} or be empty. Each PIP sums configuration probabilities
#' for one transcript, so PIPs can sum to more than one.
#'
#' @export
twas_finemap <- function(res.df,
                         z = 'Z',
                         Omega,
                         V,
                         max_enum = 3,
                         cutoff = .9,
                         verbose = F,
                         intercept = TRUE,
                         prior_chisq = 40,
                         prb = 1e-3){

  .check_prior(prior_chisq, prb)
  .check_flag(verbose, 'verbose')
  .check_flag(intercept, 'intercept')
  if (!is.numeric(max_enum) || length(max_enum) != 1 ||
      !is.finite(max_enum) || max_enum < 0 || max_enum != round(max_enum)){
    stop('max_enum must be a non-negative integer')
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || is.na(cutoff) ||
      cutoff <= 0 || cutoff > 1){
    stop('cutoff must be greater than 0 and at most 1')
  }
  if (!is.character(z) || length(z) != 1 || sum(colnames(res.df) %in% z) != 1){
    stop('z must name one column of res.df')
  }

  zscores = res.df[[z]]
  .check_scores(zscores)
  zscores = as.numeric(zscores)
  m = length(zscores)
  Omega = as.matrix(Omega)
  if (ncol(Omega) != m) stop('Omega must have one column per row of res.df')
  max_enum = min(max_enum, m)
  if (sum(choose(m, 0:max_enum)) > 1e6){
    stop('More than 1e6 causal configurations; reduce max_enum')
  }

  cors = .estimate_cor(Omega, V, intercept)
  wcor = cors[[1]]
  eig = cors$eig
  zscores = .project_support(zscores, wcor, eig)
  if (intercept) zscores = drop(.residualize(zscores, cors[[2]], eig)[[1]])

  configs = unlist(lapply(seq_len(max_enum), function(n)
    utils::combn(m, n, simplify = F)), recursive = F)
  log_weight = c(m * log1p(-prb),  # no causal feature
                 vapply(configs, function(s)
                   .log_weight(zscores, s, wcor, prior_chisq, prb), 0))
  posterior = exp(log_weight - max(log_weight))
  posterior = posterior/sum(posterior)
  pips = numeric(m)
  for (j in seq_along(configs)){
    pips[configs[[j]]] = pips[configs[[j]]] + posterior[j + 1]
  }

  ### fewest top configurations that reach the cutoff. Configurations within
  ### rounding of the best one in their group are tied and enter together
  ranked = order(log_weight, decreasing = T)
  crossing = which(cumsum(posterior[ranked]) >= cutoff)[1]
  included = rep(TRUE, length(posterior))
  if (cutoff < 1 && !is.na(crossing)){
    tie = max(1e-10, 100 * .Machine$double.eps * max(abs(log_weight)))
    leader = log_weight[ranked[1]]
    for (weight in log_weight[ranked[seq_len(crossing)]]){
      if (weight < leader - tie) leader = weight
    }
    included = log_weight >= leader - tie
  }

  res.df$pip = pmin(pips, 1)
  res.df$in_cred_set = seq_len(m) %in% unlist(configs[included[-1]])
  res.df$null_posterior = posterior[1]
  res.df$included_mass = min(sum(posterior[included]), 1)
  res.df$null_in_cred_set = included[1]
  if (verbose){
    print(pips)
    print(posterior[1])
  }
  return(res.df[order(res.df$pip, decreasing = T),])
}
