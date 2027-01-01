#' Confirm isoform associations within one selected gene
#'
#' Adjust transcript P-values with a modified Shaffer procedure after the gene
#' has passed screening.
#'
#' @param p numeric vector, P-values for all tested isoforms of one gene.
#' @param alpha numeric, confirmation threshold.
#'
#' @return Adjusted P-values in input order. Values above \code{alpha} become one.
#'
#' @details
#' For \eqn{n > 1} isoforms, the ordered P-values are multiplied by
#' \eqn{n-1, n-1, n-2, \ldots, 1}, capped at one and made nondecreasing. The
#' first multiplier assumes at least one associated isoform. If all nulls
#' hold, selection itself counts as a stagewise error. Used alone, the
#' adjustment does not generally control the family-wise error rate.
#' A selected gene's only isoform gets an adjusted P-value of zero, because
#' the screen already tested it.
#'
#' After Benjamini--Hochberg screening at level \eqn{a}, use \eqn{a R/G}
#' for each of the \eqn{R} selected genes among \eqn{G} tested. Skip this
#' step if none pass. The stagewise error fraction counts selected genes with
#' a false screen or any false confirmation among all selected genes. Control
#' of its expectation assumes valid screens and true-null P-values and, for
#' the standard argument, independence across genes.
#'
#' @examples
#' p_confirm(c(tx1 = 0.001, tx2 = 0.02, tx3 = 0.5))
#' @export
p_confirm <- function(p, alpha = 0.05) {
    n <- length(p)
    if (!is.numeric(p) || n == 0 || NROW(p) != n || !all(is.finite(p)) ||
        any(p < 0 | p > 1)) {
        stop("p must be a non-empty vector of probabilities")
    }
    if (!is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha) ||
        alpha < 0 || alpha > 1) {
        stop("alpha must be a number between 0 and 1")
    }

    o <- order(p)
    adjustment <- if (n == 1) 0 else c(n - 1, (n - 1):1)
    pBack <- numeric(n)
    pBack[o] <- cummax(pmin(p[o] * adjustment, 1))
    names(pBack) <- names(p)
    pBack[pBack > alpha] <- 1
    pBack
}
