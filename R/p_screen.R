#' Screen one gene for isoform associations
#'
#' Combine transcript tests of the joint null that no isoform is associated,
#' using the aggregated Cauchy association test in \code{\link[ACAT]{ACAT}}.
#'
#' @param teststat numeric vector, transcript P-values or signed Z-scores.
#' @param mode character, input type: \code{"P"} or \code{"Z"}.
#'
#' @return One gene-level P-value.
#'
#' @details
#' Z-scores are converted to two-sided P-values. ACAT averages Cauchy
#' transforms of the P-values with equal weights and does not use the
#' correlation between transcripts.
#'
#' The Cauchy reference distribution is exact for independent uniform null
#' P-values. With correlated transcript tests the tail approximation can
#' yield more false positives than expected at thresholds such as 0.05.
#'
#' Avoid rounding small P-values to zero or large ones to one, since these
#' endpoints can dominate the result. ACAT rejects inputs containing both.
#'
#' @examples
#' p_screen(c(0.03, 0.4))
#' p_screen(c(-2.2, 0.8), mode = "Z")
#'
#' @export
p_screen <- function(teststat, mode = 'P') {
    mode <- match.arg(mode, c('P', 'Z'))
    if (!is.numeric(teststat) || !length(teststat) || NROW(teststat) != length(teststat) ||
        !all(is.finite(teststat))) {
        stop("teststat must be a non-empty vector of finite numbers")
    }
    if (mode == 'P' && any(teststat < 0 | teststat > 1)) {
        stop("P-values must be between 0 and 1")
    }

    P <- if (mode == 'Z') 2 * stats::pnorm(-abs(teststat)) else teststat
    ACAT::ACAT(P)
}
