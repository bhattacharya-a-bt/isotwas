#' Compute weighted burden test
#'
#' The function takes in a gene expression model (either legacy format or
#' new isotwas_model format) and GWAS summary statistics and carries out
#' the weighted burden Z-test for a trait.
#'
#' GWAS alleles are harmonized to the model's counted allele by comparing
#' the whole allele pair, not just the effect allele: equal pairs align
#' (sign +1 if the effect allele is the counted one, -1 if swapped),
#' complementary pairs (the same variant read from the other strand,
#' common between GRCh37 and GRCh38 panels) align the same way after
#' complementing, and any other pair is incompatible and dropped.
#' Palindromic pairs (A/T, C/G) cannot be oriented from their letters, so
#' by default (\code{palindromic = "nearest"}) a palindromic SNP is dropped
#' when the nearest matched non-palindromic SNP on either side within its
#' chromosome was complemented, mirroring the mapping pipeline; without
#' positions the fallback is the group-majority rule (drop in groups whose
#' matched non-palindromic SNPs are mostly complemented). \code{"keep"}
#' keeps palindromes with the naive sign and \code{"drop"} drops them all.
#' Chromosome labels \code{"chr1"} and \code{"1"} group together for this
#' rule. Missing allele metadata is an error unless \code{prealigned = TRUE},
#' which asserts the GWAS Z scores already count the model's allele.
#' SNP keys are trimmed of surrounding whitespace; missing or empty model
#' keys are an error, and GWAS rows whose key can never match a model SNP
#' are ignored. Duplicate keys are collapsed only when every compared
#' field (weight, alleles, Z/SE and coordinates) agrees. Numeric fields
#' (Z, beta, SE, weights, R2, positions) may be factors; they are read
#' through their character labels, never through factor level codes.
#' A single call tests a single feature: a legacy model table whose
#' feature column (the one named by \code{featureName} when present)
#' holds more than one identifier -- including a mix of an identifier
#' and \code{NA} -- is an error instead of pooling weights across
#' features; \code{burdenTest_all()} remains the multi-transcript path.
#'
#' @param mod Model for a given isoform. Can be:
#'   - A data.frame in legacy format with columns: Feature, SNP, Weight, R2, etc.
#'   - A single transcript model from isotwas_model$transcripts$<name>
#'   - An isotwas_model object (will use first transcript)
#' @param ld matrix, ld reference matrix with SNP names as row/colnames, or
#'   a list with \code{R} (such a matrix) and \code{alleles} (a data.frame
#'   with columns SNP, coded, other giving the allele each row/column of
#'   \code{R} counts). With alleles, \code{R} is reoriented to the model's
#'   counted allele as \code{D R D} with per-SNP signs; a bare matrix is
#'   taken as already aligned to the model's counted allele. A sparse
#'   \code{Matrix} panel is subset to the candidate model SNPs by name
#'   before densifying. The matrix must be square with non-missing,
#'   non-empty SNP names and finite values.
#' @param gene character, gene name
#' @param sumStats data frame, GWAS summary statistics
#' @param chr character, colnames in sumStats that keeps the chromosome
#' @param pos character, colnames in sumStats that keeps the position
#' @param a1 character, colnames in sumStats that keeps the ALT allele
#'   (the effect allele)
#' @param a2 character, colnames in sumStats that keeps the REF allele
#' @param a1_mod character, colnames in model that keeps the counted allele
#' @param a2_mod character, colnames in model that keeps the other allele
#' @param snpName character, colnames in sumStats that keeps the SNP id
#' @param Z character, colnames in sumStats that keeps the Z score
#' @param beta character, colnames in sumStats that keeps the effect size.
#'   Used only when \code{Z} is NULL.
#' @param se character, colnames in sumStats that keeps the standard error.
#'   Used only when \code{Z} is NULL; an explicit \code{Z} takes precedence
#'   and \code{beta}/\code{se} are then ignored.
#' @param featureName character, colname in model that keeps the feature name
#' @param R2cutoff numeric, predictive R2 cutoff
#' @param alpha numeric, P-value threshold for permutation testing
#' @param nperms numeric, number of permutations
#' @param usePos logical, use SNP positions vs. SNP ids. Only for inputs on
#'   a verified common build; allele checks still apply. Chromosome labels
#'   are used verbatim, so model, GWAS and LD names must agree on them
#'   exactly (e.g. all \code{"chr1"} or all \code{"1"}).
#' @param perm_method character, permutation null: \code{"selected"} (the
#'   default; weights reorder among the model's own SNPs) or
#'   \code{"window"} (weights are placed on SNPs of a full training window;
#'   see \code{window}). The window method never falls back to
#'   \code{"selected"}: unavailable or incomplete windows give
#'   \code{permute.P = NA} with an explicit \code{perm_status}.
#' @param perm_seed integer or NULL, seed for random permutation draws, a
#'   single integer in \code{[0, 2147483647]}. NULL draws from the current
#'   RNG state (which is left advanced); a given seed leaves the caller's
#'   RNG state unchanged.
#' @param window for \code{perm_method = "window"}: a list with \code{snp},
#'   \code{z} and \code{R} giving the window SNPs, their GWAS Z scores and
#'   the window LD matrix (NxN). Named inputs are validated and reordered
#'   to \code{snp}: a named \code{z} (names = SNP ids), and each named axis
#'   of \code{R}, must name exactly the window SNPs; an unnamed axis of
#'   \code{R} is taken to be in \code{snp} order. If \code{snp} is absent
#'   it is derived from the names of \code{z} or of \code{R}. \code{z} and
#'   \code{R} must be aligned to a common coded allele per SNP; supply
#'   \code{coded} and \code{other} (or \code{alleles}) to have the weights
#'   reoriented to that coding (complement-strand letters are read as the
#'   same physical allele; a coding of the other allele flips the sign),
#'   otherwise the window is taken as already aligned to the model's
#'   counted allele. The window's Z scores and LD at the retained model
#'   SNPs must agree with the harmonized GWAS Z and the \code{ld} matrix
#'   after coding (tolerance \code{1e-6} relative); disagreement gives
#'   \code{perm_status = "window_inconsistent_overlap"} and no permutation.
#'   Every retained model SNP must be present in the window.
#' @param ld_alleles data.frame or NULL, SNP/coded/other map for a bare
#'   matrix \code{ld} (see \code{ld}).
#' @param palindromic character, handling of A/T and C/G SNPs: \code{"nearest"}
#'   (default), \code{"keep"} or \code{"drop"}; see Details.
#' @param prealigned logical, TRUE asserts the GWAS Z scores already count
#'   the model's counted allele, so allele columns may be absent and no
#'   sign flips are applied. Default FALSE: missing allele metadata is an
#'   error.
#' @param perm_exact_max numeric, exact enumeration is used when the number
#'   of placements/permutations is at most this and the placement matrix
#'   stays below 1e7 entries; larger requests use Monte Carlo draws instead
#'   (reported as \code{"random"}/\code{"window_random"}).
#'
#' @return data.frame with results for burden and permutation tests. The
#'   first columns are the legacy \code{Gene, Feature, Z, P, permute.P,
#'   topSNP, topSNP.P}; further columns report \code{status} ("ok" or
#'   "untestable", with \code{reason}), the permutation method/status/draws
#'   (\code{perm_method, perm_status, perm_B, perm_mc_se, perm_seed,
#'   perm_window_n, perm_n_ge, perm_n_tie, perm_n_invalid}; \code{perm_B}
#'   counts placements with valid variance, \code{perm_n_invalid} those
#'   excluded for non-positive placement variance), retained SNP counts by
#'   drop reason and the retained
#'   weight coverage \code{w2_frac_used}. Permutation P-values count ties
#'   (\code{>=}). An untestable feature (no usable SNPs, non-positive
#'   \eqn{w'Rw}, or R2 at/below the cutoff) returns the same columns with
#'   NA statistics rather than a character message.
#'
#' @importFrom stats pnorm
#'
#' @export
burdenTest <- function(mod,
                       ld,
                       gene,
                       sumStats,
                       chr = NULL,
                       pos = NULL,
                       a1 = NULL,
                       a2 = NULL,
                       a1_mod = 'ALT',
                       a2_mod = 'REF',
                       snpName = 'SNP',
                       Z = NULL,
                       beta = NULL,
                       se = NULL,
                       featureName = 'Feature',
                       R2cutoff = 0.01,
                       alpha = 2.5e-6,
                       nperms = 1e3,
                       usePos = FALSE,
                       perm_method = c("selected", "window"),
                       perm_seed = NULL,
                       window = NULL,
                       ld_alleles = NULL,
                       palindromic = c("nearest", "keep", "drop"),
                       prealigned = FALSE,
                       perm_exact_max = 10000L){

  perm_method <- match.arg(perm_method)
  palindromic <- match.arg(palindromic)
  if (!is.null(perm_seed)) {
    if (length(perm_seed) != 1L || !is.numeric(perm_seed) ||
        !is.finite(perm_seed) || perm_seed != floor(perm_seed) ||
        perm_seed < 0 || perm_seed > .Machine$integer.max)
      stop("perm_seed must be NULL or a single integer in [0, ",
           .Machine$integer.max, "]")
    perm_seed <- as.integer(perm_seed)
  }
  if (length(nperms) != 1L || !is.numeric(nperms) || !is.finite(nperms) ||
      nperms != floor(nperms) || nperms < 1 ||
      nperms > .Machine$integer.max)
    stop("nperms must be a positive integer")
  nperms <- as.integer(nperms)
  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
    stop("alpha must be a single number in [0, 1]")
  if (length(perm_exact_max) != 1L || !is.numeric(perm_exact_max) ||
      !is.finite(perm_exact_max) || perm_exact_max < 0)
    stop("perm_exact_max must be a single non-negative number")

  if (is.null(Z) && (is.null(beta) || is.null(se))){
    stop('Please provide a column name for the Z-score or beta and SE.')
  }

  mod <- .convert_model_for_burden(mod, featureName)
  if (is.character(mod) && length(mod) == 1) return(mod)
  if (!is.data.frame(mod) || !"SNP" %in% colnames(mod) ||
      !"Weight" %in% colnames(mod)) {
    stop("model must have SNP and Weight columns")
  }
  # One feature per call: a legacy table carrying several features must not
  # have its weights pooled under the first feature's label. The column
  # named by featureName is authoritative when present. This precedes the
  # R2 filter below, which would otherwise hide the pooling.
  feature_one <- NA_character_
  if (nrow(mod) > 0) {
    feature_col <- if (featureName %in% colnames(mod)) featureName
                   else if ("Feature" %in% colnames(mod)) "Feature"
                   else NULL
    if (!is.null(feature_col)) {
      feature_vals <- as.character(mod[[feature_col]])
      distinct <- unique(feature_vals)
      if (length(distinct) > 1L) {
        shown <- distinct[!is.na(distinct)]
        stop("model contains multiple feature identifiers in column '",
             feature_col, "' (",
             paste0("'", utils::head(shown, 3), "'", collapse = ", "),
             if (anyNA(distinct)) ", <NA>" else "", "); burdenTest() tests ",
             "one feature at a time -- test each feature separately, or ",
             "use burdenTest_all() on an isotwas_model/isotwas_result")
      }
      feature_one <- distinct[1]
    }
  }

  has_mod_alleles <- a1_mod %in% colnames(mod) && a2_mod %in% colnames(mod)
  has_gwas_alleles <- !is.null(a1) && !is.null(a2) &&
    a1 %in% colnames(sumStats) && a2 %in% colnames(sumStats)
  if (!prealigned && !(has_mod_alleles && has_gwas_alleles)) {
    stop("missing allele metadata: burdenTest needs the model's counted/other ",
         "alleles (columns '", a1_mod, "'/'", a2_mod, "') and the GWAS ",
         "effect/other alleles (columns '", if (is.null(a1)) "a1" else a1,
         "'/'", if (is.null(a2)) "a2" else a2, "') to harmonize alleles; ",
         "supply them or set prealigned = TRUE to assert the Z scores ",
         "already count the model's allele")
  }

  if (!usePos && !(snpName %in% colnames(sumStats))) {
    stop("sumStats has no SNP id column '", snpName, "'")
  }
  if (usePos && (is.null(chr) || !(chr %in% colnames(sumStats)) ||
                 is.null(pos) || !(pos %in% colnames(sumStats)))) {
    stop("sumStats: usePos = TRUE needs chromosome and position columns ",
         "(pass chr=/pos= naming them)")
  }
  # GWAS columns are read by the caller's names; nothing is renamed in
  # sumStats, so a table that already contains e.g. a literal "Z" column
  # cannot collide with the requested one.
  gw_snp <- if (snpName %in% colnames(sumStats))
    trimws(as.character(sumStats[[snpName]]))
  else rep(NA_character_, nrow(sumStats))
  gw_chr <- if (!is.null(chr) && chr %in% colnames(sumStats))
    as.character(sumStats[[chr]]) else rep(NA_character_, nrow(sumStats))
  gw_pos <- if (!is.null(pos) && pos %in% colnames(sumStats))
    .as_numeric(sumStats[[pos]])
  else rep(NA_real_, nrow(sumStats))
  gw_a1 <- if (has_gwas_alleles)
    toupper(trimws(as.character(sumStats[[a1]])))
  else rep(NA_character_, nrow(sumStats))
  gw_a2 <- if (has_gwas_alleles)
    toupper(trimws(as.character(sumStats[[a2]])))
  else rep(NA_character_, nrow(sumStats))
  # An explicit Z column wins (the legacy behaviour); beta/se are used only
  # when Z is NULL, and only then must SE be finite and positive.
  se_gate <- FALSE
  if (!is.null(Z)) {
    if (!(Z %in% colnames(sumStats))) stop("sumStats has no Z column '", Z, "'")
    gw_z <- .as_numeric(sumStats[[Z]])
    gw_se <- rep(NA_real_, nrow(sumStats))
  } else {
    if (!(beta %in% colnames(sumStats)) || !(se %in% colnames(sumStats))) {
      stop("sumStats needs beta and SE columns '", beta, "'/'", se, "'")
    }
    gw_se <- .as_numeric(sumStats[[se]])
    gw_z <- .as_numeric(sumStats[[beta]]) /
      ifelse(is.finite(gw_se) & gw_se > 0, gw_se, NA_real_)
    se_gate <- TRUE
  }

  mod_chr_col <- .first_col(mod, c("Chromosome", chr, "Chr", "CHR", "chr"))
  mod_pos_col <- .first_col(mod, c("Position", pos, "BP", "Pos", "pos"))

  if ("R2" %in% colnames(mod) && nrow(mod) > 0) {
    r2 <- .as_numeric(mod$R2[1])
    if (is.finite(r2) && r2 <= R2cutoff) {
      return(.burden_row(gene = gene, feature = feature_one,
                         status = "untestable",
                         reason = paste0('The isoform is not predicted at R2 > ',
                                         R2cutoff),
                         perm_method = perm_method, perm_seed = perm_seed,
                         n_input = nrow(mod)))
    }
  }

  mod_chr_v <- if (!is.null(mod_chr_col)) as.character(mod[[mod_chr_col]])
               else rep(NA_character_, nrow(mod))
  mod_pos_v <- if (!is.null(mod_pos_col))
    .as_numeric(mod[[mod_pos_col]])
  else rep(NA_real_, nrow(mod))
  if (usePos && (anyNA(mod_chr_v) || any(!is.finite(mod_pos_v)))) {
    stop("model: usePos = TRUE needs non-missing chromosome and finite ",
         "position for every SNP")
  }
  mod_key <- .burden_keys(mod_chr_v, mod_pos_v, as.character(mod$SNP),
                          usePos, "model")
  if (anyNA(mod_key) || any(!nzchar(mod_key))) {
    stop("model contains missing or empty SNP keys")
  }
  gw_key <- .burden_keys(gw_chr, gw_pos, gw_snp, usePos, "sumStats")

  mw <- data.frame(key = mod_key,
                   Weight = .as_numeric(mod$Weight),
                   counted = if (has_mod_alleles)
                     toupper(trimws(as.character(mod[[a1_mod]])))
                   else NA_character_,
                   other_m = if (has_mod_alleles)
                     toupper(trimws(as.character(mod[[a2_mod]])))
                   else NA_character_,
                   chr = mod_chr_v,
                   pos = mod_pos_v,
                   stringsAsFactors = FALSE)
  mw <- .dedup_keyed(mw, c("Weight", "counted", "other_m", "chr", "pos"),
                     "model")

  gw <- data.frame(key = gw_key, Z = gw_z, A1 = gw_a1, A2 = gw_a2, SE = gw_se,
                   chr = gw_chr, pos = gw_pos,
                   stringsAsFactors = FALSE)
  # GWAS rows whose key can never match a validated model key (missing/empty
  # id, or missing chromosome/position under usePos) are unmatchable junk:
  # drop them before duplicate checks rather than aborting on them.
  gw_ok <- if (usePos)
    !is.na(gw$chr) & nzchar(trimws(gw$chr)) & is.finite(gw$pos)
  else !is.na(gw$key) & nzchar(gw$key)
  gw <- gw[gw_ok, , drop = FALSE]
  gw <- .dedup_keyed(gw, c("Z", "A1", "A2", "SE", "chr", "pos"), "sumStats")

  n_input <- nrow(mw)
  total_w2 <- sum(mw$Weight[is.finite(mw$Weight)]^2)
  counts <- list(n_not_in_gwas = 0L, n_invalid_weight = 0L, n_invalid_z = 0L,
                 n_allele_incompatible = 0L, n_palindromic_dropped = 0L,
                 n_palindromic_unresolved = 0L, n_not_in_ld = 0L,
                 n_ld_allele_mismatch = 0L, n_aligned = 0L, n_swapped = 0L,
                 n_complemented = 0L, n_complemented_swapped = 0L)
  untestable <- function(reason) {
    .burden_row(gene = gene, feature = feature_one, status = "untestable",
                reason = reason, perm_method = perm_method,
                perm_seed = perm_seed, n_input = n_input,
                w2_frac = if (total_w2 > 0) 0 else NA_real_,
                counts = counts)
  }

  j <- match(mw$key, gw$key)
  counts$n_not_in_gwas <- sum(is.na(j))
  d <- cbind(mw[!is.na(j), , drop = FALSE],
             gw_m <- gw[j[!is.na(j)], , drop = FALSE])
  # gw_m carries key/Z/A1/A2/SE/chr/pos; drop its duplicate key/chr/pos after
  # filling the model's missing coordinates from the GWAS row.
  pos_m <- ifelse(is.na(d$pos), gw_m$pos, d$pos)
  chr_m <- ifelse(is.na(d$chr), gw_m$chr, d$chr)
  d <- data.frame(key = d$key, Weight = d$Weight, counted = d$counted,
                  other_m = d$other_m, chr = chr_m, pos = pos_m,
                  Z = gw_m$Z, A1 = gw_m$A1, A2 = gw_m$A2, SE = gw_m$SE,
                  stringsAsFactors = FALSE)
  rm(gw_m)

  ok <- is.finite(d$Weight)
  counts$n_invalid_weight <- sum(!ok); d <- d[ok, , drop = FALSE]

  ok <- is.finite(d$Z) & (!se_gate | (is.finite(d$SE) & d$SE > 0))
  if (!prealigned) {
    valid_a <- function(a) !is.na(a) & a %in% c("A", "C", "G", "T")
    ok <- ok & valid_a(d$counted) & valid_a(d$other_m) &
      valid_a(d$A1) & valid_a(d$A2) & d$counted != d$other_m & d$A1 != d$A2
  }
  counts$n_invalid_z <- sum(!ok); d <- d[ok, , drop = FALSE]

  if (prealigned) {
    d$sign <- 1
    counts$n_aligned <- nrow(d)
  } else {
    harm <- .harmonize_pairs(d$counted, d$other_m, d$A1, d$A2)
    compat <- harm$same | harm$comp
    counts$n_allele_incompatible <- sum(!compat)
    d <- d[compat, , drop = FALSE]
    harm <- lapply(harm, function(x) x[compat])
    dp <- .palindrome_drops(palindromic, harm$pal, harm$comp,
                            .norm_chr(d$chr), d$pos)
    counts$n_palindromic_dropped <- sum(dp$drop)
    counts$n_palindromic_unresolved <- dp$unresolved
    d <- d[!dp$drop, , drop = FALSE]
    harm <- lapply(harm, function(x) x[!dp$drop])
    d$sign <- harm$sign
    counts$n_aligned <- sum(harm$same & harm$sign > 0)
    counts$n_swapped <- sum(harm$same & harm$sign < 0)
    counts$n_complemented <- sum(harm$comp & harm$sign > 0)
    counts$n_complemented_swapped <- sum(harm$comp & harm$sign < 0)
  }

  ld_obj <- .ld_extract(ld, ld_alleles, keep = d$key)
  in_ld <- d$key %in% rownames(ld_obj$R)
  counts$n_not_in_ld <- sum(!in_ld); d <- d[in_ld, , drop = FALSE]
  sign_ld <- rep(1, nrow(d))
  if (has_mod_alleles && nrow(d) > 0 && !is.null(ld_obj$alleles)) {
    la <- ld_obj$alleles[match(d$key, ld_obj$alleles$SNP), , drop = FALSE]
    sgn <- .allele_sign_to_counted(la$coded, la$other, d$counted, d$other_m)
    bad <- is.na(la$SNP) | is.na(sgn)
    counts$n_ld_allele_mismatch <- sum(bad)
    d <- d[!bad, , drop = FALSE]
    sign_ld <- sgn[!bad]
  }

  if (nrow(d) == 0L) {
    return(untestable("no_usable_snps: no model SNP survived allele, GWAS and LD matching"))
  }

  R_used <- as.matrix(ld_obj$R[d$key, d$key, drop = FALSE])
  storage.mode(R_used) <- "double"
  if (any(sign_ld != 1)) R_used <- R_used * outer(sign_ld, sign_ld)
  if (!isSymmetric(R_used, tol = 1e-6)) {
    stop("LD matrix for the retained SNPs is not symmetric")
  }

  w <- d$Weight; z <- d$Z * d$sign
  wRw <- as.numeric(crossprod(w, R_used %*% w))
  if (!is.finite(wRw) || wRw <= 0) {
    return(.burden_row(gene = gene, feature = feature_one,
                       status = "untestable",
                       reason = sprintf("nonpositive_variance: w'Rw = %s",
                                        format(wRw, digits = 4)),
                       perm_method = perm_method, perm_seed = perm_seed,
                       n_input = n_input, n_used = nrow(d),
                       w2_frac = if (total_w2 > 0) sum(w^2) / total_w2 else NA_real_,
                       counts = counts))
  }
  twas_z <- sum(w * z) / sqrt(wRw)
  p_val <- 2 * stats::pnorm(-abs(twas_z))
  top_i <- which.max(abs(z))

  perm <- .burden_permutation(w = w, z = z, R = R_used, snp = d$key,
                              counted = d$counted, other_m = d$other_m,
                              twas_z = twas_z,
                              p_val = p_val, alpha = alpha, nperms = nperms,
                              perm_method = perm_method, perm_seed = perm_seed,
                              window = window,
                              perm_exact_max = perm_exact_max)

  .burden_row(gene = gene, feature = feature_one, status = "ok", reason = "",
              z = twas_z, p = p_val, permute_p = perm$P,
              top_snp = d$key[top_i],
              top_snp_p = 2 * stats::pnorm(-abs(z[top_i])),
              perm_method = perm_method, perm_status = perm$status,
              perm_B = perm$B, perm_mc_se = perm$mc_se,
              perm_seed = perm_seed, perm_window_n = perm$window_n,
              perm_n_ge = perm$n_ge, perm_n_tie = perm$n_tie,
              perm_n_invalid = perm$n_invalid,
              n_input = n_input, n_used = nrow(d),
              w2_frac = if (total_w2 > 0) sum(w^2) / total_w2 else NA_real_,
              counts = counts)
}

#' Convert model to legacy format for burden test
#'
#' Internal function to convert isotwas_model or transcript model to
#' the data.frame format expected by burdenTest
#'
#' @param mod Model object (various formats supported)
#' @param featureName Column name for feature/transcript ID
#'
#' @return data.frame in legacy format
#'
#' @keywords internal
.convert_model_for_burden <- function(mod, featureName = 'Feature') {

  if (is.data.frame(mod) && 'SNP' %in% colnames(mod) && 'Weight' %in% colnames(mod)) {
    return(mod)
  }
  if (inherits(mod, 'isotwas_model')) {
    if (length(mod$transcripts) == 0) return('Model has no transcripts.')
    tx_name <- names(mod$transcripts)[1]
    mod <- mod$transcripts[[tx_name]]
  }
  if (is.list(mod) && all(c('weights', 'r2', 'transcript_id') %in% names(mod))) {
    weights_df <- mod$weights
    if (nrow(weights_df) == 0) return('Model has no non-zero weights.')
    result <- data.frame(Feature = mod$transcript_id, SNP = weights_df$SNP,
                         Weight = weights_df$Weight, R2 = mod$r2,
                         stringsAsFactors = FALSE)
    for (cc in c('ALT', 'REF', 'A1', 'A2', 'Chromosome', 'Position')) {
      if (cc %in% colnames(weights_df)) result[[cc]] <- weights_df[[cc]]
    }
    return(result)
  }
  return('Unrecognized model format.')
}

#' Run burden test on all transcripts in an isotwas_model
#'
#' Convenience function to run burdenTest on all transcripts in an
#' isotwas_model or isotwas_result object.
#'
#' @param model An isotwas_model or isotwas_result object
#' @param ld matrix, ld reference matrix with SNP names as row/colnames
#' @param gene character, gene name
#' @param sumStats data frame, GWAS summary statistics
#' @param chr character, colnames in sumStats that keeps the chromosome
#' @param pos character, colnames in sumStats that keeps the position
#' @param a1 character, colnames in sumStats that keeps the ALT allele
#' @param a2 character, colnames in sumStats that keeps the REF allele
#' @param snpName character, colnames in sumStats that keeps the SNP id
#' @param Z character, colnames in sumStats that keeps the Z score
#' @param beta character, colnames in sumStats that keeps the effect size.
#'   Used only when \code{Z} is NULL.
#' @param se character, colnames in sumStats that keeps the standard error.
#'   Used only when \code{Z} is NULL; an explicit \code{Z} takes precedence
#'   and \code{beta}/\code{se} are then ignored.
#' @param R2cutoff numeric, predictive R2 cutoff
#' @param alpha numeric, P-value threshold for permutation testing
#' @param nperms numeric, number of permutations
#' @param usePos logical, use SNP positions vs. SNP ids
#' @param verbose logical, print progress
#' @inheritParams burdenTest
#'
#' @return data.frame with burden test results for all transcripts
#'
#' @export
burdenTest_all <- function(model,
                           ld,
                           gene,
                           sumStats,
                           chr = NULL,
                           pos = NULL,
                           a1 = NULL,
                           a2 = NULL,
                           snpName = 'SNP',
                           Z = NULL,
                           beta = NULL,
                           se = NULL,
                           R2cutoff = 0.01,
                           alpha = 2.5e-6,
                           nperms = 1e3,
                           usePos = FALSE,
                           verbose = FALSE,
                           a1_mod = 'ALT',
                           a2_mod = 'REF',
                           featureName = 'Feature',
                           perm_method = c("selected", "window"),
                           perm_seed = NULL,
                           window = NULL,
                           ld_alleles = NULL,
                           palindromic = c("nearest", "keep", "drop"),
                           prealigned = FALSE,
                           perm_exact_max = 10000L) {

  if (inherits(model, 'isotwas_result')) {
    transcripts <- model$best_models$transcripts
  } else if (inherits(model, 'isotwas_model')) {
    transcripts <- model$transcripts
  } else {
    stop('model must be an isotwas_model or isotwas_result object')
  }

  tx_names <- names(transcripts)
  results_list <- list()
  for (i in seq_along(tx_names)) {
    tx_name <- tx_names[i]
    if (verbose) cat(sprintf("Testing %s (%d/%d)\n", tx_name, i, length(tx_names)))
    result <- tryCatch({
      burdenTest(mod = transcripts[[tx_name]], ld = ld, gene = gene,
                 sumStats = sumStats, chr = chr, pos = pos, a1 = a1, a2 = a2,
                 a1_mod = a1_mod, a2_mod = a2_mod, snpName = snpName,
                 Z = Z, beta = beta, se = se, featureName = featureName,
                 R2cutoff = R2cutoff, alpha = alpha, nperms = nperms,
                 usePos = usePos, perm_method = perm_method,
                 perm_seed = perm_seed, window = window,
                 ld_alleles = ld_alleles, palindromic = palindromic,
                 prealigned = prealigned, perm_exact_max = perm_exact_max)
    }, error = function(e) {
      .burden_row(gene = gene, feature = tx_name, status = "error",
                  reason = e$message, perm_method = match.arg(perm_method))
    })
    if (is.character(result)) {
      result <- .burden_row(gene = gene, feature = tx_name,
                            status = "untestable", reason = result,
                            perm_method = match.arg(perm_method))
    }
    results_list[[tx_name]] <- result
  }
  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL
  results_df
}
