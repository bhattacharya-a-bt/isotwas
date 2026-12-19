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
#' Missing allele metadata is an error unless \code{prealigned = TRUE},
#' which asserts the GWAS Z scores already count the model's allele.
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
#'   taken as already aligned to the model's counted allele.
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
#' @param beta character, colnames in sumStats that keeps the effect size
#' @param se character, colnames in sumStats that keeps the standard error
#' @param featureName character, colname in model that keeps the feature name
#' @param R2cutoff numeric, predictive R2 cutoff
#' @param alpha numeric, P-value threshold for permutation testing
#' @param nperms numeric, number of permutations
#' @param usePos logical, use SNP positions vs. SNP ids. Only for inputs on
#'   a verified common build; allele checks still apply.
#' @param perm_method character, permutation null: \code{"selected"} (the
#'   default; weights reorder among the model's own SNPs) or
#'   \code{"window"} (weights are placed on SNPs of a full training window;
#'   see \code{window}). The window method never falls back to
#'   \code{"selected"}: unavailable or incomplete windows give
#'   \code{permute.P = NA} with an explicit \code{perm_status}.
#' @param perm_seed integer or NULL, seed for random permutation draws.
#'   NULL draws from the current RNG state.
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
#' @param perm_exact_max int, exact enumeration is used when the number of
#'   placements/permutations is at most this.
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
                       a1,
                       a2,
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
    if (length(perm_seed) != 1L || !is.finite(perm_seed))
      stop("perm_seed must be a single finite integer or NULL")
    perm_seed <- as.integer(perm_seed)
  }
  nperms <- as.integer(nperms)
  if (is.na(nperms) || nperms < 1L) stop("nperms must be a positive integer")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
    stop("alpha must be a single number in [0, 1]")
  perm_exact_max <- as.integer(perm_exact_max)

  if (is.null(Z) && (is.null(beta) || is.null(se))){
    stop('Please provide a column name for the Z-score or beta and SE.')
  }

  mod <- .convert_model_for_burden(mod, featureName)
  if (is.character(mod) && length(mod) == 1) return(mod)
  if (!is.data.frame(mod) || !"SNP" %in% colnames(mod) ||
      !"Weight" %in% colnames(mod)) {
    stop("model must have SNP and Weight columns")
  }
  if (featureName %in% colnames(mod) && featureName != "Feature") {
    colnames(mod)[which(colnames(mod) == featureName)] = 'Feature'
  }
  if (!"Feature" %in% colnames(mod)) mod$Feature <- NA_character_
  feature_one <- if (nrow(mod) > 0) as.character(mod$Feature[1]) else NA_character_

  has_mod_alleles <- a1_mod %in% colnames(mod) && a2_mod %in% colnames(mod)
  has_gwas_alleles <- !is.null(a1) && !is.null(a2) &&
    a1 %in% colnames(sumStats) && a2 %in% colnames(sumStats)
  if (!prealigned && !(has_mod_alleles && has_gwas_alleles)) {
    stop("missing allele metadata: burdenTest needs the model's counted/other ",
         "alleles (columns '", a1_mod, "'/'", a2_mod, "') and the GWAS ",
         "effect/other alleles (columns '", a1, "'/'", a2, "') to harmonize ",
         "alleles; supply them or set prealigned = TRUE to assert the Z ",
         "scores already count the model's allele")
  }

  if (!usePos && !(snpName %in% colnames(sumStats))) {
    stop("sumStats has no SNP id column '", snpName, "'")
  }
  if (snpName %in% colnames(sumStats)) {
    colnames(sumStats)[which(colnames(sumStats) == snpName)] = 'SNP'
  }
  if (!is.null(chr) && chr %in% colnames(sumStats)) {
    colnames(sumStats)[which(colnames(sumStats) == chr)] = 'Chromosome'
  }
  if (!is.null(pos) && pos %in% colnames(sumStats)) {
    colnames(sumStats)[which(colnames(sumStats) == pos)] = 'Position'
  }
  if (has_gwas_alleles) {
    colnames(sumStats)[which(colnames(sumStats) == a1)] = 'A1_GWAS'
    colnames(sumStats)[which(colnames(sumStats) == a2)] = 'A2_GWAS'
  }
  has_se <- FALSE
  if (!is.null(Z)) {
    if (!(Z %in% colnames(sumStats))) stop("sumStats has no Z column '", Z, "'")
    colnames(sumStats)[which(colnames(sumStats) == Z)] = 'Z'
  }
  if (!is.null(beta) && !is.null(se)) {
    if (!(beta %in% colnames(sumStats)) || !(se %in% colnames(sumStats))) {
      stop("sumStats needs beta and SE columns '", beta, "'/'", se, "'")
    }
    colnames(sumStats)[which(colnames(sumStats) == beta)] = 'Beta'
    colnames(sumStats)[which(colnames(sumStats) == se)] = 'SE'
    has_se <- TRUE
  }
  if (!'Z' %in% colnames(sumStats)) {
    if (!has_se) stop('Please provide a column name for the Z-score or beta and SE.')
    se_num <- suppressWarnings(as.numeric(sumStats$SE))
    sumStats$Z <- suppressWarnings(as.numeric(sumStats$Beta)) /
      ifelse(is.finite(se_num) & se_num > 0, se_num, NA_real_)
  }

  mod_chr_col <- .first_col(mod, c("Chromosome", chr, "Chr", "CHR", "chr"))
  mod_pos_col <- .first_col(mod, c("Position", pos, "BP", "Pos", "pos"))

  if ("R2" %in% colnames(mod) && nrow(mod) > 0) {
    r2 <- suppressWarnings(as.numeric(mod$R2[1]))
    if (is.finite(r2) && r2 <= R2cutoff) {
      return(.burden_row(gene = gene, feature = feature_one,
                         status = "untestable",
                         reason = paste0('The isoform is not predicted at R2 > ',
                                         R2cutoff),
                         perm_method = perm_method, perm_seed = perm_seed,
                         n_input = nrow(mod)))
    }
  }

  mod_key <- .burden_keys(mod, mod_chr_col, mod_pos_col, usePos, "model", "SNP")
  gw_key <- .burden_keys(sumStats, "Chromosome", "Position", usePos, "sumStats",
                         if ("SNP" %in% colnames(sumStats)) "SNP" else NULL)

  mw <- data.frame(key = mod_key,
                   Weight = suppressWarnings(as.numeric(mod$Weight)),
                   counted = if (has_mod_alleles)
                     toupper(trimws(as.character(mod[[a1_mod]])))
                   else NA_character_,
                   other_m = if (has_mod_alleles)
                     toupper(trimws(as.character(mod[[a2_mod]])))
                   else NA_character_,
                   chr = if (!is.null(mod_chr_col)) as.character(mod[[mod_chr_col]])
                         else NA_character_,
                   pos = if (!is.null(mod_pos_col))
                     suppressWarnings(as.numeric(mod[[mod_pos_col]]))
                   else rep(NA_real_, nrow(mod)),
                   stringsAsFactors = FALSE)
  mw <- .dedup_keyed(mw, c("Weight", "counted", "other_m"), "model")

  gw <- data.frame(key = gw_key, Z = suppressWarnings(as.numeric(sumStats$Z)),
                   A1 = if (has_gwas_alleles)
                     toupper(trimws(as.character(sumStats$A1_GWAS)))
                   else NA_character_,
                   A2 = if (has_gwas_alleles)
                     toupper(trimws(as.character(sumStats$A2_GWAS)))
                   else NA_character_,
                   SE = if (has_se) suppressWarnings(as.numeric(sumStats$SE))
                        else rep(NA_real_, nrow(sumStats)),
                   chr = if ("Chromosome" %in% colnames(sumStats))
                     as.character(sumStats$Chromosome)
                   else rep(NA_character_, nrow(sumStats)),
                   pos = if ("Position" %in% colnames(sumStats))
                     suppressWarnings(as.numeric(sumStats$Position))
                   else rep(NA_real_, nrow(sumStats)),
                   stringsAsFactors = FALSE)
  gw <- .dedup_keyed(gw, c("Z", "A1", "A2", "SE"), "sumStats")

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

  ok <- is.finite(d$Z) & (!has_se | (is.finite(d$SE) & d$SE > 0))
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
    chr_m <- d$chr; chr_m[is.na(chr_m)] <- "all"
    dp <- .palindrome_drops(palindromic, harm$pal, harm$comp, chr_m, d$pos)
    counts$n_palindromic_dropped <- sum(dp$drop)
    counts$n_palindromic_unresolved <- dp$unresolved
    d <- d[!dp$drop, , drop = FALSE]
    harm <- lapply(harm, function(x) x[!dp$drop])
    d$sign <- harm$sign
    counts$n_aligned <- sum(harm$same & !harm$pal & harm$sign > 0) +
      sum(harm$pal)
    counts$n_swapped <- sum(harm$same & !harm$pal & harm$sign < 0)
    counts$n_complemented <- sum(harm$comp & harm$sign > 0)
    counts$n_complemented_swapped <- sum(harm$comp & harm$sign < 0)
  }

  ld_obj <- .ld_extract(ld, ld_alleles)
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
#' @param beta character, colnames in sumStats that keeps the effect size
#' @param se character, colnames in sumStats that keeps the standard error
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
                           a1,
                           a2,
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

## ---- internal helpers ----

.first_col <- function(df, candidates) {
  candidates <- candidates[!is.null(candidates)]
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit)) hit[1] else NULL
}

.burden_keys <- function(df, chr_col, pos_col, usePos, label, id_col) {
  if (usePos) {
    if (is.null(chr_col) || !(chr_col %in% colnames(df)) ||
        is.null(pos_col) || !(pos_col %in% colnames(df))) {
      stop(label, ": usePos = TRUE needs chromosome and position columns ",
           "(pass chr=/pos= for sumStats; the model needs Chromosome/Position)")
    }
    paste(as.character(df[[chr_col]]), df[[pos_col]], sep = ":")
  } else {
    as.character(df[[id_col]])
  }
}

# Collapse duplicated keys only when the compared values agree; conflicting
# duplicates are a data error (a many-to-many join would be wrong).
.dedup_keyed <- function(df, value_cols, label) {
  dup_keys <- unique(df$key[duplicated(df$key)])
  if (!length(dup_keys)) return(df)
  vals_equal <- function(a, b) {
    if (length(a) != length(b)) return(FALSE)
    if (is.numeric(a) && is.numeric(b)) {
      return(all((is.na(a) & is.na(b)) |
                 (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-12)))
    }
    identical(as.character(a), as.character(b))
  }
  for (k in dup_keys) {
    rows <- which(df$key == k)
    for (cc in value_cols) {
      v <- df[[cc]][rows]
      if (!all(vapply(seq_len(length(v))[-1],
                      function(i) vals_equal(v[i], v[1]), logical(1)))) {
        stop(label, ": conflicting duplicate rows for SNP '", k,
             "' (column '", cc, "'); resolve duplicates before testing")
      }
    }
  }
  df[!duplicated(df$key), , drop = FALSE]
}

.comp_vec <- function(a) unname(c(A = "T", T = "A", C = "G", G = "C")[a])
.pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "")
.pair_eq <- function(a1, a2, b1, b2) {
  r <- .pair_key(a1, a2) == .pair_key(b1, b2)
  r[is.na(r)] <- FALSE
  r
}
.is_pal_pair <- function(a, b) .pair_key(a, b) %in% c("AT", "CG")

# Sign of a coded allele relative to the model's counted allele, comparing
# physical alleles: +1 if coded counts the counted allele, -1 if it counts
# the other allele, NA if the pair matches neither the model pair nor its
# complement. Complement-strand letters (e.g. coded G/other A for a T/C
# model) are the same physical alleles read from the other strand, so they
# sign by the complemented letters, not by the letters as written.
# Palindromic pairs match both ways; they sign by letter (unresolvable).
.allele_sign_to_counted <- function(coded, other, counted, other_m) {
  valid <- function(a) !is.na(a) & a %in% c("A", "C", "G", "T")
  ok <- valid(coded) & valid(other) & valid(counted) & valid(other_m) &
    coded != other & counted != other_m
  same <- ok & .pair_eq(coded, other, counted, other_m)
  comp <- ok & !same &
    .pair_eq(coded, other, .comp_vec(counted), .comp_vec(other_m))
  sign <- rep(NA_integer_, length(coded))
  sign[same] <- ifelse(coded[same] == counted[same], 1L, -1L)
  sign[comp] <- ifelse(.comp_vec(coded[comp]) == counted[comp], 1L, -1L)
  sign
}

# Sign to apply to the GWAS Z so it counts the model's counted allele.
.harmonize_pairs <- function(counted, other_m, A1, A2) {
  pal <- .is_pal_pair(counted, other_m)
  same <- .pair_eq(A1, A2, counted, other_m)
  comp <- !pal & .pair_eq(A1, A2, .comp_vec(counted), .comp_vec(other_m))
  sign <- ifelse(comp, ifelse(.comp_vec(A1) == counted, 1, -1),
                 ifelse(A1 == counted, 1, -1))
  list(same = same, comp = comp, pal = pal, sign = sign)
}

.palindrome_drops <- function(policy, pal, comp, chr, pos) {
  cand <- which(pal)
  drop <- rep(FALSE, length(pal))
  unresolved <- 0L
  if (!length(cand) || policy == "keep") return(list(drop = drop, unresolved = 0L))
  if (policy == "drop") { drop[cand] <- TRUE; return(list(drop = drop, unresolved = 0L)) }
  known_all <- which(!pal)
  for (g in unique(chr[cand])) {
    cg <- cand[chr[cand] == g]
    kg <- known_all[chr[known_all] == g]
    if (!length(kg)) { unresolved <- unresolved + length(cg); next }
    if (!anyNA(pos[c(cg, kg)])) {
      o <- order(pos[kg]); kp <- pos[kg][o]; kf <- comp[kg][o]
      l <- findInterval(pos[cg], kp)
      left <- l >= 1L & kf[pmax(l, 1L)]
      right <- l < length(kp) & kf[pmin(l + 1L, length(kp))]
      drop[cg] <- left | right
    } else {
      frac <- mean(comp[kg])
      if (frac > 0.5) drop[cg] <- TRUE
      if (frac == 0.5) unresolved <- unresolved + length(cg)
    }
  }
  list(drop = drop, unresolved = unresolved)
}

.norm_ld_alleles <- function(al) {
  if (is.null(al)) return(NULL)
  coded_col <- .first_col(al, c("coded", "A1", "CAL", "a1"))
  other_col <- .first_col(al, c("other", "A2", "OTH", "a2"))
  if (is.null(coded_col) || is.null(other_col) ||
      !("SNP" %in% colnames(al))) {
    stop("LD allele map needs SNP and coded/other (or A1/A2) columns")
  }
  out <- data.frame(SNP = as.character(al$SNP),
                    coded = toupper(trimws(as.character(al[[coded_col]]))),
                    other = toupper(trimws(as.character(al[[other_col]]))),
                    stringsAsFactors = FALSE)
  dup <- unique(out$SNP[duplicated(out$SNP)])
  for (k in dup) {
    rows <- which(out$SNP == k)
    if (!all(out$coded[rows] == out$coded[rows[1]]) ||
        !all(out$other[rows] == out$other[rows[1]])) {
      stop("LD allele map: conflicting duplicate rows for SNP '", k, "'")
    }
  }
  out[!duplicated(out$SNP), , drop = FALSE]
}

.ld_extract <- function(ld, ld_alleles) {
  alleles <- NULL
  if (is.list(ld) && !is.matrix(ld) && !inherits(ld, "Matrix")) {
    if (is.null(ld$R)) stop("LD list must have an R matrix")
    if (!is.null(ld_alleles) && !is.null(ld$alleles)) {
      stop("supply LD alleles either in ld$alleles or ld_alleles, not both")
    }
    alleles <- .norm_ld_alleles(if (!is.null(ld$alleles)) ld$alleles else ld_alleles)
    R <- ld$R
  } else {
    alleles <- .norm_ld_alleles(ld_alleles)
    R <- ld
  }
  R <- as.matrix(R)
  if (is.null(rownames(R)) || is.null(colnames(R))) {
    stop("LD matrix must have SNP rownames and colnames")
  }
  if (anyDuplicated(rownames(R)) || anyDuplicated(colnames(R))) {
    stop("LD matrix has duplicated SNP names")
  }
  if (!identical(rownames(R), colnames(R))) {
    if (setequal(rownames(R), colnames(R))) {
      R <- R[, rownames(R), drop = FALSE]
    } else {
      stop("LD matrix rownames and colnames must name the same SNPs")
    }
  }
  list(R = R, alleles = alleles)
}

# Ordered injective placements of k weights on N SNPs: k x P integer matrix.
.ordered_placements <- function(N, k) {
  N <- as.integer(N); k <- as.integer(k)
  if (k == 1L) return(matrix(seq_len(N), 1L, N))
  prev <- .ordered_placements(N, k - 1L)
  blocks <- vector("list", N)
  for (v in seq_len(N)) {
    keep <- which(colSums(prev == v) == 0L)
    if (length(keep)) blocks[[v]] <- rbind(v, prev[, keep, drop = FALSE])
  }
  do.call(cbind, blocks)
}

.log_placements <- function(N, k) {
  if (k < 0L || k > N) return(Inf)
  lgamma(N + 1) - lgamma(N - k + 1)
}

# Burden t for the placements in idx (k x B): numerator w'z[idx], variance
# recomputed per draw as w' R[idx, idx] w.
.placement_stats <- function(w, idx, z, R) {
  k <- length(w); B <- ncol(idx); N <- length(z)
  zm <- matrix(z[as.vector(idx)], k, B)
  numer <- colSums(zm * w)
  quad <- numeric(B)
  lin <- (idx - 1L) * N
  for (i in seq_len(k)) {
    vals <- matrix(R[as.vector(lin) + rep(idx[i, ], each = k)], k, B)
    quad <- quad + w[i] * colSums(vals * w)
  }
  t <- rep(NA_real_, B)
  ok <- is.finite(quad) & quad > 0
  t[ok] <- numer[ok] / sqrt(quad[ok])
  t
}

.with_perm_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else {
    on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

# Count placements at/above the observed statistic, ties with it (within
# the same relative tolerance), and placements excluded for invalid
# variance (non-finite or non-positive quad form in .placement_stats).
.perm_count_stats <- function(tp, t_ref) {
  valid <- is.finite(tp)
  a <- abs(tp[valid]); thr <- abs(t_ref)
  ge <- a >= thr * (1 - 1e-10)
  list(n_valid = sum(valid), n_invalid = sum(!valid),
       n_ge = sum(ge), n_tie = sum(ge & a <= thr * (1 + 1e-10)))
}

.random_perm_count <- function(w, z, R, N, k, B, t_ref, seed) {
  count_batch <- function(n_draw) {
    idx <- vapply(seq_len(n_draw), function(i) sample.int(N, k), integer(k))
    if (k == 1L) idx <- matrix(idx, 1L, n_draw)
    .perm_count_stats(.placement_stats(w, idx, z, R), t_ref)
  }
  .with_perm_seed(seed, {
    batch <- max(1L, as.integer(floor(2e6 / max(k, 1L))))
    tot <- list(n_valid = 0L, n_invalid = 0L, n_ge = 0L, n_tie = 0L)
    left <- B
    while (left > 0) {
      b <- min(batch, left)
      s <- count_batch(b)
      for (nm in names(tot)) tot[[nm]] <- tot[[nm]] + s[[nm]]
      left <- left - b
    }
    tot
  })
}

# Validate and reorder a window input to a single SNP order. Named inputs
# (names of z, each dimnamed axis of R, named coded/other) must name exactly
# the window SNPs and are reordered by name; an unnamed R axis is taken to
# be in snp order. Returns list(status="ok", snp, z, R, coded, other) or
# list(status="window_invalid").
.window_normalize <- function(window) {
  invalid <- list(status = "window_invalid")
  if (!is.list(window) && !is.environment(window)) return(invalid)
  snp_in <- window$snp %||% window$SNP
  z_in <- window$z %||% window$Z
  R_in <- window$R %||% window$ld
  if (is.null(z_in) || is.null(R_in)) return(invalid)
  z_names <- names(z_in)
  R_mat <- tryCatch(as.matrix(R_in), error = function(e) NULL)
  if (is.null(R_mat) || !is.numeric(R_mat)) return(invalid)
  z_num <- suppressWarnings(as.numeric(z_in))

  valid_ids <- function(x) {
    !is.null(x) && length(x) > 0 && !anyNA(x) && all(nzchar(x)) &&
      !anyDuplicated(x)
  }
  # SNP order: explicit snp, else z names, else a named R axis.
  if (!is.null(snp_in)) {
    snp <- as.character(snp_in)
    if (!valid_ids(snp)) return(invalid)
  } else if (valid_ids(z_names)) {
    snp <- z_names
  } else if (valid_ids(rownames(R_mat))) {
    snp <- rownames(R_mat)
  } else if (valid_ids(colnames(R_mat))) {
    snp <- colnames(R_mat)
  } else {
    return(invalid)
  }
  N <- length(snp)
  if (length(z_num) != N || nrow(R_mat) != N || ncol(R_mat) != N) {
    return(invalid)
  }
  if (!is.null(z_names)) {
    if (!valid_ids(z_names) || !setequal(z_names, snp)) return(invalid)
    z_num <- z_num[match(snp, z_names)]
  }
  reorder_axis <- function(M, dn, rows) {
    if (is.null(dn)) return(M)
    if (!valid_ids(dn) || !setequal(dn, snp)) return(NULL)
    idx <- match(snp, dn)
    if (rows) M[idx, , drop = FALSE] else M[, idx, drop = FALSE]
  }
  R_mat <- reorder_axis(R_mat, rownames(R_mat), TRUE)
  if (is.null(R_mat)) return(invalid)
  R_mat <- reorder_axis(R_mat, colnames(R_mat), FALSE)
  if (is.null(R_mat)) return(invalid)
  dimnames(R_mat) <- list(snp, snp)
  if (any(!is.finite(z_num)) || any(!is.finite(R_mat)) ||
      !isSymmetric(R_mat, tol = 1e-6)) {
    return(invalid)
  }
  storage.mode(R_mat) <- "double"

  coded <- other_w <- NULL
  has_coded <- !is.null(window$coded)
  has_other <- !is.null(window$other)
  has_alleles <- !is.null(window$alleles)
  if ((has_coded || has_other) && has_alleles) return(invalid)
  if (has_coded != has_other) return(invalid)
  if (has_alleles) {
    al <- tryCatch(.norm_ld_alleles(window$alleles), error = function(e) NULL)
    if (is.null(al)) return(invalid)
    m <- match(snp, al$SNP)
    if (anyNA(m)) return(invalid)
    coded <- al$coded[m]; other_w <- al$other[m]
  } else if (has_coded) {
    take_vec <- function(v) {
      nm <- names(v)
      v <- toupper(trimws(as.character(v)))
      if (length(v) != N) return(NULL)
      if (!is.null(nm)) {
        if (!valid_ids(nm) || !setequal(nm, snp)) return(NULL)
        v <- v[match(snp, nm)]
      }
      v
    }
    coded <- take_vec(window$coded); other_w <- take_vec(window$other)
    if (is.null(coded) || is.null(other_w)) return(invalid)
  }
  if (!is.null(coded)) {
    valid_a <- !is.na(coded) & coded %in% c("A", "C", "G", "T") &
      !is.na(other_w) & other_w %in% c("A", "C", "G", "T") & coded != other_w
    if (!all(valid_a)) return(invalid)
  }
  list(status = "ok", snp = snp, z = z_num, R = R_mat,
       coded = coded, other = other_w)
}

.burden_permutation <- function(w, z, R, snp, counted, other_m, twas_z,
                                p_val, alpha,
                                nperms, perm_method, perm_seed, window,
                                perm_exact_max) {
  out <- list(P = NA_real_, status = "not_run", B = NA_integer_,
              mc_se = NA_real_, window_n = NA_integer_,
              n_ge = NA_integer_, n_tie = NA_integer_, n_invalid = NA_integer_)
  if (p_val > alpha) {
    if (perm_method == "selected") out$P <- 1
    return(out)
  }
  finish <- function(stats, exactP, status_ok, status_bad) {
    out$n_ge <- as.integer(stats$n_ge); out$n_tie <- as.integer(stats$n_tie)
    out$n_invalid <- as.integer(stats$n_invalid)
    out$B <- as.integer(stats$n_valid)
    if (stats$n_valid == 0) {
      out$P <- NA_real_; out$status <- status_bad; out$B <- 0L
      return(out)
    }
    out$P <- exactP(stats)
    out$mc_se <- if (identical(status_ok, "exact") ||
                     identical(status_ok, "window_exact")) 0
                 else sqrt(out$P * (1 - out$P) / stats$n_valid)
    out$status <- status_ok
    out
  }

  if (perm_method == "selected") {
    n <- length(w)
    if (n == 1L) { out$status <- "not_testable"; return(out) }
    t_ref <- .placement_stats(w, matrix(seq_len(n), n, 1L), z, R)
    if (!is.finite(t_ref)) { out$status <- "nonpositive_variance"; return(out) }
    if (.log_placements(n, n) <= log(perm_exact_max)) {
      tp <- .placement_stats(w, .ordered_placements(n, n), z, R)
      return(finish(.perm_count_stats(tp, t_ref),
                    function(s) s$n_ge / s$n_valid, "exact",
                    "nonpositive_variance"))
    }
    stats <- .random_perm_count(w, z, R, n, n, nperms, t_ref, perm_seed)
    return(finish(stats, function(s) (s$n_ge + 1) / (s$n_valid + 1),
                  "random", "nonpositive_variance"))
  }

  # Window method: never falls back to "selected".
  if (is.null(window)) { out$status <- "window_unavailable"; return(out) }
  win <- .window_normalize(window)
  if (!identical(win$status, "ok")) { out$status <- "window_invalid"; return(out) }
  nz <- w != 0
  k <- sum(nz)
  if (k == 0L || length(win$snp) < k) {
    out$status <- "window_invalid"; return(out)
  }
  obs <- match(snp[nz], win$snp)
  if (anyNA(obs)) { out$status <- "window_missing_model_snp"; return(out) }
  out$window_n <- as.integer(length(win$snp))

  # Weights reoriented to the window coding, and the window's overlap SNPs
  # reoriented back to the model's counted allele for the consistency check
  # against the harmonized burden inputs.
  if (!is.null(win$coded)) {
    sgn <- .allele_sign_to_counted(win$coded[obs], win$other[obs],
                                   counted[nz], other_m[nz])
    if (anyNA(sgn)) { out$status <- "window_invalid"; return(out) }
  } else {
    sgn <- rep(1L, k)
  }
  w_place <- w[nz] * sgn
  tol_ok <- function(a, b) all(abs(a - b) <= 1e-6 * (1 + abs(b)))
  z_overlap <- win$z[obs] * sgn
  R_overlap <- win$R[obs, obs, drop = FALSE] * outer(sgn, sgn)
  if (!tol_ok(z_overlap, z[nz]) ||
      !tol_ok(R_overlap, R[nz, nz, drop = FALSE])) {
    out$status <- "window_inconsistent_overlap"; return(out)
  }
  t_ref <- .placement_stats(w_place, matrix(as.integer(obs), k, 1L),
                            win$z, win$R)
  if (!is.finite(t_ref)) {
    out$status <- "window_nonpositive_variance"; return(out)
  }
  if (abs(t_ref - twas_z) > 1e-6 * (1 + abs(twas_z))) {
    out$status <- "window_inconsistent_overlap"; return(out)
  }
  N <- length(win$snp)
  if (.log_placements(N, k) <= log(perm_exact_max)) {
    tp <- .placement_stats(w_place, .ordered_placements(N, k), win$z, win$R)
    return(finish(.perm_count_stats(tp, t_ref),
                  function(s) s$n_ge / s$n_valid, "window_exact",
                  "window_nonpositive_variance"))
  }
  stats <- .random_perm_count(w_place, win$z, win$R, N, k, nperms, t_ref,
                              perm_seed)
  finish(stats, function(s) (s$n_ge + 1) / (s$n_valid + 1),
         "window_random", "window_nonpositive_variance")
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

.burden_row <- function(gene, feature, status, reason, z = NA_real_,
                        p = NA_real_, permute_p = NA_real_,
                        top_snp = NA_character_, top_snp_p = NA_real_,
                        perm_method = "selected", perm_status = NA_character_,
                        perm_B = NA_integer_, perm_mc_se = NA_real_,
                        perm_seed = NULL, perm_window_n = NA_integer_,
                        perm_n_ge = NA_integer_, perm_n_tie = NA_integer_,
                        perm_n_invalid = NA_integer_,
                        n_input = 0L, n_used = 0L, w2_frac = NA_real_,
                        counts = list()) {
  cnt <- function(nm) {
    v <- counts[[nm]]
    if (is.null(v) || length(v) == 0) 0L else as.integer(v)
  }
  data.frame(Gene = gene, Feature = feature, Z = z, P = p,
             permute.P = permute_p, topSNP = top_snp, topSNP.P = top_snp_p,
             status = status, reason = reason, perm_method = perm_method,
             perm_status = perm_status, perm_B = as.integer(perm_B),
             perm_mc_se = perm_mc_se,
             perm_seed = if (is.null(perm_seed)) NA_integer_ else as.integer(perm_seed),
             perm_window_n = as.integer(perm_window_n),
             perm_n_ge = as.integer(perm_n_ge),
             perm_n_tie = as.integer(perm_n_tie),
             perm_n_invalid = as.integer(perm_n_invalid),
             nSNP_input = as.integer(n_input), nSNP_used = as.integer(n_used),
             w2_frac_used = w2_frac,
             n_not_in_gwas = cnt("n_not_in_gwas"),
             n_invalid_weight = cnt("n_invalid_weight"),
             n_invalid_z = cnt("n_invalid_z"),
             n_allele_incompatible = cnt("n_allele_incompatible"),
             n_palindromic_dropped = cnt("n_palindromic_dropped"),
             n_palindromic_unresolved = cnt("n_palindromic_unresolved"),
             n_not_in_ld = cnt("n_not_in_ld"),
             n_ld_allele_mismatch = cnt("n_ld_allele_mismatch"),
             n_aligned = cnt("n_aligned"), n_swapped = cnt("n_swapped"),
             n_complemented = cnt("n_complemented"),
             n_complemented_swapped = cnt("n_complemented_swapped"),
             stringsAsFactors = FALSE)
}
