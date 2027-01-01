#' Test one transcript for association with a trait
#'
#' Combine model weights, GWAS Z scores and linkage disequilibrium (LD).
#' Supply both allele pairs and either \code{Z} or \code{beta} and \code{se}.
#' By default, permutations require a full cis training \code{window}.
#' Without one, the association remains available but the permutation
#' P-value is missing. Use \code{perm_method = "selected"} for model SNPs only.
#' Use \code{\link{burdenTest_all}} to test every transcript.
#'
#' @param mod list (one transcript model), data frame (legacy table with SNP
#'   and Weight) or isotwas_model (first transcript only).
#' @param ld matrix, SNP-named dosage correlations in model coding, or
#'   \code{list(R, alleles)} with a coding map.
#' @param gene character, gene name for the output.
#' @param sumStats data frame, GWAS summary statistics.
#' @param chr,pos character or NULL, GWAS chromosome and position column names.
#' @param a1,a2 character or NULL, GWAS effect and other allele column names,
#'   respectively.
#' @param a1_mod,a2_mod character, model counted and other allele column names.
#' @param snpName character, GWAS SNP identifier column name.
#' @param Z character or NULL, GWAS Z-score column name. Takes precedence over
#'   beta and se.
#' @param beta,se character or NULL, GWAS effect and standard error column
#'   names when Z is NULL.
#' @param featureName character, model column identifying the transcript.
#' @param R2cutoff numeric, if the model supplies R2, it must be finite and
#'   strictly above this threshold.
#' @param alpha numeric, burden P-value threshold for running permutations.
#' @param nperms int, number of Monte Carlo draws.
#' @param usePos logical, match by chromosome and position. Requires a common
#'   build and identical chromosome labels across inputs.
#' @param perm_method character, place weights across the training window
#'   (\code{"window"}, default) or only on model SNPs (\code{"selected"}).
#' @param perm_seed int or NULL, seed for reproducible Monte Carlo draws.
#' @param window list or NULL, elements \code{snp}, \code{z} and \code{R} give
#'   all eligible training-window SNP IDs, Z scores and LD in training-panel
#'   coding.
#' @param ld_alleles data frame or NULL, SNP, coded and other columns
#'   describing the alleles of a bare LD matrix.
#' @param palindromic character, how to handle A/T and C/G SNPs:
#'   \code{"nearest"} (default), \code{"keep"} or \code{"drop"}.
#' @param prealigned logical, set TRUE only if GWAS Z scores already count the
#'   model allele. Skips GWAS allele checks and sign changes.
#' @param perm_exact_max int, maximum ordered placements to enumerate exactly,
#'   subject to the memory limit below.
#'
#' @return One row of association and permutation results, or a character
#'   message for empty or unsupported models.
#'
#' @details
#' \strong{Output.} The row gives Gene, Feature, Z, P, permute.P, topSNP,
#' topSNP.P, filtering counts, retained squared weight fraction
#' (\code{w2_frac_used}) and permutation diagnostics. Check \code{status}
#' and \code{reason} when statistics are missing.
#'
#' \strong{Matching.} Use SNP IDs across genome builds. This function
#' does not convert coordinates. Complementing both alleles preserves the
#' sign; swapping the counted allele reverses it. Harmonization accepts
#' only biallelic A/C/G/T SNPs. Indels and incompatible pairs drop out.
#' With \code{usePos = TRUE}, use LD names such as \code{1:1000000}.
#' Duplicate model keys and matching GWAS rows must agree on alleles,
#' values and coordinates. Legacy tables can contain only one feature.
#' For fitted transcripts, add ALT (counted) and REF (other) to the
#' weights by matching SNP IDs to the training genotype metadata.
#'
#' \strong{Ambiguous strands.} A/T and C/G pairs look the same on both
#' strands. Each transcript supplies its own strand evidence. The nearest
#' rule drops a pair if the closest unambiguous match
#' on either side needed complementing. Any complemented match at a
#' tied position counts. Each chromosome uses model
#' positions if available, otherwise GWAS positions. This rule groups
#' chr1 with 1. If a pair or all its neighbours lack positions, a
#' majority of complemented matches triggers removal. Ties or absent
#' evidence leave the pair unresolved. Retained pairs use the sign
#' implied by the letters. Use \code{"drop"} to exclude all such pairs.
#'
#' \strong{LD coding.} Supply dosage correlations with unique SNP IDs on
#' both axes. The retained and window matrices must be finite, symmetric
#' and have unit diagonals (tolerance \code{1e-6}). Without a
#' map, LD must use model coding. A map in \code{ld$alleles} or
#' \code{ld_alleles} requires model alleles even with \code{prealigned}.
#' The test applies the palindrome rule separately to the map and flips
#' both the row and column for each reversed dosage. GWAS alignment counts
#' precede LD filtering; \code{nSNP_used} counts the final set.
#'
#' \strong{Permutation coding.} Selected tests move signed weights in
#' model coding. Window tests require the training panel's counted allele
#' at every SNP, including those with zero weight. Use a fixed convention
#' across analyses. Recoding individual SNPs can change the permutation
#' P-value even when the observed Z is unchanged: a moved weight keeps
#' its sign at its destination.
#'
#' \strong{Window inputs.} Define eligible SNPs before testing, using
#' the training window, GWAS coverage and LD panel. The function can
#' check overlap but cannot detect omitted non-model SNPs.
#' Use the same coded allele for Z and LD at
#' each SNP. Supply \code{coded} and \code{other} vectors or an
#' \code{alleles} table to translate weights to that coding. Otherwise
#' use model coding at overlapping SNPs. Named vectors and matrix axes
#' must cover the same SNPs; unnamed inputs follow \code{snp} order.
#' If omitted, IDs come from Z names or LD dimnames. Retained nonzero SNPs
#' must be present with matching Z and LD after alignment (tolerance
#' \code{1e-6}). Sparse numeric Matrix inputs stay sparse outside the
#' model overlap. Missing or inconsistent windows yield \code{NA} for
#' \code{permute.P}; see \code{perm_status}. This also applies if window
#' coding would exclude a palindrome used in the observed test.
#'
#' \strong{Permutation inference.} Each placement uses its own LD variance.
#' Above \code{alpha}, \code{perm_status} is \code{"not_run"} and
#' \code{permute.P} is 1 for selected SNPs or NA for a window.
#' The two-sided tail includes ties (\code{perm_n_tie}). \code{perm_B}
#' counts valid placements; \code{perm_n_invalid} counts those excluded
#' for undefined or nonpositive variance. Above either the placement limit
#' or ten million matrix entries, the test samples placements and reports
#' Monte Carlo uncertainty in \code{perm_mc_se}. A seed from 0 through
#' 2147483647 preserves the caller's RNG state; NULL advances it.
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
                       perm_method = c("window", "selected"),
                       perm_seed = NULL,
                       window = NULL,
                       ld_alleles = NULL,
                       palindromic = c("nearest", "keep", "drop"),
                       prealigned = FALSE,
                       perm_exact_max = 10000L){
  .burden_test_one(mod = mod, ld_obj = .ld_extract(ld, ld_alleles),
                   gw = .gwas_table(sumStats, chr, pos, a1, a2, snpName, Z,
                                    beta, se, usePos),
                   win = .window_normalize(window), gene = gene,
                   sumStats = sumStats, chr = chr, pos = pos, a1 = a1, a2 = a2,
                   a1_mod = a1_mod, a2_mod = a2_mod, Z = Z, beta = beta,
                   se = se, featureName = featureName, R2cutoff = R2cutoff,
                   alpha = alpha, nperms = nperms, usePos = usePos,
                   perm_method = perm_method, perm_seed = perm_seed,
                   palindromic = palindromic, prealigned = prealigned,
                   perm_exact_max = perm_exact_max)
}

# Body of burdenTest(). ld_obj, gw and win are the .ld_extract(),
# .gwas_table() and .window_normalize() results: promises that
# burdenTest_all() shares, evaluated when a transcript first needs them.
.burden_test_one <- function(mod, ld_obj, gw, win, gene, sumStats, chr, pos,
                             a1, a2, a1_mod, a2_mod, Z, beta, se,
                             featureName, R2cutoff, alpha, nperms, usePos,
                             perm_method, perm_seed,
                             palindromic, prealigned, perm_exact_max) {

  perm_method <- match.arg(perm_method, c("window", "selected"))
  palindromic <- match.arg(palindromic, c("nearest", "keep", "drop"))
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
  # Check before R2 filtering can hide a second feature.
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

  has_mod_alleles <- .has_cols(mod, a1_mod, a2_mod)
  mod_allele_cols <- paste0("'", a1_mod %||% "a1_mod", "'/'",
                            a2_mod %||% "a2_mod", "'")
  if (!prealigned && !(has_mod_alleles && .has_cols(sumStats, a1, a2))) {
    stop("missing allele metadata: burdenTest needs the model's counted/other ",
         "alleles (columns ", mod_allele_cols, ") and the GWAS ",
         "effect/other alleles (columns '", if (is.null(a1)) "a1" else a1,
         "'/'", if (is.null(a2)) "a2" else a2, "') to harmonize alleles; ",
         "supply them or set prealigned = TRUE to assert the Z scores ",
         "already count the model's allele")
  }

  gw <- .prepared(gw)

  mod_chr_col <- .first_col(mod, c("Chromosome", chr, "Chr", "CHR", "chr"))
  mod_pos_col <- .first_col(mod, c("Position", pos, "BP", "Pos", "pos"))

  if ("R2" %in% colnames(mod) && nrow(mod) > 0) {
    r2 <- .as_numeric(mod$R2[1])
    if (!is.finite(r2) || r2 <= R2cutoff) {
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

  # Check duplicates only for keys in the model.
  gw <- gw[which(gw$key %in% mw$key), , drop = FALSE]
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
  # Keep model and GWAS positions apart: they may be on different builds.
  chr_m <- ifelse(is.na(d$chr), gw_m$chr, d$chr)
  d <- data.frame(key = d$key, Weight = d$Weight, counted = d$counted,
                  other_m = d$other_m, chr = chr_m,
                  pos = d$pos, pos_gwas = gw_m$pos,
                  Z = gw_m$Z, A1 = gw_m$A1, A2 = gw_m$A2, SE = gw_m$SE,
                  stringsAsFactors = FALSE)
  rm(gw_m)
  # Every model SNP can show which strand an LD or window coding uses, even
  # if it is missing from the GWAS.
  ref <- data.frame(key = mw$key, counted = mw$counted, other_m = mw$other_m,
                    chr = .norm_chr(ifelse(is.na(mw$chr), gw$chr[j], mw$chr)),
                    stringsAsFactors = FALSE)
  ref$pos <- .group_positions(ref$chr, mw$pos, gw$pos[j])
  unresolved <- character(0)

  ok <- is.finite(d$Weight)
  counts$n_invalid_weight <- sum(!ok); d <- d[ok, , drop = FALSE]

  # Only beta-based scores require valid standard errors.
  ok <- is.finite(d$Z) & (!is.null(Z) | (is.finite(d$SE) & d$SE > 0))
  counts$n_invalid_z <- sum(!ok); d <- d[ok, , drop = FALSE]

  if (prealigned) {
    d$sign <- rep(1, nrow(d))
    counts$n_aligned <- nrow(d)
  } else {
    valid_a <- function(a) a %in% c("A", "C", "G", "T")
    valid <- valid_a(d$counted) & valid_a(d$other_m) &
      valid_a(d$A1) & valid_a(d$A2) & d$counted != d$other_m & d$A1 != d$A2
    harm <- .harmonize_pairs(d$counted, d$other_m, d$A1, d$A2)
    compat <- valid & (harm$same | harm$comp)
    counts$n_allele_incompatible <- sum(!compat)
    d <- d[compat, , drop = FALSE]
    harm <- lapply(harm, function(x) x[compat])
    chr_g <- .norm_chr(d$chr)
    dp <- .palindrome_drops(palindromic, harm$pal, harm$comp, chr_g,
                            .group_positions(chr_g, d$pos, d$pos_gwas))
    counts$n_palindromic_dropped <- sum(dp$drop)
    unresolved <- d$key[dp$open]
    d <- d[!dp$drop, , drop = FALSE]
    harm <- lapply(harm, function(x) x[!dp$drop])
    d$sign <- harm$sign
    counts$n_aligned <- sum(harm$same & harm$sign > 0)
    counts$n_swapped <- sum(harm$same & harm$sign < 0)
    counts$n_complemented <- sum(harm$comp & harm$sign > 0)
    counts$n_complemented_swapped <- sum(harm$comp & harm$sign < 0)
  }

  ld_obj <- .prepared(ld_obj)
  if (!is.null(ld_obj$alleles) && !has_mod_alleles) {
    stop("LD allele coding was supplied but the model lacks allele columns ",
         mod_allele_cols, "; supply them, or pass LD already in model ",
         "coding without an allele map")
  }
  in_ld <- d$key %in% ld_obj$rows
  counts$n_not_in_ld <- sum(!in_ld); d <- d[in_ld, , drop = FALSE]
  sign_ld <- rep(1, nrow(d))
  if (nrow(d) > 0 && !is.null(ld_obj$alleles)) {
    la <- ld_obj$alleles[match(ref$key, ld_obj$alleles$SNP), , drop = FALSE]
    chk <- .coding_check(palindromic, la$coded, la$other, ref)
    i <- match(d$key, ref$key)
    bad <- is.na(chk$sign[i])
    pal_ld <- chk$drop[i]
    counts$n_ld_allele_mismatch <- sum(bad)
    counts$n_palindromic_dropped <- counts$n_palindromic_dropped + sum(pal_ld)
    unresolved <- c(unresolved, d$key[chk$open[i]])
    keep <- !bad & !pal_ld
    d <- d[keep, , drop = FALSE]
    sign_ld <- chk$sign[i][keep]
  }
  # Count each kept palindrome once, whichever source left it unresolved.
  counts$n_palindromic_unresolved <- sum(d$key %in% unresolved)

  if (nrow(d) == 0L) {
    return(untestable("no_usable_snps: no model SNP survived allele, GWAS and LD matching"))
  }

  R_used <- .ld_subset(ld_obj, d$key)
  if (any(abs(diag(R_used) - 1) > 1e-6)) {
    stop("LD must be a dosage correlation matrix with unit diagonal")
  }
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
                              ref = ref, palindromic = palindromic,
                              twas_z = twas_z,
                              p_val = p_val, alpha = alpha, nperms = nperms,
                              perm_method = perm_method, perm_seed = perm_seed,
                              win = win,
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
#' @param mod list, data frame or isotwas_model, transcript weights to convert.
#' @param featureName character, column name for the transcript ID.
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

#' Test all transcripts for association with a trait
#'
#' Run \code{\link{burdenTest}} for each transcript. The default
#' permutation test uses a shared cis training \code{window}. Supply it
#' to obtain permutation P-values, or request \code{perm_method = "selected"}.
#'
#' @param model isotwas_model or isotwas_result, fitted transcript models.
#' @param verbose logical, print progress for each transcript.
#' @inheritParams burdenTest
#' @return One row per transcript. Check \code{status} and \code{reason}
#'   for errors or untestable transcripts.
#' @details For models from \code{\link{compute_isotwas}}, match each
#'   transcript's weight table to the training SNPs and add the counted
#'   and other alleles. For large inputs, subset GWAS rows to the union
#'   of model SNPs first. Supply the full training window separately.
#'   Before calling \code{\link{p_screen}}, record excluded transcripts
#'   and keep only successful rows with finite P-values.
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
                           perm_method = c("window", "selected"),
                           perm_seed = NULL,
                           window = NULL,
                           ld_alleles = NULL,
                           palindromic = c("nearest", "keep", "drop"),
                           prealigned = FALSE,
                           perm_exact_max = 10000L) {

  perm_method <- match.arg(perm_method)
  if (inherits(model, 'isotwas_result')) {
    transcripts <- model$best_models$transcripts
  } else if (inherits(model, 'isotwas_model')) {
    transcripts <- model$transcripts
  } else {
    stop('model must be an isotwas_model or isotwas_result object')
  }

  # Each is prepared at most once, when a transcript first needs it. Errors are
  # kept as values, so every transcript that needs the input reports them.
  delayedAssign("ld_obj", tryCatch(.ld_extract(ld, ld_alleles),
                                   error = identity))
  delayedAssign("gw", tryCatch(
    .gwas_table(sumStats, chr, pos, a1, a2, snpName, Z, beta, se, usePos),
    error = identity))
  delayedAssign("win", .window_normalize(window))
  tx_names <- names(transcripts)
  results_list <- list()
  for (i in seq_along(tx_names)) {
    tx_name <- tx_names[i]
    if (verbose) cat(sprintf("Testing %s (%d/%d)\n", tx_name, i, length(tx_names)))
    result <- tryCatch({
      .burden_test_one(
        mod = transcripts[[tx_name]], ld_obj = ld_obj, gw = gw, win = win,
        gene = gene, sumStats = sumStats, chr = chr, pos = pos, a1 = a1,
        a2 = a2, a1_mod = a1_mod, a2_mod = a2_mod, Z = Z, beta = beta,
        se = se, featureName = featureName, R2cutoff = R2cutoff,
        alpha = alpha, nperms = nperms, usePos = usePos,
        perm_method = perm_method, perm_seed = perm_seed,
        palindromic = palindromic, prealigned = prealigned,
        perm_exact_max = perm_exact_max)
    }, error = function(e) {
      .burden_row(gene = gene, feature = tx_name, status = "error",
                  reason = e$message, perm_method = perm_method)
    })
    if (is.character(result)) {
      result <- .burden_row(gene = gene, feature = tx_name,
                            status = "untestable", reason = result,
                            perm_method = perm_method)
    }
    results_list[[tx_name]] <- result
  }
  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL
  results_df
}
