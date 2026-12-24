#' Allele harmonization and LD helpers for burdenTest()
#'
#' Internal helpers implementing counted-allele matching, strand
#' harmonization, the palindromic-SNP policy and LD allele orientation for
#' the weighted burden test.
#'
#' @noRd
NULL

# Read factor labels, preserving names for window alignment.
.as_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}

.first_col <- function(df, candidates) {
  candidates <- candidates[!is.null(candidates)]
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit)) hit[1] else NULL
}

.has_cols <- function(df, a, b) {
  !is.null(a) && !is.null(b) && a %in% colnames(df) && b %in% colnames(df)
}

# Positions as text, independent of scipen: 1000000, never 1e+06. Nonintegers
# keep enough digits that they cannot round onto a neighbouring integer.
.format_pos <- function(x) {
  x <- .as_numeric(x)
  out <- sprintf("%.15g", x)
  inexact <- is.finite(x) & .as_numeric(out) != x
  out[inexact] <- sprintf("%.17g", x[inexact])
  whole <- is.finite(x) & x == floor(x)
  out[whole] <- sprintf("%.0f", x[whole])
  out
}

# Only palindrome grouping ignores the chr prefix.
.burden_keys <- function(chr_v, pos_v, snp_v, usePos, label) {
  if (usePos) {
    if (is.null(chr_v) || is.null(pos_v)) {
      stop(label, ": usePos = TRUE needs chromosome and position columns ",
           "(pass chr=/pos= for sumStats; the model needs Chromosome/Position)")
    }
    paste(trimws(as.character(chr_v)), .format_pos(pos_v), sep = ":")
  } else {
    trimws(as.character(snp_v))
  }
}

# Chromosome label for grouping: "chr1"/"CHR1"/"1" are one chromosome;
# missing labels group as "all".
.norm_chr <- function(x) {
  y <- sub("^chr", "", trimws(as.character(x)), ignore.case = TRUE)
  y[is.na(y) | !nzchar(y)] <- "all"
  y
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
                 (!is.na(a) & !is.na(b) & (a == b | abs(a - b) <= 1e-12))))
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

# Complement first, then sign by counted allele. For palindromes use letters.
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

# One coordinate source per chromosome group: model positions if it has any,
# otherwise GWAS positions. The two may be on different builds.
.group_positions <- function(chr, pos_model, pos_gwas) {
  has_model <- chr %in% chr[is.finite(pos_model)]
  ifelse(has_model, pos_model, pos_gwas)
}

.palindrome_drops <- function(policy, pal, comp, chr, pos) {
  cand <- which(pal)
  drop <- rep(FALSE, length(pal))
  open <- drop  # kept without any strand evidence
  result <- function() list(drop = drop, unresolved = sum(open), open = open)
  if (!length(cand) || policy == "keep") return(result())
  if (policy == "drop") { drop[cand] <- TRUE; return(result()) }
  known_all <- which(!pal)
  for (g in unique(chr[cand])) {
    cg <- cand[chr[cand] == g]
    kg <- known_all[chr[known_all] == g]
    if (!length(kg)) { open[cg] <- TRUE; next }
    kn <- kg[is.finite(pos[kg])]
    placed <- is.finite(pos[cg]) & length(kn) > 0L
    near <- cg[placed]; rest <- cg[!placed]
    if (length(near)) {
      # One flag per position: any complemented SNP there counts.
      kp <- sort(unique(pos[kn])); kf <- kp %in% pos[kn[comp[kn]]]
      l <- findInterval(pos[near], kp)
      left <- l >= 1L & kf[pmax(l, 1L)]
      right <- l < length(kp) & kf[pmin(l + 1L, length(kp))]
      drop[near] <- left | right
    }
    if (length(rest)) {
      # No positional evidence: use the majority strand of the whole group.
      frac <- mean(comp[kg])
      if (frac > 0.5) drop[rest] <- TRUE
      if (frac == 0.5) open[rest] <- TRUE
    }
  }
  result()
}

# Infer strand separately for each coding map. Only matched pairs give evidence.
.coding_check <- function(policy, coded, other, ref) {
  sign <- .allele_sign_to_counted(coded, other, ref$counted, ref$other_m)
  drop <- open <- rep(FALSE, length(sign))
  ok <- which(!is.na(sign))
  harm <- .harmonize_pairs(ref$counted[ok], ref$other_m[ok],
                           coded[ok], other[ok])
  dp <- .palindrome_drops(policy, harm$pal, harm$comp, ref$chr[ok], ref$pos[ok])
  drop[ok] <- dp$drop; open[ok] <- dp$open
  list(sign = sign, drop = drop, open = open)
}

.norm_ld_alleles <- function(al) {
  if (is.null(al)) return(NULL)
  coded_col <- .first_col(al, c("coded", "A1", "CAL", "a1"))
  other_col <- .first_col(al, c("other", "A2", "OTH", "a2"))
  if (is.null(coded_col) || is.null(other_col) ||
      !("SNP" %in% colnames(al))) {
    stop("LD allele map needs SNP and coded/other (or A1/A2) columns")
  }
  out <- data.frame(SNP = trimws(as.character(al$SNP)),
                    coded = toupper(trimws(as.character(al[[coded_col]]))),
                    other = toupper(trimws(as.character(al[[other_col]]))),
                    stringsAsFactors = FALSE)
  if (anyNA(out$SNP) || any(!nzchar(out$SNP))) {
    stop("LD allele map contains missing or empty SNP keys")
  }
  dup <- unique(out$SNP[duplicated(out$SNP)])
  for (k in dup) {
    rows <- which(out$SNP == k)
    if (length(unique(out$coded[rows])) > 1L ||
        length(unique(out$other[rows])) > 1L) {
      stop("LD allele map: conflicting duplicate rows for SNP '", k, "'")
    }
  }
  out[!duplicated(out$SNP), , drop = FALSE]
}

# A shared input, or the error kept in its place when preparing it failed.
.prepared <- function(x) if (inherits(x, "error")) stop(x) else x

# GWAS columns under fixed names, for rows with a usable key. Duplicate keys
# stay: they matter only for SNPs in a model.
.gwas_table <- function(sumStats, chr, pos, a1, a2, snpName, Z, beta, se,
                        usePos) {
  if (!usePos && !(snpName %in% colnames(sumStats))) {
    stop("sumStats has no SNP id column '", snpName, "'")
  }
  if (usePos && !.has_cols(sumStats, chr, pos)) {
    stop("sumStats: usePos = TRUE needs chromosome and position columns ",
         "(pass chr=/pos= naming them)")
  }
  # Read by name to avoid collisions with an existing Z column.
  read <- function(col, convert, missing) {
    if (!is.null(col) && col %in% colnames(sumStats)) convert(sumStats[[col]])
    else rep(missing, nrow(sumStats))
  }
  allele <- function(x) toupper(trimws(as.character(x)))
  has_alleles <- .has_cols(sumStats, a1, a2)
  if (!is.null(Z)) {
    if (!(Z %in% colnames(sumStats))) stop("sumStats has no Z column '", Z, "'")
    gw_z <- .as_numeric(sumStats[[Z]])
    gw_se <- rep(NA_real_, nrow(sumStats))
  } else {
    if (!.has_cols(sumStats, beta, se)) {
      stop("sumStats needs beta and SE columns '", beta, "'/'", se, "'")
    }
    gw_se <- .as_numeric(sumStats[[se]])
    gw_z <- .as_numeric(sumStats[[beta]]) /
      ifelse(is.finite(gw_se) & gw_se > 0, gw_se, NA_real_)
  }
  gw_chr <- read(chr, as.character, NA_character_)
  gw_pos <- read(pos, .as_numeric, NA_real_)
  gw <- data.frame(
    key = .burden_keys(gw_chr, gw_pos, if (!usePos) sumStats[[snpName]],
                       usePos, "sumStats"),
    Z = gw_z,
    A1 = read(if (has_alleles) a1, allele, NA_character_),
    A2 = read(if (has_alleles) a2, allele, NA_character_),
    SE = gw_se, chr = gw_chr, pos = gw_pos, stringsAsFactors = FALSE)
  ok <- if (usePos)
    !is.na(gw$chr) & nzchar(trimws(gw$chr)) & is.finite(gw$pos)
  else !is.na(gw$key) & nzchar(gw$key)
  gw[ok, , drop = FALSE]
}

# Validate the names of the whole panel; .ld_subset() reads the values.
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
  if (!inherits(R, "Matrix")) R <- as.matrix(R)
  if (nrow(R) != ncol(R)) stop("LD matrix must be square")
  rn <- rownames(R); cn <- colnames(R)
  if (is.null(rn) || is.null(cn)) {
    stop("LD matrix must have SNP rownames and colnames")
  }
  rn <- trimws(rn); cn <- trimws(cn)
  if (anyNA(rn) || anyNA(cn) || any(!nzchar(rn)) || any(!nzchar(cn))) {
    stop("LD matrix SNP names must be non-missing and non-empty")
  }
  if (anyDuplicated(rn) || anyDuplicated(cn)) {
    stop("LD matrix has duplicated SNP names")
  }
  if (!setequal(rn, cn)) {
    stop("LD matrix rownames and colnames must name the same SNPs")
  }
  list(R = R, rows = rn, cols = cn, alleles = alleles)
}

# Dense LD for the SNPs in ids. Only these entries must be finite.
.ld_subset <- function(ld_obj, ids) {
  R <- as.matrix(ld_obj$R[match(ids, ld_obj$rows), match(ids, ld_obj$cols),
                          drop = FALSE])
  dimnames(R) <- list(ids, ids)
  storage.mode(R) <- "double"
  if (any(!is.finite(R))) {
    stop("LD matrix contains non-finite values for the retained SNPs")
  }
  R
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

.burden_row <- function(gene, feature, status, reason, z = NA_real_,
                        p = NA_real_, permute_p = NA_real_,
                        top_snp = NA_character_, top_snp_p = NA_real_,
                        perm_method = "window", perm_status = NA_character_,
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
