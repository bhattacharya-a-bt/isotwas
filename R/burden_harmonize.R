#' Allele harmonization and LD helpers for burdenTest()
#'
#' Internal helpers implementing counted-allele matching, strand
#' harmonization, the palindromic-SNP policy and LD allele orientation for
#' the weighted burden test.
#'
#' @noRd
NULL

# Numeric coercion through character for factors: as.numeric(factor(...))
# uses level codes (1, 2, ...), which would silently corrupt e.g. a factor
# Z/weight/position column from a table read with stringsAsFactors. Names
# are preserved (window Z reordering matches on them afterwards).
.as_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}

.first_col <- function(df, candidates) {
  candidates <- candidates[!is.null(candidates)]
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit)) hit[1] else NULL
}

# SNP keys from already-extracted id/chr/pos vectors. Under usePos the
# chromosome label is used verbatim (trimmed only), so model, GWAS and LD
# names must agree on it exactly; chr-prefix differences still group
# together for the palindrome rule via .norm_chr().
.burden_keys <- function(chr_v, pos_v, snp_v, usePos, label) {
  if (usePos) {
    if (is.null(chr_v) || is.null(pos_v)) {
      stop(label, ": usePos = TRUE needs chromosome and position columns ",
           "(pass chr=/pos= for sumStats; the model needs Chromosome/Position)")
    }
    paste(trimws(as.character(chr_v)), pos_v, sep = ":")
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
    if (!all(out$coded[rows] == out$coded[rows[1]]) ||
        !all(out$other[rows] == out$other[rows[1]])) {
      stop("LD allele map: conflicting duplicate rows for SNP '", k, "'")
    }
  }
  out[!duplicated(out$SNP), , drop = FALSE]
}

.ld_extract <- function(ld, ld_alleles, keep = NULL) {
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
  # A sparse Matrix panel is subset to the candidate SNPs before it is
  # densified, so a genome-wide panel never materializes in full. Each axis
  # is matched by name, so independently permuted axes stay aligned.
  if (inherits(R, "Matrix") && !is.null(keep) &&
      !is.null(rownames(R)) && !is.null(colnames(R))) {
    dimnames(R) <- list(trimws(rownames(R)), trimws(colnames(R)))
    if (setequal(rownames(R), colnames(R))) {
      ir <- match(keep, rownames(R)); ir <- ir[!is.na(ir)]
      ic <- match(keep, colnames(R)); ic <- ic[!is.na(ic)]
      R <- R[ir, ic, drop = FALSE]
    }
  }
  R <- as.matrix(R)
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
  dimnames(R) <- list(rn, cn)
  if (!identical(rn, cn)) {
    if (setequal(rn, cn)) {
      R <- R[, rn, drop = FALSE]
    } else {
      stop("LD matrix rownames and colnames must name the same SNPs")
    }
  }
  storage.mode(R) <- "double"
  if (any(!is.finite(R))) stop("LD matrix contains non-finite values")
  list(R = R, alleles = alleles)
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
