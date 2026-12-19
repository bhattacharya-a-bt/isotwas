#' Permutation helpers for burdenTest()
#'
#' Internal helpers implementing the "selected" and full cis training-window
#' permutation nulls: ordered placements of the model weights, per-placement
#' LD variance, inclusive exceedance/tie counting and window validation.
#'
#' @noRd
NULL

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

# Exact enumeration only when the placement count is within perm_exact_max
# and the placement matrix stays small (k * placements entries); larger
# requests fall back to Monte Carlo draws, reported as "random".
.exact_feasible <- function(N, k, perm_exact_max) {
  lp <- .log_placements(N, k)
  is.finite(lp) && lp <= log(perm_exact_max) && k * exp(lp) <= 1e7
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
  z_num <- tryCatch(suppressWarnings(as.numeric(z_in)),
                    error = function(e) NULL)
  if (is.null(z_num)) return(invalid)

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
    if (.exact_feasible(n, n, perm_exact_max)) {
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
  if (.exact_feasible(N, k, perm_exact_max)) {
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
