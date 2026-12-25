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

# Stop at the memory cap. Integer-valued products avoid log rounding at equality.
.exact_feasible <- function(N, k, perm_exact_max) {
  if (k < 1L || k > N) return(FALSE)
  count <- 1
  for (i in seq_len(k)) {
    count <- count * (N - i + 1)
    if (count > perm_exact_max || k * count > 1e7) return(FALSE)
  }
  TRUE
}

# Burden t for the placements in idx (k x B): numerator w'z[idx], variance
# recomputed per draw as w' R[idx, idx] w. Matrix products cost N^2 per draw
# against k^2 slower element reads, so they win once weights fill the window.
.placement_stats <- function(w, idx, z, R, dense = 4 * length(w) >= length(z)) {
  s <- if (dense) .placement_products(w, idx, z, R)
       else .placement_gather(w, idx, z, R)
  t <- rep(NA_real_, ncol(idx))
  ok <- is.finite(s$quad) & s$quad > 0
  t[ok] <- s$numer[ok] / sqrt(s$quad[ok])
  t
}

# Read only the LD entries that each placement uses.
.placement_gather <- function(w, idx, z, R) {
  k <- length(w); B <- ncol(idx); N <- length(z)
  zm <- matrix(z[as.vector(idx)], k, B)
  quad <- numeric(B)
  lin <- (idx - 1) * as.numeric(N)  # double: N^2 can exceed integer range
  for (i in seq_len(k)) {
    vals <- matrix(R[as.vector(lin) + rep(idx[i, ], each = k)], k, B)
    quad <- quad + w[i] * colSums(vals * w)
  }
  list(numer = colSums(zm * w), quad = quad)
}

# Placed weights as the columns of W, at most max_cells entries at a time
# (always at least one placement).
.placement_products <- function(w, idx, z, R, max_cells = 2e6) {
  k <- length(w); B <- ncol(idx); N <- length(z)
  numer <- quad <- numeric(B)
  step <- max(1, floor(max_cells / N))
  for (from in seq(1, B, by = step)) {
    b <- from:min(B, from + step - 1)
    W <- matrix(0, N, length(b))
    W[as.vector(idx[, b]) + rep((seq_along(b) - 1) * N, each = k)] <- w
    numer[b] <- crossprod(z, W)
    quad[b] <- colSums(W * as.matrix(R %*% W))
  }
  list(numer = numer, quad = quad)
}

.with_perm_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  .with_saved_rng({
    set.seed(seed)
    expr
  })
}

# Count ties in the tail and exclude undefined statistics.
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

# isSymmetric(tol) for a finite sparse matrix: as in all.equal(), the mean
# difference is taken over the differing entries only, so size cannot hide it.
.sparse_symmetric <- function(R, tol) {
  D <- Matrix::drop0(R - Matrix::t(R))
  xy <- sum(abs(D))
  if (xy == 0) return(TRUE)
  xn <- sum(abs(R * (D != 0)))
  n <- sum(D != 0)
  if (xn / n > tol) xy / xn <= tol else xy / n <= tol
}

# Validate and reorder a window input to a single SNP order. Named inputs
# (names of z, each dimnamed axis of R, named coded/other) must name exactly
# the window SNPs and are reordered by name; an unnamed R axis is taken to
# be in snp order. Returns list(status="ok", snp, z, R, coded, other) or
# list(status=) saying why there is no usable window. Sparse R stays sparse.
.window_normalize <- function(window) {
  if (is.null(window)) return(list(status = "window_unavailable"))
  invalid <- list(status = "window_invalid")
  if (!is.list(window) && !is.environment(window)) return(invalid)
  snp_in <- window$snp %||% window$SNP
  z_in <- window$z %||% window$Z
  R_in <- window$R %||% window$ld
  if (is.null(z_in) || is.null(R_in)) return(invalid)
  trim_ids <- function(x) if (is.null(x)) NULL else trimws(as.character(x))
  z_names <- trim_ids(names(z_in))
  sparse <- inherits(R_in, "sparseMatrix")
  if (sparse) {
    # Numeric classes only, as for dense input; drop0() gives column storage.
    if (!inherits(R_in, "dMatrix") || !all(is.finite(R_in@x))) return(invalid)
    R_mat <- Matrix::drop0(R_in)
  } else {
    R_mat <- tryCatch(as.matrix(R_in), error = function(e) NULL)
    if (is.null(R_mat) || !is.numeric(R_mat)) return(invalid)
  }
  R_rows <- trim_ids(rownames(R_mat)); R_cols <- trim_ids(colnames(R_mat))
  z_num <- tryCatch(.as_numeric(z_in),
                    error = function(e) NULL)
  if (is.null(z_num)) return(invalid)

  valid_ids <- function(x) {
    !is.null(x) && length(x) > 0 && !anyNA(x) && all(nzchar(x)) &&
      !anyDuplicated(x)
  }
  # SNP order: explicit snp, else z names, else a named R axis.
  if (!is.null(snp_in)) {
    snp <- trim_ids(snp_in)
    if (!valid_ids(snp)) return(invalid)
  } else if (valid_ids(z_names)) {
    snp <- z_names
  } else if (valid_ids(R_rows)) {
    snp <- R_rows
  } else if (valid_ids(R_cols)) {
    snp <- R_cols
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
    if (identical(idx, seq_len(N))) return(M)  # Preserve symmetric storage.
    if (rows) M[idx, , drop = FALSE] else M[, idx, drop = FALSE]
  }
  R_mat <- reorder_axis(R_mat, R_rows, TRUE)
  if (is.null(R_mat)) return(invalid)
  R_mat <- reorder_axis(R_mat, R_cols, FALSE)
  if (is.null(R_mat)) return(invalid)
  dimnames(R_mat) <- list(snp, snp)
  if (any(!is.finite(z_num))) return(invalid)
  if (!isTRUE(all(abs(Matrix::diag(R_mat) - 1) <= 1e-6))) return(invalid)
  if (sparse) {
    if (!.sparse_symmetric(R_mat, tol = 1e-6)) return(invalid)
  } else {
    if (any(!is.finite(R_mat)) || !isSymmetric(R_mat, tol = 1e-6)) {
      return(invalid)
    }
    storage.mode(R_mat) <- "double"
  }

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
      nm <- trim_ids(names(v))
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

# ref holds the model alleles and coordinates used by .coding_check(). win is
# a .window_normalize() result, left unevaluated unless the window is needed.
.burden_permutation <- function(w, z, R, snp, ref, palindromic, twas_z,
                                p_val, alpha,
                                nperms, perm_method, perm_seed, win,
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
  if (!identical(win$status, "ok")) { out$status <- win$status; return(out) }
  nz <- w != 0
  k <- sum(nz)
  if (k == 0L || length(win$snp) < k) {
    out$status <- "window_invalid"; return(out)
  }
  obs <- match(snp[nz], win$snp)
  if (anyNA(obs)) { out$status <- "window_missing_model_snp"; return(out) }
  out$window_n <- as.integer(length(win$snp))

  # Compare overlap in model coding; permute weights in window coding.
  if (!is.null(win$coded)) {
    # The observed test is fixed by now, so a palindrome that this coding
    # would exclude invalidates the window instead of dropping the SNP.
    m <- match(ref$key, win$snp)
    chk <- .coding_check(palindromic, win$coded[m], win$other[m], ref)
    i <- match(snp[nz], ref$key)
    sgn <- chk$sign[i]
    if (anyNA(sgn) || any(chk$drop[i])) {
      out$status <- "window_invalid"; return(out)
    }
  } else {
    sgn <- rep(1L, k)
  }
  w_place <- w[nz] * sgn
  tol_ok <- function(a, b) all(abs(a - b) <= 1e-6 * (1 + abs(b)))
  z_overlap <- win$z[obs] * sgn
  R_overlap <- as.matrix(win$R[obs, obs, drop = FALSE]) * outer(sgn, sgn)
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
