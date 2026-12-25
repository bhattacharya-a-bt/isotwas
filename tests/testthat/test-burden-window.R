# Window permutation in burdenTest(): weights are placed on a full training
# window, the LD variance is recomputed for every placement, ties count, and
# an unavailable/incomplete window never falls back to the selected null.

win_mod <- bmod(c("rs1", "rs2"), c(1, 1), c("A", "A"), c("C", "C"))
win_ss <- bgwas(c("rs1", "rs2"), c("A", "A"), c("C", "C"), c(3, 1))
win_snps <- paste0("rs", 1:6)
win_z <- c(3, 1, 2.5, -2, 0.5, 1.5)
# signed equicorrelation LD (PSD), with some negative off-diagonals
win_R <- {
  R <- matrix(0.3, 6, 6); diag(R) <- 1
  D <- diag(c(1, 1, -1, 1, -1, 1)); R <- D %*% R %*% D
  dimnames(R) <- list(win_snps, win_snps); R
}
win_obj <- list(snp = win_snps, z = win_z, R = win_R)

run_win <- function(window, ...) {
  burdenTest(win_mod, win_R[c("rs1", "rs2"), c("rs1", "rs2")], "G", win_ss,
             a1 = "A1", a2 = "A2", Z = "Z", alpha = 1,
             perm_method = "window", window = window, ...)
}

# Independent brute-force reference for the window null.
brute_window_p <- function(w, obs, z, R) {
  k <- length(w); N <- length(z)
  g <- expand.grid(rep(list(seq_len(N)), k))
  g <- g[apply(g, 1, function(r) length(unique(r)) == k), , drop = FALSE]
  stat <- function(idx) {
    v <- w %*% z[idx] / sqrt(as.numeric(t(w) %*% R[idx, idx, drop = FALSE] %*% w))
    as.numeric(v)
  }
  t_ref <- stat(obs)
  tp <- apply(g, 1, function(r) stat(as.integer(r)))
  mean(abs(tp) >= abs(t_ref) * (1 - 1e-10))
}

test_that("the full window is the default null in both functions", {
  tx <- create_transcript_model("tx1", win_mod[c("SNP", "Weight", "ALT", "REF")],
                                .5, .01, c(1, 1))
  model <- create_isotwas_model("test", list(tx1 = tx), n_samples = 2,
                                n_snps = 2)
  for (f in list(burdenTest, burdenTest_all)) {
    expect_equal(eval(formals(f)$perm_method), c("window", "selected"))
    m <- if (identical(f, burdenTest)) win_mod else model
    run <- function(..., alpha = 1) f(m, win_R[1:2, 1:2], "G", win_ss,
                                      a1 = "A1", a2 = "A2", Z = "Z",
                                      alpha = alpha, ...)
    r <- run(window = win_obj)
    expect_equal(r$perm_method, "window")
    expect_equal(r$perm_status, "window_exact")
    expect_equal(r$permute.P, brute_window_p(c(1, 1), 1:2, win_z, win_R))
    expect_equal(r, run(window = win_obj, perm_method = "window"))
    # No window, or an unusable one: NA with a status, never "selected".
    bad <- win_obj; bad$z <- bad$z[-1]
    failed <- list(window_unavailable = run(), window_invalid = run(window = bad))
    for (status in names(failed)) {
      r <- failed[[status]]
      expect_equal(r$status, "ok"); expect_false(is.na(r$Z))
      expect_equal(r$perm_method, "window")
      expect_equal(r$perm_status, status)
      expect_true(is.na(r$permute.P)); expect_true(is.na(r$perm_B))
    }
    # The alpha gate comes first, whether or not a window was given.
    for (r in list(run(alpha = 0), run(alpha = 0, window = win_obj))) {
      expect_equal(r$perm_status, "not_run"); expect_true(is.na(r$permute.P))
    }
    r <- run(perm_method = "selected")
    expect_equal(r$perm_method, "selected"); expect_equal(r$perm_status, "exact")
  }
  expect_equal(.burden_row("G", "tx", "error", "")$perm_method, "window")
})

test_that("gathered and product placements both match direct evaluation", {
  skip_if_not_installed("Matrix")
  N <- 12L
  s <- rep(c(1, -1, 1), length.out = N)
  R <- .6^abs(outer(1:N, 1:N, "-")) * outer(s, s)  # signed LD
  z <- sin(1:N) * 3
  direct <- function(w, idx, R) apply(idx, 2, function(i) {
    q <- sum(w * (R[i, i, drop = FALSE] %*% w))
    if (is.finite(q) && q > 0) sum(w * z[i]) / sqrt(q) else NA_real_
  })
  # Impossible LD with the first SNP makes some placements invalid.
  Ri <- R; Ri[1, -1] <- Ri[-1, 1] <- 3
  for (k in c(1L, 2L, 5L, N)) {
    w <- (-1)^(1:k) * (1:k) / k
    idx <- .with_perm_seed(k, matrix(replicate(40, sample.int(N, k)), k))
    for (M in list(R, Ri)) {
      want <- direct(w, idx, M)
      if (k == 5L) expect_equal(anyNA(want), identical(M, Ri))
      for (form in list(M, Matrix::Matrix(M, sparse = TRUE))) {
        for (dense in c(TRUE, FALSE)) {
          got <- .placement_stats(w, idx, z, form, dense = dense)
          expect_equal(got, want, tolerance = 1e-12)
          expect_equal(.perm_count_stats(got, want[!is.na(want)][1]),
                       .perm_count_stats(want, want[!is.na(want)][1]))
        }
        # One placement per batch, uneven batches and a single batch.
        whole <- .placement_products(w, idx, z, form)
        for (cells in c(1, 7 * N, 40 * N)) {
          expect_equal(.placement_products(w, idx, z, form, cells), whole)
        }
      }
    }
  }
})

test_that("placement strategy follows model density and keeps seeded draws", {
  used <- character(0)
  gather <- .placement_gather; products <- .placement_products
  local_mocked_bindings(
    .placement_gather = function(...) {
      used <<- c(used, "gather"); gather(...)
    },
    .placement_products = function(...) {
      used <<- c(used, "products"); products(...)
    })
  N <- 40L; z <- cos(1:N) * 2; R <- .5^abs(outer(1:N, 1:N, "-"))
  for (k in c(9L, 10L, N)) {
    used <- character(0)
    w <- seq_len(k) / k
    count <- function(seed) .random_perm_count(w, z, R, N, k, 60L, 1, seed)
    a <- count(5)
    expect_equal(unique(used), if (k < 10L) "gather" else "products")
    expect_equal(count(5), a)
    idx <- .with_perm_seed(5, vapply(1:60, function(i) sample.int(N, k),
                                     integer(k)))
    for (f in list(gather, products)) {
      s <- f(w, idx, z, R)
      expect_equal(.perm_count_stats(s$numer / sqrt(s$quad), 1), a)
    }
  }
})

test_that("exact enumeration includes the placement limit", {
  expect_true(.exact_feasible(10000L, 1L, 10000L))
  expect_true(.exact_feasible(7L, 3L, 210L))
  expect_false(.exact_feasible(7L, 3L, 209L))
  expect_false(.exact_feasible(1000L, 3L, 1e9))
})

test_that("window permutation places a 2-SNP model on a 6-SNP window exactly", {
  ld <- win_R[c("rs1", "rs2"), c("rs1", "rs2")]
  r <- burdenTest(win_mod, ld, "G", win_ss, a1 = "A1", a2 = "A2", Z = "Z",
                  alpha = 1, perm_method = "window", window = win_obj)
  expect_equal(r$status, "ok")
  expect_equal(r$perm_method, "window")
  expect_equal(r$perm_status, "window_exact")
  expect_equal(r$perm_window_n, 6L)
  expect_equal(r$perm_B, 30L)
  expect_equal(r$Z, sum(win_z[1:2]) / sqrt(as.numeric(t(c(1, 1)) %*% ld %*% c(1, 1))))
  expect_equal(r$permute.P, brute_window_p(c(1, 1), c(1, 2), win_z, win_R))
})

test_that("missing window coverage is explicit and never falls back", {
  ld <- win_R[c("rs1", "rs2"), c("rs1", "rs2")]
  run <- function(window) burdenTest(win_mod, ld, "G", win_ss, a1 = "A1",
           a2 = "A2", Z = "Z", alpha = 1, perm_method = "window",
           window = window)
  missing_snp <- list(snp = win_snps[-2], z = win_z[-2],
                      R = win_R[win_snps[-2], win_snps[-2]])
  r <- run(missing_snp)
  expect_true(is.na(r$permute.P))
  expect_equal(r$perm_status, "window_missing_model_snp")
  expect_equal(r$perm_method, "window")
  expect_false(is.na(r$Z))  # primary statistic is still reported
  expect_equal(run(NULL)$perm_status, "window_unavailable")
  bad <- list(snp = win_snps, z = win_z[-1], R = win_R)
  expect_equal(run(bad)$perm_status, "window_invalid")
})

test_that("window draws are reproducible under perm_seed and report the seed", {
  ld <- win_R[c("rs1", "rs2"), c("rs1", "rs2")]
  run <- function(seed) burdenTest(win_mod, ld, "G", win_ss, a1 = "A1",
           a2 = "A2", Z = "Z", alpha = 1, nperms = 99, perm_exact_max = 0L,
           perm_method = "window", perm_seed = seed, window = win_obj)
  a <- run(42); b <- run(42)
  expect_equal(a$permute.P, b$permute.P)
  expect_equal(a$perm_status, "window_random")
  expect_equal(a$perm_B, 99L); expect_equal(a$perm_seed, 42L)
  expect_true(a$perm_mc_se > 0)
})

test_that("window coding supplied by the caller is honoured (signed LD)", {
  ld <- win_R[c("rs1", "rs2"), c("rs1", "rs2")]
  # Recode every window SNP to its other allele: z negates, R is unchanged
  # (D = -I), and the weights reorient to the new coding, so the window
  # P-value is invariant.
  flipped <- list(snp = win_snps, z = -win_z, R = win_R,
                  coded = rep("C", 6), other = rep("A", 6))
  r1 <- burdenTest(win_mod, ld, "G", win_ss, a1 = "A1", a2 = "A2", Z = "Z",
                   alpha = 1, perm_method = "window", window = win_obj)
  r2 <- burdenTest(win_mod, ld, "G", win_ss, a1 = "A1", a2 = "A2", Z = "Z",
                   alpha = 1, perm_method = "window", window = flipped)
  expect_equal(r2$permute.P, r1$permute.P)

  # Recode only rs1: its z and R row/column flip, and the weight originating
  # at rs1 flips with it. Brute-force reference on the transformed inputs.
  D <- diag(c(-1, 1, 1, 1, 1, 1))
  recoded <- list(snp = win_snps, z = as.numeric(D %*% win_z),
                  R = D %*% win_R %*% D,
                  coded = c("C", rep("A", 5)), other = c("A", rep("C", 5)))
  r3 <- burdenTest(win_mod, ld, "G", win_ss, a1 = "A1", a2 = "A2", Z = "Z",
                   alpha = 1, perm_method = "window", window = recoded)
  expect_equal(r3$permute.P,
               brute_window_p(c(-1, 1), c(1, 2), recoded$z, recoded$R))
})

test_that("signed placements depend on the chosen coding, even for an unused SNP", {
  ids <- c("a", "b", "c")
  ss <- bgwas(ids, "A", "C", c(1, 3, 2))
  ld <- bld(ids)
  m <- bmod(ids, 1:3, "A", "C")
  alt <- m
  alt$ALT[3] <- "C"; alt$REF[3] <- "A"; alt$Weight[3] <- -3
  selected <- run_burden(m, ss, ld, perm_method = "selected")
  recoded <- run_burden(alt, ss, ld, perm_method = "selected")
  expect_equal(selected$Z, recoded$Z)
  expect_equal(c(selected$permute.P, recoded$permute.P), c(3, 1) / 6)

  window_test <- function(model, z) {
    win <- list(snp = ids, z = z, R = ld, coded = model$ALT, other = model$REF)
    run_burden(m[1:2, ], ss, ld, perm_method = "window", window = win)
  }
  original <- window_test(m, ss$Z)
  flipped <- window_test(alt, c(1, 3, -2))
  expect_equal(original$Z, flipped$Z)
  expect_equal(c(original$permute.P, flipped$permute.P), c(3, 1) / 6)
})

# Brute-force counts over placements with valid variance.
brute_window_stats <- function(w, obs, z, R) {
  k <- length(w); N <- length(z)
  g <- expand.grid(rep(list(seq_len(N)), k))
  g <- g[apply(g, 1, function(r) length(unique(r)) == k), , drop = FALSE]
  stat <- function(idx) {
    q <- as.numeric(t(w) %*% R[idx, idx, drop = FALSE] %*% w)
    if (!is.finite(q) || q <= 0) NA_real_
    else as.numeric(w %*% z[idx]) / sqrt(q)
  }
  t_ref <- stat(obs)
  tp <- apply(g, 1, function(r) stat(as.integer(r)))
  valid <- is.finite(tp); a <- abs(tp[valid]); thr <- abs(t_ref)
  ge <- a >= thr * (1 - 1e-10)
  list(P = sum(ge) / sum(valid), n_ge = sum(ge),
       n_tie = sum(ge & a <= thr * (1 + 1e-10)),
       n_valid = sum(valid), n_invalid = sum(!valid))
}

test_that("named window inputs are validated and reordered, snp may be derived", {
  base <- run_win(win_obj)
  # Named z in shuffled order: positional reading would give a different
  # P (the rs2/rs3 swap), reordering by name must reproduce the base P.
  ord <- c(1, 3, 2, 4, 5, 6)
  zn <- win_z[ord]; names(zn) <- win_snps[ord]
  expect_equal(run_win(list(snp = win_snps, z = zn, R = win_R))$permute.P,
               base$permute.P)
  expect_equal(run_win(list(z = zn, R = win_R))$permute.P, base$permute.P)
  # Partially named R: only one axis named (permuted), the other unnamed
  # and taken in snp order. Neither may crash or misalign.
  perm <- c(3, 1, 6, 2, 5, 4)
  Rp <- win_R[perm, ]; rownames(Rp) <- win_snps[perm]; colnames(Rp) <- NULL
  expect_equal(run_win(list(snp = win_snps, z = win_z, R = Rp))$permute.P,
               base$permute.P)
  Rc <- win_R[, perm]; colnames(Rc) <- win_snps[perm]; rownames(Rc) <- NULL
  expect_equal(run_win(list(snp = win_snps, z = win_z, R = Rc))$permute.P,
               base$permute.P)
  # Names that do not name the window SNPs are invalid, not misaligned.
  zb <- win_z; names(zb) <- c("rsX", win_snps[-1])
  expect_equal(run_win(list(snp = win_snps, z = zb, R = win_R))$perm_status,
               "window_invalid")
  Rb <- win_R; rownames(Rb) <- c("rsX", win_snps[-1])
  expect_equal(run_win(list(snp = win_snps, z = win_z, R = Rb))$perm_status,
               "window_invalid")
})

test_that("window inconsistent with the observed burden inputs is rejected", {
  # Window Z at a model SNP disagrees with the harmonized GWAS Z.
  zb <- win_z; zb[1] <- 9
  r <- run_win(list(snp = win_snps, z = zb, R = win_R))
  expect_equal(r$perm_status, "window_inconsistent_overlap")
  expect_true(is.na(r$permute.P))
  expect_equal(r$perm_method, "window")  # never falls back to selected
  expect_false(is.na(r$Z))               # primary burden still reported
  # Window LD at the model SNPs disagrees with the ld argument.
  Rb <- win_R; Rb[1, 2] <- Rb[2, 1] <- 0.31
  r2 <- run_win(list(snp = win_snps, z = win_z, R = Rb))
  expect_equal(r2$perm_status, "window_inconsistent_overlap")
  expect_true(is.na(r2$permute.P))
})

test_that("window coding signs: strand-only letters vs swapped physical allele", {
  base <- brute_window_p(c(1, 1), c(1, 2), win_z, win_R)
  # Strand-only: coded/other are the complements of the counted/other
  # letters (T/G for A/C) but count the same physical alleles; z and R
  # are unchanged, so the sign is +1 and the P-value is the base one.
  strand <- list(snp = win_snps, z = win_z, R = win_R,
                 coded = rep("T", 6), other = rep("G", 6))
  expect_equal(run_win(strand)$permute.P, base)
  # Strand + swapped: coded/other are the complements of the other/counted
  # letters (G/T), counting the other physical allele; z negates and the
  # sign is -1 throughout, again leaving the P-value unchanged.
  swapped <- list(snp = win_snps, z = -win_z, R = win_R,
                  coded = rep("G", 6), other = rep("T", 6))
  expect_equal(run_win(swapped)$permute.P, base)
  # A coding with only one of coded/other, or both vector and table forms,
  # is invalid rather than silently ignored.
  expect_equal(run_win(list(snp = win_snps, z = win_z, R = win_R,
                            coded = rep("A", 6)))$perm_status,
               "window_invalid")
  both <- list(snp = win_snps, z = win_z, R = win_R,
               coded = rep("A", 6), other = rep("C", 6),
               alleles = data.frame(SNP = win_snps, coded = "A",
                                    other = "C"))
  expect_equal(run_win(both)$perm_status, "window_invalid")
})

test_that("a window coding that makes a used palindrome ambiguous is rejected", {
  snps <- c("rs1", "rs2", "rs3", "rs4")
  mod <- bmod(snps[1:3], c(1, 1, 1), c("A", "A", "A"), c("C", "T", "C"),
              chr = "1", pos = c(100, 200, 300))
  # Zero Z and LD at the palindrome: the overlap check cannot see its sign.
  z <- c(3, 0, 1, 2)
  ss <- bgwas(snps[1:3], mod$ALT, mod$REF, z[1:3])
  run <- function(coded, other, ...) run_burden(
    mod, ss, bld(snps[1:3]), perm_method = "window",
    window = list(snp = snps, z = z, R = bld(snps), coded = coded,
                  other = other), ...)
  ok <- run(c("A", "A", "A", "A"), c("C", "T", "C", "C"))
  expect_equal(ok$perm_status, "window_exact")
  bad <- run(c("T", "T", "T", "T"), c("G", "A", "G", "G"))
  expect_equal(bad$perm_status, "window_invalid")
  expect_true(is.na(bad$permute.P))
  # The observed test does not change.
  expect_equal(bad$Z, ok$Z); expect_equal(bad$nSNP_used, 3L)
  expect_equal(bad$n_palindromic_dropped, 0L)
  # "keep" takes the letters as written.
  kept <- run(c("T", "T", "T", "T"), c("G", "A", "G", "G"),
              palindromic = "keep")
  expect_equal(kept$perm_status, "window_exact")
  expect_equal(kept$permute.P, brute_window_p(c(1, -1, 1), 1:3, z, bld(snps)))
})

test_that("window SNP names are trimmed everywhere before matching", {
  base <- run_win(win_obj)$permute.P
  pad <- paste0(" ", win_snps, " ")
  z <- win_z; names(z) <- pad
  R <- win_R; dimnames(R) <- list(pad, paste0(win_snps, "\t"))
  coded <- rep("A", 6); other <- rep("C", 6)
  names(coded) <- pad; names(other) <- pad
  expect_equal(run_win(list(snp = win_snps, z = z, R = R, coded = coded,
                            other = other))$permute.P, base)
  expect_equal(run_win(list(snp = pad, z = win_z, R = win_R))$permute.P, base)
  expect_equal(run_win(list(z = z, R = R))$permute.P, base)
  expect_equal(run_win(list(z = win_z, R = R))$permute.P, base)
  # Names that collide once trimmed are duplicates.
  dup <- c(win_snps[-6], " rs1")
  expect_equal(run_win(list(snp = dup, z = win_z,
                            R = unname(win_R)))$perm_status, "window_invalid")
  names(z) <- dup
  expect_equal(run_win(list(snp = win_snps, z = z, R = win_R))$perm_status,
               "window_invalid")
})

test_that("placement indexing works when N^2 exceeds the integer range", {
  skip_if_not_installed("Matrix")
  N <- 50000L  # sparse stand-in for a dense window of this size
  R <- Matrix::sparseMatrix(i = c(seq_len(N), N - 1L, N),
                            j = c(seq_len(N), N, N - 1L),
                            x = c(rep(1, N), .5, .5))
  z <- numeric(N); z[c(N - 1L, N)] <- c(1, 2)
  expect_equal(.placement_stats(c(1, 1), matrix(c(N - 1L, N), 2, 1), z, R),
               3 / sqrt(3))
})

test_that("tie counts are reported and invalid placements leave the denominator", {
  r <- run_win(win_obj)
  bs <- brute_window_stats(c(1, 1), c(1, 2), win_z, win_R)
  expect_equal(r$perm_n_ge, bs$n_ge)
  expect_equal(r$perm_n_tie, bs$n_tie)
  expect_gt(r$perm_n_tie, 0L)
  expect_equal(r$perm_n_invalid, 0L)
  expect_equal(r$perm_B, bs$n_valid)
  # Placements involving rs3 have w'Rw = 2 + 2*(-2) < 0: they are excluded
  # from the denominator and counted, not silently absorbed into it.
  Ri <- win_R; Ri[1, 3] <- Ri[3, 1] <- -2
  ri <- run_win(list(snp = win_snps, z = win_z, R = Ri))
  bi <- brute_window_stats(c(1, 1), c(1, 2), win_z, Ri)
  expect_equal(bi$n_invalid, 2L)
  expect_equal(ri$perm_status, "window_exact")
  expect_equal(ri$perm_n_invalid, bi$n_invalid)
  expect_equal(ri$perm_B, bi$n_valid)
  expect_equal(ri$permute.P, bi$P)
})

# The same window LD in several sparse storage classes.
sparse_forms <- function(R) {
  nz <- which(R != 0, arr.ind = TRUE)
  sp <- function(repr) Matrix::sparseMatrix(
    i = nz[, 1], j = nz[, 2], x = R[nz], dims = dim(R),
    dimnames = dimnames(R), repr = repr)
  list(sp("C"), sp("T"), Matrix::Matrix(R, sparse = TRUE))
}

test_that("sparse and dense windows agree, including reordered axes", {
  skip_if_not_installed("Matrix")
  Rs <- win_R; Rs[4:6, 1:3] <- 0; Rs[1:3, 4:6] <- 0
  perm <- c(3, 1, 6, 2, 5, 4)
  D <- diag(c(-1, 1, 1, 1, 1, 1))
  recoded <- D %*% Rs %*% D; dimnames(recoded) <- dimnames(Rs)
  one_axis <- Rs[perm, ]; colnames(one_axis) <- NULL
  wins <- list(
    list(snp = win_snps, z = win_z, R = Rs),
    list(snp = win_snps, z = win_z, R = Rs[perm, perm]),
    list(snp = win_snps, z = win_z, R = one_axis),
    list(snp = win_snps, z = c(-3, win_z[-1]), R = recoded,
         coded = c("C", rep("A", 5)), other = c("A", rep("C", 5))))
  for (w in wins) {
    for (cap in c(10000, 0)) {
      dense <- run_win(w, perm_exact_max = cap, perm_seed = 1)
      expect_match(dense$perm_status, "window_(exact|random)")
      for (R in sparse_forms(w$R)) {
        ws <- w; ws$R <- R
        expect_s4_class(.window_normalize(ws)$R, "sparseMatrix")
        expect_equal(run_win(ws, perm_exact_max = cap, perm_seed = 1), dense)
      }
    }
  }
})

test_that("dosage covariance cannot silently replace correlation", {
  w <- win_obj
  w$R[6, 6] <- 0.25
  expect_equal(run_win(w)$perm_status, "window_invalid")
  w$R <- Matrix::Matrix(w$R, sparse = TRUE)
  expect_equal(run_win(w)$perm_status, "window_invalid")
  expect_error(run_burden(win_mod, win_ss, win_R / 4), "unit diagonal")
})

test_that("aligned symmetric LD keeps triangular storage", {
  win <- win_obj
  win$R <- Matrix::forceSymmetric(Matrix::Matrix(win_R, sparse = TRUE))
  expect_s4_class(.window_normalize(win)$R, "symmetricMatrix")
})

test_that("invalid sparse windows are rejected like dense ones", {
  skip_if_not_installed("Matrix")
  sparse <- function(m) Matrix::Matrix(m, sparse = TRUE)
  status <- function(R) {
    run_win(list(snp = win_snps, z = win_z, R = R))$perm_status
  }
  asym <- win_R; asym[5, 6] <- 0.9
  inf <- win_R; inf[5, 6] <- inf[6, 5] <- Inf
  miss <- win_R; miss[5, 6] <- miss[6, 5] <- NA
  named <- win_R; dimnames(named) <- rep(list(c(win_snps[-6], "rsX")), 2)
  for (R in list(asym, inf, miss, named, win_R[-6, -6], win_R[, -6],
                 win_R != 0)) {
    expect_equal(status(R), "window_invalid")
    expect_s4_class(sparse(R), "sparseMatrix")
    expect_equal(status(sparse(R)), "window_invalid")
  }
  near <- win_R; near[5, 6] <- near[5, 6] * (1 + 1e-8)
  off <- win_R; off[1, 2] <- off[2, 1] <- 0.31
  for (f in list(identity, sparse)) {
    expect_equal(status(f(near)), "window_exact")
    expect_equal(status(f(off)), "window_inconsistent_overlap")
  }
})

test_that("large sparse and diagonal windows run without a dense panel", {
  skip_if_not_installed("Matrix")
  N <- 100000L  # 80 GB if densified
  ids <- paste0("rs", seq_len(N))
  z <- rep(c(3, 1, 0, -2), length.out = N)
  run <- function(R) burdenTest(
    win_mod, bld(c("rs1", "rs2")), "G", win_ss, a1 = "A1", a2 = "A2",
    Z = "Z", alpha = 1, perm_method = "window", nperms = 200, perm_seed = 3,
    window = list(snp = ids, z = z, R = R))
  I <- Matrix::Diagonal(N)
  r <- run(I)
  expect_equal(r$perm_status, "window_random")
  expect_equal(r$perm_window_n, N); expect_equal(r$perm_B, 200L)
  band <- function(i, j) Matrix::sparseMatrix(
    i = c(seq_len(N), i), j = c(seq_len(N), j),
    x = c(rep(1, N), rep(.5, length(i))), dimnames = list(ids, ids))
  # One asymmetric entry is not averaged away by the size of the panel.
  expect_equal(run(band(N, N - 1L))$perm_status, "window_invalid")
  sym <- band(c(N, N - 1L), c(N - 1L, N))
  o <- rev(seq_len(N))
  expect_equal(run(sym)$perm_status, "window_random")
  expect_equal(run(sym[o, o]), run(sym))
  # The observed LD may be a large diagonal panel too.
  dimnames(I) <- list(ids, ids)
  expect_equal(run_burden(win_mod, win_ss, I)$Z, 4 / sqrt(2))
})

test_that("burdenTest_all normalizes a needed window once, and only then", {
  skip_if_not_installed("Matrix")
  mk <- function(id, snp) create_transcript_model(id,
    data.frame(SNP = snp, Weight = 1, ALT = "A", REF = "C",
               stringsAsFactors = FALSE), .5, .01, c(1, 1))
  tx <- list(txA = mk("txA", "rs1"), txB = mk("txB", c("rs1", "rs2")),
             txC = mk("txC", "rs2"))
  model <- create_isotwas_model("test", tx, n_samples = 2, n_snps = 2)
  calls <- 0L
  normalize <- .window_normalize
  local_mocked_bindings(.window_normalize = function(window) {
    calls <<- calls + 1L
    normalize(window)
  })
  run <- function(f, m, window, alpha = 1) f(
    m, win_R[1:2, 1:2], "G", win_ss, a1 = "A1", a2 = "A2", Z = "Z",
    alpha = alpha, perm_method = "window", window = window)
  sparse <- win_obj; sparse$R <- Matrix::Matrix(win_R, sparse = TRUE)
  all_tx <- run(burdenTest_all, model, sparse)
  expect_equal(calls, 1L)
  expect_equal(all_tx$perm_status, rep("window_exact", 3))
  one <- lapply(unname(tx), function(m) run(burdenTest, m, win_obj))
  expect_equal(all_tx, do.call(rbind, one))
  # Nothing reaches alpha: the window is never read.
  calls <- 0L
  r <- run(burdenTest_all, model, stop("window was read"), alpha = 0)
  expect_equal(r$perm_status, rep("not_run", 3)); expect_equal(calls, 0L)
  # Input that claims to be normalized is still validated.
  fake <- c(list(status = "ok"), win_obj); fake$z <- fake$z[-1]
  expect_equal(run(burdenTest_all, model, fake)$perm_status,
               rep("window_invalid", 3))
  expect_equal(run(burdenTest_all, model, NULL)$perm_status,
               rep("window_unavailable", 3))
})
