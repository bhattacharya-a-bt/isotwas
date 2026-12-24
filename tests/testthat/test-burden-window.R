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
