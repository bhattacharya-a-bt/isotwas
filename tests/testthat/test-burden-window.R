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
