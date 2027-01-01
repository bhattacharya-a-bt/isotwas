# Hardening regressions: allele-count bookkeeping, column-name collisions,
# key validation, seed/exact parameters, sparse LD panels and the exact
# enumeration size cap.

test_that("a swapped palindrome counts as swapped, not aligned", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("A", "T"), c("T", "C"))
  ss <- bgwas(c("rs1", "rs2"), c("T", "T"), c("A", "C"), c(2, 2))
  r <- run_burden(mod, ss, bld(mod$SNP), palindromic = "keep")
  expect_equal(r$n_aligned, 1L)
  expect_equal(r$n_swapped, 1L)
  expect_equal(r$Z, 0)
})

test_that("omitting a1/a2 gives the missing-metadata error, not a formals error", {
  expect_error(
    burdenTest(bmod("rs1", 1, "T", "C"), bld("rs1"), "G",
               bgwas("rs1", "T", "C", 2), Z = "Z"),
    "missing allele metadata")
})

test_that("missing model SNP keys error; unmatchable GWAS rows are ignored", {
  mod_na <- bmod(c("rs1", NA), c(1, 5), c("T", "T"), c("C", "C"))
  expect_error(run_burden(mod_na, bgwas("rs1", "T", "C", 2), bld("rs1")),
               "missing or empty SNP keys")
  ss <- bgwas(c("rs1", NA, ""), c("T", "T", "T"), c("C", "C", "C"), c(2, 9, 9))
  r <- run_burden(bmod("rs1", 1, "T", "C"), ss, bld("rs1"))
  expect_equal(r$Z, 2)
  expect_equal(r$nSNP_used, 1L)
})

test_that("model duplicates differing only in position conflict", {
  mod <- bmod(c("rs1", "rs1"), c(1, 1), c("T", "T"), c("C", "C"),
              chr = "1", pos = c(100, 200))
  expect_error(run_burden(mod, bgwas("rs1", "T", "C", 2), bld("rs1")),
               "conflicting duplicate")
})

test_that("an explicit Z column wins over beta/se (legacy precedence)", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- data.frame(SNP = mod$SNP, A1 = "T", A2 = "C", Z = c(2, 2),
                   BETA = c(2, 2), SE = c(1, 0), stringsAsFactors = FALSE)
  r <- burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1", a2 = "A2",
                  Z = "Z", beta = "BETA", se = "SE", alpha = 1)
  expect_equal(r$nSNP_used, 2L)
  expect_equal(r$n_invalid_z, 0L)
  expect_equal(r$Z, 4 / sqrt(2))
})

test_that("a literal Z column in sumStats cannot shadow the requested one", {
  ss <- data.frame(SNP = "rs1", A1 = "T", A2 = "C", Z = 99, zz = 2,
                   stringsAsFactors = FALSE)
  r <- burdenTest(bmod("rs1", 1, "T", "C"), bld("rs1"), "G", ss,
                  a1 = "A1", a2 = "A2", Z = "zz", alpha = 1)
  expect_equal(r$Z, 2)
})

test_that("perm_seed and perm_exact_max are validated before use", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  run <- function(...) burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1",
                                  a2 = "A2", Z = "Z", alpha = 1, ...)
  expect_error(run(perm_seed = 42.5), "perm_seed")
  expect_error(run(perm_seed = 3e9), "perm_seed")
  expect_error(run(perm_seed = -1), "perm_seed")
  expect_error(run(perm_seed = NA), "perm_seed")
  expect_error(run(perm_exact_max = NA), "perm_exact_max")
  expect_error(run(perm_exact_max = -5), "perm_exact_max")
  expect_equal(run(perm_seed = 42L, perm_exact_max = 0L)$perm_seed, 42L)
})

test_that("a malformed window z is window_invalid, not a crash", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("A", "A"), c("C", "C"))
  ss <- bgwas(mod$SNP, c("A", "A"), c("C", "C"), c(3, 1))
  win <- list(snp = c("rs1", "rs2", "rs3"),
              z = data.frame(Z = c(3, 1, 2)),
              R = bld(c("rs1", "rs2", "rs3")))
  r <- burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1", a2 = "A2", Z = "Z",
                  alpha = 1, perm_method = "window", window = win)
  expect_equal(r$perm_status, "window_invalid")
  expect_true(is.na(r$permute.P))
  expect_false(is.na(r$Z))
})

test_that("LD allele maps with missing SNP keys and non-finite LD fail clearly", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  al <- data.frame(SNP = c("rs1", NA), coded = "T", other = "C",
                   stringsAsFactors = FALSE)
  expect_error(run_burden(mod, ss, list(R = bld(mod$SNP), alleles = al)),
               "LD allele map")
  ld_na <- bld(mod$SNP); ld_na[1, 2] <- NA
  expect_error(run_burden(mod, ss, ld_na), "non-finite")
})

test_that("chr1 and 1 group together for the palindrome neighbour rule", {
  mod <- bmod(c("rsL", "rsP", "rsR"), c(1, 10, 1),
              c("T", "A", "T"), c("C", "T", "C"),
              chr = c("chr1", "1", "chr1"), pos = c(100, 200, 300))
  ss <- bgwas(mod$SNP, c("A", "A", "T"), c("G", "T", "C"), c(2, 2, 2))
  r <- run_burden(mod, ss, bld(mod$SNP))
  expect_equal(r$n_palindromic_dropped, 1L)
  expect_equal(r$n_palindromic_unresolved, 0L)
  expect_equal(r$nSNP_used, 2L)
})

test_that("sparse Matrix LD is subset by name (permuted axes included)", {
  skip_if_not_installed("Matrix")
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  snps <- c("rsX", "rs2", "rs1")  # extra SNP, axes in non-model order
  R <- Matrix::Matrix(matrix(c(1, .1, .2, .1, 1, .5, .2, .5, 1), 3, 3),
                      dimnames = list(snps, snps))
  r <- run_burden(mod, ss, R)
  expect_equal(r$Z, 4 / sqrt(3))  # off-diagonal 0.5 between rs1 and rs2
  expect_equal(r$nSNP_used, 2L)
})

test_that("oversized exact requests fall back to Monte Carlo, visibly", {
  snps <- paste0("rs", 1:10)
  mod <- bmod(snps, rep(1, 10), rep("T", 10), rep("C", 10))
  ss <- bgwas(snps, "T", "C", rep(5, 10))
  r <- burdenTest(mod, bld(snps), "G", ss, a1 = "A1", a2 = "A2", Z = "Z",
                  alpha = 1, nperms = 50, perm_exact_max = 1e9,
                  perm_seed = 1, perm_method = "selected")
  expect_equal(r$perm_status, "random")
  expect_equal(r$perm_B, 50L)
})

test_that("factor columns coerce via character, never level codes", {
  # Reviewer fixture: as.numeric(factor(Z)) would read 1/2 codes and flip
  # the sign of the burden.
  mod <- bmod(c("rs1", "rs2"), c(.4, .2), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", factor(c("-4", "2")))
  r <- run_burden(mod, ss, bld(mod$SNP))
  expect_equal(r$Z, (.4 * -4 + .2 * 2) / sqrt(.4^2 + .2^2))
  # factor weights and R2 read the same way (R2 as code 1 would pass the
  # cutoff; as text 0.001 it must not).
  mod_f <- mod
  mod_f$Weight <- factor(c(".4", ".2"))
  mod_f$R2 <- factor(c("0.5", "0.5"))
  expect_equal(run_burden(mod_f, bgwas(mod$SNP, "T", "C", c(-4, 2)),
                          bld(mod$SNP))$Z, r$Z)
  mod_f$R2 <- factor(c("0.001", "0.001"))
  expect_equal(run_burden(mod_f, bgwas(mod$SNP, "T", "C", c(-4, 2)),
                          bld(mod$SNP))$status, "untestable")
  # factor beta/se: z = beta/se per SNP
  ss_b <- data.frame(SNP = mod$SNP, A1 = "T", A2 = "C",
                     BETA = factor(c("-4", "2")), SE = factor(c("2", "1")),
                     stringsAsFactors = FALSE)
  rb <- burdenTest(bmod(mod$SNP, c(1, 1), c("T", "T"), c("C", "C")),
                   bld(mod$SNP), "G", ss_b, a1 = "A1", a2 = "A2",
                   beta = "BETA", se = "SE", alpha = 1)
  expect_equal(rb$Z, 0)  # (-4/2 + 2/1) / sqrt(2) with equal weights
  # factor positions under usePos
  mod_p <- data.frame(Feature = "tx1", SNP = mod$SNP, Chromosome = "1",
                      Position = factor(c("100", "200")), Weight = c(1, 1),
                      R2 = .5, ALT = c("T", "T"), REF = c("C", "C"),
                      stringsAsFactors = FALSE)
  ss_p <- data.frame(Chr = "1", Pos = factor(c("100", "200")), A1 = "T",
                     A2 = "C", Z = c(2, 2), stringsAsFactors = FALSE)
  rp <- burdenTest(mod_p, bld(c("1:100", "1:200")), "G", ss_p, chr = "Chr",
                   pos = "Pos", a1 = "A1", a2 = "A2", Z = "Z",
                   usePos = TRUE, alpha = 1)
  expect_equal(rp$Z, 4 / sqrt(2))
})

test_that("factor window Z keeps its names for reordering", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("A", "A"), c("C", "C"))
  ss <- bgwas(mod$SNP, c("A", "A"), c("C", "C"), c(3, 1))
  snps <- c("rs1", "rs2", "rs3")
  R <- bld(snps)
  run <- function(z) burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1",
                                a2 = "A2", Z = "Z", alpha = 1,
                                perm_method = "window",
                                window = list(snp = snps, z = z, R = R))
  z_named <- factor(c("1", "3", "2"), levels = c("1", "2", "3"))
  names(z_named) <- c("rs2", "rs1", "rs3")  # shuffled names: reorder by name
  expect_equal(run(z_named)$permute.P,
               run(c(rs1 = 3, rs2 = 1, rs3 = 2))$permute.P)
})

test_that("a legacy table with several features is rejected, not pooled", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  mod$Feature <- c("a", "b")  # disjoint SNPs, two features, one call
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  expect_error(run_burden(mod, ss, bld(mod$SNP)), "multiple feature")
  # Rejected before the R2 filter can return an untestable row instead.
  mod$R2 <- 0
  expect_error(run_burden(mod, ss, bld(mod$SNP)), "multiple feature")
  # Mixed identifier/NA labels are multiple identifiers too.
  mod$R2 <- .5; mod$Feature <- c("a", NA)
  expect_error(run_burden(mod, ss, bld(mod$SNP)), "multiple feature")
  # All-missing and absent labels stay a single (NA-labelled) feature.
  mod$Feature <- NA_character_
  r <- run_burden(mod, ss, bld(mod$SNP))
  expect_true(is.na(r$Feature)); expect_equal(r$Z, 4 / sqrt(2))
  mod$Feature <- NULL
  r <- run_burden(mod, ss, bld(mod$SNP))
  expect_true(is.na(r$Feature)); expect_equal(r$Z, 4 / sqrt(2))
})

test_that("custom featureName is authoritative for the single-feature check", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  mod$Feature <- c("a", "b"); mod$tx <- "a"
  r <- burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1", a2 = "A2", Z = "Z",
                  featureName = "tx", alpha = 1)
  expect_equal(r$Feature, "a")
  mod$Feature <- "a"; mod$tx <- c("a", "b")
  expect_error(burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1", a2 = "A2",
                          Z = "Z", featureName = "tx", alpha = 1),
               "multiple feature")
})

test_that("burdenTest_all still tests each transcript of a model", {
  mk <- function(id, snp) create_transcript_model(id,
    data.frame(SNP = snp, Weight = 1, ALT = "T", REF = "C",
               stringsAsFactors = FALSE), .5, .01, c(1, 1))
  model <- create_isotwas_model("test",
                                list(txA = mk("txA", "rs1"),
                                     txB = mk("txB", "rs2")),
                                n_samples = 2, n_snps = 2)
  ss <- bgwas(c("rs1", "rs2"), "T", "C", c(2, 3))
  r <- burdenTest_all(model, bld(c("rs1", "rs2")), "G", ss, a1 = "A1",
                      a2 = "A2", Z = "Z", alpha = 1)
  expect_equal(r$Feature, c("txA", "txB"))
  expect_equal(r$Z, c(2, 3))
})

test_that("malformed sparse LD is rejected before subsetting or densifying", {
  skip_if_not_installed("Matrix")
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  sp <- function(rn, cn = rn) {
    i <- seq_len(min(length(rn), length(cn)))
    Matrix::sparseMatrix(i = i, j = i, x = 1,
                         dims = c(length(rn), length(cn)),
                         dimnames = list(rn, cn))
  }
  # Too large to densify, so each error must come from the sparse panel.
  n <- 100000L
  ids <- paste0("rs", seq_len(n))
  expect_error(run_burden(mod, ss, sp(ids, ids[-n])), "square")
  expect_error(run_burden(mod, ss, sp(c(ids, " rs7 "))), "duplicated")
  expect_error(run_burden(mod, ss, sp(ids, c(ids[-n], "rsX"))), "same SNPs")
  expect_error(run_burden(mod, ss, sp(c(ids, " "))), "non-empty")
  expect_error(run_burden(mod, ss, unname(sp(ids))), "rownames and colnames")
  expect_equal(run_burden(mod, ss, sp(ids))$Z, 4 / sqrt(2))
})

test_that("no sparse LD overlap and no prealigned survivors are untestable", {
  skip_if_not_installed("Matrix")
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  other <- Matrix::Matrix(bld(c("rsX", "rsY")), sparse = TRUE)
  r <- run_burden(mod, ss, other)
  expect_equal(r$status, "untestable")
  expect_equal(r$n_not_in_ld, 2L)
  gone <- bgwas(c("rsX", "rsY"), "T", "C", c(2, 2))
  for (ld in list(bld(mod$SNP), other)) {
    r <- run_burden(mod, gone, ld, prealigned = TRUE)
    expect_equal(r$status, "untestable")
    expect_equal(r$n_not_in_gwas, 2L)
  }
})

test_that("usePos keys keep chromosome labels verbatim (chr1 panels)", {
  mod <- data.frame(Feature = "tx1", SNP = c("rs1", "rs2"),
                    Chromosome = "chr1", Position = c(100, 200),
                    Weight = 1, R2 = .5, ALT = c("T", "T"),
                    REF = c("C", "C"), stringsAsFactors = FALSE)
  ss <- data.frame(Chr = "chr1", Pos = c(100, 200), A1 = c("A", "T"),
                   A2 = c("G", "C"), Z = c(2, 2), stringsAsFactors = FALSE)
  r <- burdenTest(mod, bld(c("chr1:100", "chr1:200")), "G", ss,
                  chr = "Chr", pos = "Pos", a1 = "A1", a2 = "A2", Z = "Z",
                  usePos = TRUE, alpha = 1)
  expect_equal(r$Z, 4 / sqrt(2))
})

test_that("burdenTest_all keeps going past failing and empty transcripts", {
  mk <- function(id, snp, w = 1) create_transcript_model(id,
    data.frame(SNP = snp, Weight = w, ALT = "T", REF = "C",
               stringsAsFactors = FALSE), .5, .01, c(1, 1))
  empty <- mk("txEmpty", "rs1")
  empty$weights <- empty$weights[0, , drop = FALSE]
  model <- create_isotwas_model("test",
    list(txOk = mk("txOk", "rs1"),
         txErr = mk("txErr", c("rs1", "rs1"), c(1, 2)),  # conflicting rows
         txEmpty = empty, txLast = mk("txLast", "rs2")),
    n_samples = 2, n_snps = 2)
  ss <- bgwas(c("rs1", "rs2"), "T", "C", c(2, 3))
  run <- function(...) burdenTest_all(model, bld(ss$SNP), "G", ss, a1 = "A1",
                                      a2 = "A2", Z = "Z", ...)
  check <- function(r, method) {
    expect_equal(r$Feature, c("txOk", "txErr", "txEmpty", "txLast"))
    expect_equal(r$status, c("ok", "error", "untestable", "ok"))
    expect_equal(r$Z, c(2, NA, NA, 3))
    expect_match(r$reason[2], "conflicting duplicate")
    expect_match(r$reason[3], "no non-zero weights")
    expect_equal(r$perm_method, rep(method, 4))
  }
  check(run(), "window")
  check(run(perm_method = "selected"), "selected")
  check(run(perm_method = "window"), "window")
  expect_error(run(perm_method = "other"), "should be one of")
})

test_that("burdenTest_all prepares LD and GWAS once, matching single tests", {
  mk <- function(id, snp, w = 1, pos = 100 * seq_along(snp), r2 = .5) {
    create_transcript_model(id, data.frame(
      SNP = snp, Weight = w, ALT = ifelse(snp == "rs2", "A", "T"),
      REF = ifelse(snp == "rs2", "T", "C"), Chromosome = "1", Position = pos,
      stringsAsFactors = FALSE), r2, .01, c(1, 1))
  }
  # rs1 is complemented and rs4 duplicated with conflicting Z. Transcripts
  # differ in palindrome evidence, positions and which duplicates they see.
  tx <- list(txA = mk("txA", c("rs1", "rs2", "rs3")),
             txB = mk("txB", c("rs2", "rs3"), c(1, -2)),
             txC = mk("txC", c("rs1", "rs2", "rs3"), 1:3, NA_real_),
             txDup = mk("txDup", c("rs3", "rs4")),
             txGone = mk("txGone", "rs9"),
             txLow = mk("txLow", "rs1", r2 = 0),
             txD = mk("txD", c("rs3", "rs5")))
  model <- create_isotwas_model("test", tx, n_samples = 2, n_snps = 6)
  ss <- data.frame(SNP = c("rs1", "rs2", "rs3", "rs4", "rs4", NA, "rs5"),
                   CHR = "1", BP = c(1:4, 4, 9, 5),
                   A1 = c("A", "A", "T", "T", "T", "T", "C"),
                   A2 = c("G", "T", "C", "C", "C", "C", "T"),
                   Z = c(2, 1, 3, 1, 2, 9, 2), stringsAsFactors = FALSE)
  ids <- paste0("rs", 1:5)
  ld <- bld(ids, .4^abs(outer(1:5, 1:5, "-")))
  calls <- c(ld = 0L, gwas = 0L)
  extract <- .ld_extract; table_of <- .gwas_table
  local_mocked_bindings(
    .ld_extract = function(...) {
      calls[["ld"]] <<- calls[["ld"]] + 1L; extract(...)
    },
    .gwas_table = function(...) {
      calls[["gwas"]] <<- calls[["gwas"]] + 1L; table_of(...)
    })
  run <- function(f, m, ld_in = ld, ss_in = ss, z = "Z", ...) f(
    m, ld_in, "G", ss_in, chr = "CHR", pos = "BP", a1 = "A1", a2 = "A2",
    Z = z, alpha = 1, perm_method = "selected", ...)
  all_tx <- run(burdenTest_all, model)
  expect_equal(calls, c(ld = 1L, gwas = 1L))
  expect_equal(all_tx$status, c("ok", "ok", "ok", "error", "untestable",
                                "untestable", "ok"))
  # txC has no model positions, so GWAS positions place its palindrome.
  expect_equal(all_tx$n_palindromic_dropped, c(1L, 0L, 1L, 0L, 0L, 0L, 0L))
  ok <- names(tx) != "txDup"
  one <- lapply(unname(tx[ok]), function(m) run(burdenTest, m))
  expect_equal(all_tx[ok, ], do.call(rbind, one), ignore_attr = "row.names")
  expect_error(run(burdenTest, tx$txDup), all_tx$reason[4], fixed = TRUE)

  # Shared failures reach each transcript that needs the input, without
  # repeating the work or warning.
  calls[] <- 0L
  expect_no_warning(r <- run(burdenTest_all, model, ld_in = unname(ld)))
  expect_equal(r$status, c("error", "error", "error", "error", "error",
                           "untestable", "error"))
  expect_match(r$reason[c(1:3, 5, 7)], "rownames and colnames")
  expect_match(r$reason[4], "conflicting duplicate")
  expect_equal(calls, c(ld = 1L, gwas = 1L))
  calls[] <- 0L
  expect_no_warning(r <- run(burdenTest_all, model, z = "nope"))
  expect_match(r$reason, "no Z column")
  expect_equal(calls, c(ld = 0L, gwas = 1L))

  # Neither input is prepared if no transcript gets that far.
  calls[] <- 0L
  none <- lapply(tx, function(m) {
    m$weights <- m$weights[0, , drop = FALSE]; m
  })
  r <- run(burdenTest_all, create_isotwas_model("test", none, 2, 6),
           ld_in = stop("LD was read"))
  expect_equal(r$status, rep("untestable", length(tx)))
  expect_equal(calls, c(ld = 0L, gwas = 0L))
})

test_that("GWAS duplicates are checked only for SNPs in the model", {
  mod <- bmod("rs1", 1, "T", "C")
  ss <- bgwas(c("rs1", ".", "."), c("T", "T", "A"), c("C", "C", "G"),
              c(2, 5, -5))
  expect_equal(run_burden(mod, ss, bld("rs1"))$Z, 2)
  ss$SNP[2] <- "rs1"
  expect_error(run_burden(mod, ss, bld("rs1")), "conflicting duplicate")
})

test_that("infinite duplicate values compare without NA errors", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(c("rs1", "rs1", "rs2"), "T", "C", c(Inf, Inf, 2))
  r <- run_burden(mod, ss, bld(mod$SNP))
  expect_equal(r$n_invalid_z, 1L); expect_equal(r$Z, 2)
  for (z in list(-Inf, 2, NA)) {
    ss$Z[2] <- z
    expect_error(run_burden(mod, ss, bld(mod$SNP)), "conflicting duplicate")
  }
})

test_that("usePos keys do not depend on scipen or round nonintegers", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"),
              chr = "1", pos = c(1e6, 123456789))
  ss <- data.frame(Chr = "1", Pos = c(1e6, 123456789), A1 = "T", A2 = "C",
                   Z = c(2, 2), stringsAsFactors = FALSE)
  run <- function(ss) burdenTest(mod, bld(c("1:1000000", "1:123456789")), "G",
                                 ss, chr = "Chr", pos = "Pos", a1 = "A1",
                                 a2 = "A2", Z = "Z", usePos = TRUE, alpha = 1)
  old <- options(scipen = 0); on.exit(options(old))
  for (s in c(-9, 0, 100)) {
    options(scipen = s)
    r <- run(ss)
    expect_equal(r$nSNP_used, 2L); expect_equal(r$Z, 4 / sqrt(2))
  }
  # Differs from 1000000 only beyond 15 significant digits.
  ss$Pos[1] <- 1e6 + 2^-32
  r <- run(ss)
  expect_equal(r$n_not_in_gwas, 1L); expect_equal(r$nSNP_used, 1L)
  expect_equal(.format_pos(c(100.5, 100.1, 3e9, NA)),
               c("100.5", "100.1", "3000000000", "NA"))
})

test_that("dense and sparse LD share name checks and used-entry finiteness", {
  skip_if_not_installed("Matrix")
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  snps <- c("rsX", "rs2", "rs1")
  R <- bld(snps, matrix(c(1, NA, 0, NA, 1, .5, 0, .5, 1), 3, 3))
  forms <- list(identity, function(m) Matrix::Matrix(m, sparse = TRUE))
  for (f in forms) {
    # A missing value outside the used SNPs is harmless; inside it is not.
    expect_equal(run_burden(mod, ss, f(R))$Z, 4 / sqrt(3))
    bad <- R; bad["rs1", "rs2"] <- bad["rs2", "rs1"] <- NA
    expect_error(run_burden(mod, ss, f(bad)), "non-finite")
    # Names are checked on the whole panel, including unused SNPs.
    dup <- R[c(1, 1, 2, 3), c(1, 1, 2, 3)]
    expect_error(run_burden(mod, ss, f(dup)), "duplicated")
    # No overlap: untestable, whatever the unused values are.
    none <- R; none[] <- NA_real_
    dimnames(none) <- rep(list(c("rsA", "rsB", "rsC")), 2)
    r <- run_burden(mod, ss, f(none))
    expect_equal(r$status, "untestable"); expect_equal(r$n_not_in_ld, 2L)
  }
})

test_that("missing R2 cannot pass the prediction threshold", {
  mod <- bmod("rs1", 1, "A", "C", r2 = NA_real_)
  r <- run_burden(mod, bgwas("rs1", "A", "C", 2), bld("rs1"))
  expect_equal(r$status, "untestable")
  expect_true(is.na(r$P))
})

test_that("missing alleles in duplicate LD map rows are compared explicitly", {
  al <- data.frame(SNP = c("rs", "rs"), coded = NA_character_, other = "G")
  expect_equal(nrow(.norm_ld_alleles(al)), 1L)
  al$coded[2] <- "T"
  expect_error(.norm_ld_alleles(al), "conflicting duplicate")
})
