# Pair harmonization in burdenTest(): the GWAS effect/other pair is compared
# with the model's counted/other pair (equal, complemented, swapped or
# complemented-and-swapped), palindromes follow the nearest-neighbour rule,
# and LD supplied with its own coded alleles is sign-transformed.

test_that("the four pair relationships get the right signs (model T/C counting T)", {
  one <- function(a1, a2) {
    run_burden(bmod("rs1", 1, "T", "C"), bgwas("rs1", a1, a2, 2), bld("rs1"))
  }
  expect_equal(one("T", "C")$Z, 2)    # aligned
  expect_equal(one("C", "T")$Z, -2)   # swapped
  expect_equal(one("A", "G")$Z, 2)    # complemented
  expect_equal(one("G", "A")$Z, -2)   # complemented and swapped
  bad <- one("A", "C")                # incompatible pair
  expect_equal(bad$status, "untestable")
  expect_true(is.na(bad$Z))
  expect_equal(bad$n_allele_incompatible, 1L)
  expect_match(bad$reason, "no_usable_snps", fixed = TRUE)
  missing <- one(NA_character_, "C")
  expect_equal(missing$n_allele_incompatible, 1L)
  expect_equal(missing$n_invalid_z, 0L)
})

test_that("mixed-sign failure: complemented SNPs no longer flip the burden", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  # rs1 aligned, rs2 the same variant on the other strand: both count T.
  ss <- bgwas(c("rs1", "rs2"), c("T", "A"), c("C", "G"), c(2, 2))
  r <- run_burden(mod, ss, bld(c("rs1", "rs2")))
  expect_equal(r$Z, 4 / sqrt(2))
  expect_equal(r$n_aligned, 1L); expect_equal(r$n_complemented, 1L)
  # Clean aligned inputs reproduce the pre-fix Z and P exactly.
  ss_clean <- bgwas(c("rs1", "rs2"), c("T", "T"), c("C", "C"), c(2, 2))
  r2 <- run_burden(mod, ss_clean, bld(c("rs1", "rs2")))
  expect_equal(r2$Z, r$Z); expect_equal(r2$P, r$P)
})

test_that("invariance: row order, random complements, swaps with Z negation", {
  mod <- bmod(c("rs1", "rs2", "rs3"), c(1, -0.5, 2), rep("T", 3), rep("C", 3))
  ss <- bgwas(c("rs1", "rs2", "rs3"), c("T", "C", "T"), c("C", "T", "C"),
              c(2, 3, -1))
  R <- matrix(c(1, .4, .1, .4, 1, .2, .1, .2, 1), 3, 3)
  ld <- bld(mod$SNP, R)
  base <- run_burden(mod, ss, ld)
  # shuffle both tables
  sh <- run_burden(mod[c(3, 1, 2), ], ss[c(2, 3, 1), ], ld)
  expect_equal(sh$Z, base$Z)
  # complement rs1 and rs3 (effect allele complemented too)
  comp <- function(a) unname(c(A = "T", T = "A", C = "G", G = "C")[a])
  ss2 <- ss; ss2$A1[c(1, 3)] <- comp(ss$A1[c(1, 3)]); ss2$A2[c(1, 3)] <- comp(ss$A2[c(1, 3)])
  expect_equal(run_burden(mod, ss2, ld)$Z, base$Z)
  # swap rs2 alleles and negate its Z
  ss3 <- ss; ss3$A1[2] <- ss$A2[2]; ss3$A2[2] <- ss$A1[2]; ss3$Z[2] <- -ss$Z[2]
  expect_equal(run_burden(mod, ss3, ld)$Z, base$Z)
})

test_that("signed LD: a panel coding the opposite allele is sign-transformed", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(c("rs1", "rs2"), c("T", "T"), c("C", "C"), c(2, 2))
  R_panel <- matrix(c(1, -0.5, -0.5, 1), 2, 2)
  ld <- bld(c("rs1", "rs2"), R_panel)
  # panel counts C at rs2 (the model's other allele): R_model off-diag = +0.5
  alleles <- data.frame(SNP = c("rs1", "rs2"), coded = c("T", "C"),
                        other = c("C", "T"), stringsAsFactors = FALSE)
  r <- run_burden(mod, ss, list(R = ld, alleles = alleles))
  expect_equal(r$Z, 4 / sqrt(3))
  r2 <- run_burden(mod, ss, ld, ld_alleles = alleles)
  expect_equal(r2$Z, 4 / sqrt(3))
  # a bare matrix keeps the documented prealigned contract
  expect_equal(run_burden(mod, ss, ld)$Z, 4)
  # a pair matching neither the model pair nor its complement drops the SNP
  bad <- alleles; bad$coded[2] <- "A"; bad$other[2] <- "C"
  r3 <- run_burden(mod, ss, list(R = ld, alleles = bad))
  expect_equal(r3$n_ld_allele_mismatch, 1L); expect_equal(r3$nSNP_used, 1L)
})

test_that("LD allele maps sign by physical allele: strand-only vs swapped", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(c("rs1", "rs2"), c("T", "T"), c("C", "C"), c(2, 2))
  ld <- bld(c("rs1", "rs2"), matrix(c(1, -0.5, -0.5, 1), 2, 2))
  # rs2 coded on the other strand (A/G = complement of T/C): same physical
  # counted allele, sign +1, panel R unchanged -> Z = 4/sqrt(1) = 4.
  strand <- data.frame(SNP = c("rs1", "rs2"), coded = c("T", "A"),
                       other = c("C", "G"), stringsAsFactors = FALSE)
  expect_equal(run_burden(mod, ss, list(R = ld, alleles = strand))$Z, 4)
  # rs2 coded as the other physical allele, written on the other strand
  # (G/A): sign -1, R off-diagonal flips to +0.5 -> Z = 4/sqrt(3).
  swapped <- data.frame(SNP = c("rs1", "rs2"), coded = c("T", "G"),
                        other = c("C", "A"), stringsAsFactors = FALSE)
  expect_equal(run_burden(mod, ss, list(R = ld, alleles = swapped))$Z,
               4 / sqrt(3))
})

test_that("palindromes: dropped next to a complemented neighbour, kept otherwise", {
  mod <- bmod(c("rsL", "rsP", "rsR"), c(1, 10, 1),
              c("T", "A", "T"), c("C", "T", "C"),
              chr = "1", pos = c(100, 200, 300))
  ss <- bgwas(c("rsL", "rsP", "rsR"),
              c("A", "A", "T"),          # rsL complemented, rsP palindrome, rsR aligned
              c("G", "T", "C"), c(2, 2, 2))
  ld <- bld(mod$SNP)
  r <- run_burden(mod, ss, ld, chr = "Chromosome", pos = "Position")
  expect_equal(r$n_palindromic_dropped, 1L)
  expect_equal(r$Z, 4 / sqrt(2))
  expect_equal(r$w2_frac_used, 2 / 102)
  # strict and lax policies
  expect_equal(run_burden(mod, ss, ld, chr = "Chromosome", pos = "Position",
                          palindromic = "keep")$Z, 24 / sqrt(102))
  rd <- run_burden(mod, ss, ld, chr = "Chromosome", pos = "Position",
                   palindromic = "drop")
  expect_equal(rd$n_palindromic_dropped, 1L); expect_equal(rd$Z, 4 / sqrt(2))
  # no positions anywhere: group majority is tied (1 of 2 complemented), so
  # the palindrome is kept and flagged unresolved
  mod0 <- bmod(mod$SNP, mod$Weight, mod$ALT, mod$REF)
  r0 <- run_burden(mod0, ss, ld)
  expect_equal(r0$n_palindromic_unresolved, 1L)
  expect_equal(r0$n_palindromic_dropped, 0L)
  expect_equal(r0$nSNP_used, 3L)
})

test_that("coverage counts partition the input SNPs", {
  mod <- bmod(paste0("rs", 1:4), c(1, 2, 3, 4), rep("T", 4), rep("C", 4))
  ss <- bgwas(c("rs2", "rs3", "rs4"), c("T", "A", "T"), c("C", "C", "C"),
              c(1, 1, 1))  # rs1 absent from GWAS; rs3 incompatible (A/C vs T/C)
  r <- run_burden(mod, ss, bld(mod$SNP))
  expect_equal(r$nSNP_input, 4L); expect_equal(r$nSNP_used, 2L)
  expect_equal(r$n_not_in_gwas, 1L); expect_equal(r$n_allele_incompatible, 1L)
  expect_equal(r$w2_frac_used, (2^2 + 4^2) / sum(c(1, 2, 3, 4)^2))
  expect_equal(r$status, "ok")
  # legacy result access is unchanged
  expect_identical(colnames(r)[1:7],
                   c("Gene", "Feature", "Z", "P", "permute.P", "topSNP", "topSNP.P"))
})

test_that("missing alleles fail clearly; prealigned=TRUE opts out explicitly", {
  mod <- bmod("rs1", 1, "T", "C"); mod$ALT <- NULL; mod$REF <- NULL
  ss <- bgwas("rs1", "A", "G", 2)
  expect_error(run_burden(mod, ss, bld("rs1")), "missing allele metadata")
  r <- run_burden(mod, ss, bld("rs1"), prealigned = TRUE)
  expect_equal(r$Z, 2)  # asserted already aligned: no flip applied
})

test_that("beta/se, custom columns, usePos and converted models all harmonize", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- data.frame(SNP = mod$SNP, A1 = c("A", "T"), A2 = c("G", "C"),
                   BETA = c(4, 4), SE = c(2, 2), stringsAsFactors = FALSE)
  r <- burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1", a2 = "A2",
                  beta = "BETA", se = "SE", alpha = 1)
  expect_equal(r$Z, 4 / sqrt(2))

  mod2 <- data.frame(Feature = "tx1", SNP = mod$SNP, Weight = 1, R2 = .5,
                     EA = c("T", "T"), OA = c("C", "C"), stringsAsFactors = FALSE)
  ss2 <- data.frame(id = mod$SNP, eff = c("A", "T"), oth = c("G", "C"),
                    zz = c(2, 2), stringsAsFactors = FALSE)
  r2 <- burdenTest(mod2, bld(mod$SNP), "G", ss2, a1 = "eff", a2 = "oth",
                   a1_mod = "EA", a2_mod = "OA", snpName = "id", Z = "zz",
                   alpha = 1)
  expect_equal(r2$Z, 4 / sqrt(2))

  mod3 <- data.frame(Feature = "tx1", SNP = c("rs1", "rs2"),
                     Chromosome = "1", Position = c(100, 200),
                     Weight = 1, R2 = .5, ALT = c("T", "T"), REF = c("C", "C"),
                     stringsAsFactors = FALSE)
  ss3 <- data.frame(Chr = "1", Pos = c(100, 200), A1 = c("A", "T"),
                    A2 = c("G", "C"), Z = c(2, 2), stringsAsFactors = FALSE)
  ld3 <- bld(c("1:100", "1:200"))
  r3 <- burdenTest(mod3, ld3, "G", ss3, chr = "Chr", pos = "Pos", a1 = "A1",
                   a2 = "A2", Z = "Z", usePos = TRUE, alpha = 1)
  expect_equal(r3$Z, 4 / sqrt(2))

  tx <- create_transcript_model("tx1",
    data.frame(SNP = mod$SNP, Weight = 1, ALT = c("T", "T"),
               REF = c("C", "C"), stringsAsFactors = FALSE), .5, .01, c(1, 1))
  r4 <- run_burden(tx, bgwas(mod$SNP, c("A", "T"), c("G", "C"), c(2, 2)),
                   bld(mod$SNP))
  expect_equal(r4$Z, 4 / sqrt(2))
})

test_that("invalid Z/SE and conflicting duplicates are handled explicitly", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- data.frame(SNP = mod$SNP, A1 = "T", A2 = "C", BETA = c(2, 2),
                   SE = c(1, 0), stringsAsFactors = FALSE)
  r <- burdenTest(mod, bld(mod$SNP), "G", ss, a1 = "A1", a2 = "A2",
                  beta = "BETA", se = "SE", alpha = 1)
  expect_equal(r$n_invalid_z, 1L); expect_equal(r$nSNP_used, 1L)

  ss_dup <- rbind(bgwas("rs1", "T", "C", 2), bgwas("rs1", "T", "C", 3))
  expect_error(run_burden(bmod("rs1", 1, "T", "C"), ss_dup, bld("rs1")),
               "conflicting duplicate")
  ss_same <- rbind(bgwas("rs1", "T", "C", 2), bgwas("rs1", "T", "C", 2))
  expect_equal(run_burden(bmod("rs1", 1, "T", "C"), ss_same, bld("rs1"))$Z, 2)
})

test_that("non-positive w'Rw is untestable, not NaN", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 2))
  ld <- bld(mod$SNP, matrix(c(1, -2, -2, 1), 2, 2))
  r <- run_burden(mod, ss, ld)
  expect_equal(r$status, "untestable")
  expect_match(r$reason, "nonpositive_variance", fixed = TRUE)
  expect_true(is.na(r$Z))
})

test_that("nearest rule uses finite positions even when others are missing", {
  drops <- function(pal, comp, pos) {
    .palindrome_drops("nearest", pal, comp, rep("1", length(pal)), pos)
  }
  pal <- c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
  pos <- c(100, 200, 300, NA, NA, NA)
  # Aligned neighbours keep the palindrome despite a complemented majority.
  r <- drops(pal, c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE), pos)
  expect_false(any(r$drop)); expect_equal(r$unresolved, 0L)
  # A complemented neighbour drops it despite an aligned majority.
  r <- drops(pal, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE), pos)
  expect_equal(which(r$drop), 2L)
  # Only the unplaced palindrome falls back to the (tied) majority.
  r <- drops(c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE),
             c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE), pos)
  expect_false(any(r$drop)); expect_equal(r$unresolved, 1L)
  # No placed neighbour: a placed palindrome uses the majority too.
  expect_equal(which(drops(c(FALSE, TRUE), c(TRUE, FALSE), c(NA, 200))$drop),
               2L)
  # No unambiguous SNP on the chromosome: unresolved.
  expect_equal(drops(TRUE, FALSE, 200)$unresolved, 1L)
})

test_that("model and GWAS positions are never mixed within a chromosome", {
  expect_equal(.group_positions(c("1", "1", "2"), c(100, NA, NA), c(1, 2, 3)),
               c(100, NA, 3))
  # rsC has no model position. Its GWAS-build position would wrongly make it
  # the neighbour of rsP, whose placed model neighbours are aligned.
  mod <- bmod(c("rsL", "rsP", "rsR", "rsC"), rep(1, 4),
              c("T", "A", "T", "T"), c("C", "T", "C", "C"),
              chr = "1", pos = c(100, 200, 300, NA))
  ss <- bgwas(mod$SNP, c("T", "A", "T", "A"), c("C", "T", "C", "G"), rep(2, 4))
  ss$CHR <- "1"; ss$BP <- c(1100, 1200, 1300, 201)
  r <- run_burden(mod, ss, bld(mod$SNP), chr = "CHR", pos = "BP")
  expect_equal(r$n_palindromic_dropped, 0L)
  # Without any model position, GWAS positions serve the whole group.
  mod$Position <- NA_real_
  ss$BP <- c(1100, 1200, 1300, 1201)
  r <- run_burden(mod, ss, bld(mod$SNP), chr = "CHR", pos = "BP")
  expect_equal(r$n_palindromic_dropped, 1L)
})

test_that("LD allele coding needs model alleles, even when prealigned", {
  mod <- bmod("rs1", 1, "T", "C"); mod$ALT <- NULL; mod$REF <- NULL
  ss <- bgwas("rs1", "T", "C", 2)
  al <- data.frame(SNP = "rs1", coded = "C", other = "T")
  expect_error(run_burden(mod, ss, bld("rs1"), prealigned = TRUE,
                          ld_alleles = al), "LD allele coding")
  expect_error(run_burden(mod, ss, list(R = bld("rs1"), alleles = al),
                          prealigned = TRUE), "LD allele coding")
})

# Three equally weighted SNPs, palindrome in the middle; GWAS in model coding,
# LD map written on the other strand.
pal_mod <- bmod(c("rsL", "rsP", "rsR"), c(1, 1, 1), c("A", "A", "A"),
                c("C", "T", "C"), chr = "1", pos = c(100, 200, 300))
pal_ss <- bgwas(pal_mod$SNP, pal_mod$ALT, pal_mod$REF, c(2, 2, 2))
pal_ld <- bld(pal_mod$SNP, matrix(.5, 3, 3) + diag(.5, 3))
pal_map <- data.frame(SNP = pal_mod$SNP, coded = "T", other = c("G", "A", "G"),
                      stringsAsFactors = FALSE)

test_that("palindromes are excluded when the LD coding is on the other strand", {
  run <- function(map = pal_map, mod = pal_mod, ...)
    run_burden(mod, pal_ss, pal_ld, ld_alleles = map, ...)
  r <- run()
  expect_equal(r$Z, 4 / sqrt(3))
  expect_equal(r$nSNP_used, 2L)
  expect_equal(r$n_palindromic_dropped, 1L)
  expect_equal(r$n_ld_allele_mismatch, 0L)
  # Explicit policies: letters as written, or no palindromes at all.
  expect_equal(run(palindromic = "keep")$Z, 6 / sqrt(2))
  rd <- run(palindromic = "drop")
  expect_equal(rd$Z, 4 / sqrt(3)); expect_equal(rd$n_palindromic_dropped, 1L)
  # Without positions the majority of LD pairs decides.
  r0 <- run(mod = pal_mod[setdiff(names(pal_mod), c("Chromosome", "Position"))])
  expect_equal(r0$n_palindromic_dropped, 1L)
  # A map in model coding keeps every SNP.
  same <- transform(pal_map, coded = pal_mod$ALT, other = pal_mod$REF)
  r1 <- run(same)
  expect_equal(r1$Z, 6 / sqrt(6)); expect_equal(r1$n_palindromic_dropped, 0L)
})

test_that("prealigned GWAS skips GWAS checks but not LD strand evidence", {
  run <- function(...) run_burden(pal_mod, pal_ss, pal_ld, prealigned = TRUE, ...)
  r <- run(ld_alleles = pal_map)
  expect_equal(r$Z, 4 / sqrt(3)); expect_equal(r$n_palindromic_dropped, 1L)
  expect_equal(run(ld_alleles = pal_map, palindromic = "keep")$Z, 6 / sqrt(2))
  # No map asserts model coding, so nothing is ambiguous.
  expect_equal(run()$Z, 6 / sqrt(6))
  expect_equal(run(palindromic = "drop")$nSNP_used, 3L)
})

test_that("missing LD map rows are mismatches and give no strand evidence", {
  run <- function(map, ss = pal_ss)
    run_burden(pal_mod, ss, pal_ld, ld_alleles = map)
  # The remaining neighbour still shows the strand.
  r <- run(pal_map[-1, ])
  expect_equal(r$n_ld_allele_mismatch, 1L)
  expect_equal(r$n_palindromic_dropped, 1L); expect_equal(r$Z, 2)
  # The palindrome's own row is missing: one drop, counted once.
  r <- run(pal_map[-2, ])
  expect_equal(r$n_ld_allele_mismatch, 1L)
  expect_equal(r$n_palindromic_dropped, 0L); expect_equal(r$Z, 4 / sqrt(3))
  # Only the palindrome is mapped: kept, and counted as unresolved once.
  r <- run(pal_map[2, ])
  expect_equal(r$n_ld_allele_mismatch, 2L)
  expect_equal(r$n_palindromic_unresolved, 1L); expect_equal(r$nSNP_used, 1L)
  # Unresolved from the GWAS alone, then excluded on LD evidence from model
  # SNPs that the GWAS lacks.
  r <- run(pal_map, pal_ss[2, ])
  expect_equal(r$status, "untestable")
  expect_equal(r$n_not_in_gwas, 2L)
  expect_equal(r$n_palindromic_dropped, 1L)
  expect_equal(r$n_palindromic_unresolved, 0L)
})

test_that("only retained palindromes count as unresolved", {
  # All palindromes, so no strand evidence from any source.
  mod <- bmod(c("rs1", "rs2", "rs3"), c(1, 1, 1), rep("A", 3), rep("T", 3))
  ss <- bgwas(mod$SNP, "A", "T", c(2, 2, 2))
  expect_equal(run_burden(mod, ss, bld(mod$SNP))$n_palindromic_unresolved, 3L)
  r <- run_burden(mod, ss, bld(mod$SNP[1:2]))
  expect_equal(r$n_not_in_ld, 1L); expect_equal(r$n_palindromic_unresolved, 2L)
  map <- data.frame(SNP = mod$SNP, coded = c("A", "A", "G"), other = "T")
  r <- run_burden(mod, ss, bld(mod$SNP), ld_alleles = map)
  expect_equal(r$n_ld_allele_mismatch, 1L)
  expect_equal(r$n_palindromic_unresolved, 2L)
  r <- run_burden(mod, ss, bld("rsX"))
  expect_equal(r$status, "untestable")
  expect_equal(r$n_palindromic_unresolved, 0L)
})

test_that("neighbours tied at the nearest position all count, in any row order", {
  pal <- c(FALSE, FALSE, TRUE, FALSE, FALSE)
  drops <- function(comp, pos, o) any(.palindrome_drops(
    "nearest", pal[o], comp[o], rep("1", 5), pos[o])$drop)
  for (o in list(1:5, 5:1, c(2, 1, 3, 5, 4), c(4, 2, 5, 1, 3))) {
    for (i in c(1, 2, 4, 5)) {  # one complemented SNP in a tied pair
      expect_true(drops(seq_len(5) == i, c(100, 100, 200, 300, 300), o))
    }
    # A complemented SNP beyond the nearest position does not count.
    expect_false(drops(c(TRUE, FALSE, FALSE, FALSE, TRUE),
                       c(50, 100, 200, 300, 350), o))
  }
})

test_that("NULL model allele columns behave like missing ones", {
  mod <- bmod("rs1", 1, "T", "C"); ss <- bgwas("rs1", "T", "C", 2)
  map <- data.frame(SNP = "rs1", coded = "T", other = "C")
  for (nul in list(list(a1_mod = NULL), list(a2_mod = NULL),
                   list(a1_mod = NULL, a2_mod = NULL))) {
    run <- function(...) do.call(run_burden,
                                 c(list(mod, ss, bld("rs1"), ...), nul))
    expect_error(run(), "missing allele metadata")
    expect_equal(run(prealigned = TRUE)$Z, 2)
    expect_error(run(prealigned = TRUE, ld_alleles = map), "LD allele coding")
  }
})

test_that("selected permutations count ties exactly; 1-SNP marks not_testable", {
  mod <- bmod(c("rs1", "rs2"), c(1, 1), c("T", "T"), c("C", "C"))
  ss <- bgwas(mod$SNP, "T", "C", c(2, 0))
  r <- run_burden(mod, ss, bld(mod$SNP), perm_method = "selected")
  expect_equal(r$perm_status, "exact"); expect_equal(r$perm_B, 2L)
  expect_equal(r$permute.P, 1)  # both permutations tie the observed statistic
  expect_equal(r$perm_n_ge, 2L); expect_equal(r$perm_n_tie, 2L)
  expect_equal(r$perm_n_invalid, 0L)
  one <- run_burden(bmod("rs1", 1, "T", "C"), bgwas("rs1", "T", "C", 5),
                    bld("rs1"), perm_method = "selected")
  expect_true(is.na(one$permute.P))
  expect_equal(one$perm_status, "not_testable")
})
