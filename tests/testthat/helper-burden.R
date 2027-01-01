# Synthetic fixtures for the burden tests.
bmod <- function(snp, w, counted, other_m, chr = NULL, pos = NULL, r2 = 0.5) {
  d <- data.frame(Feature = "tx1", SNP = snp, Weight = w, R2 = r2,
                  ALT = counted, REF = other_m, stringsAsFactors = FALSE)
  if (!is.null(chr)) d$Chromosome <- chr
  if (!is.null(pos)) d$Position <- pos
  d
}
bgwas <- function(snp, a1, a2, z) {
  data.frame(SNP = snp, A1 = a1, A2 = a2, Z = z, stringsAsFactors = FALSE)
}
bld <- function(snps, R = NULL) {
  if (is.null(R)) R <- diag(length(snps))
  dimnames(R) <- list(snps, snps); R
}
run_burden <- function(mod, ss, ld, ...) {
  burdenTest(mod, ld, "GENE", ss, a1 = "A1", a2 = "A2", Z = "Z",
             alpha = 1, nperms = 7, ...)
}
