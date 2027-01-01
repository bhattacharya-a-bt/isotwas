# Conditional gene tests and FOCUS fine-mapping, against Gaussian densities
# and closed forms computed without the package's own helpers.

inference_data <- function() withr::with_seed(17, {
    V <- .6^abs(outer(1:12, 1:12, "-"))
    Omega <- matrix(stats::rnorm(48), 12)
    z <- drop(V %*% c(4, rep(0, 6), -3, rep(0, 4))) +
        drop(t(chol(V)) %*% stats::rnorm(12))
    var <- colSums(Omega * (V %*% Omega))
    list(V = V, Omega = Omega, z = z,
         Z = colSums(Omega * z) / sqrt(var),
         W = stats::cov2cor(t(Omega) %*% V %*% Omega))
})

gaussian_log <- function(z, S)
    -.5 * as.numeric(determinant(S)$modulus) - .5 * sum(z * solve(S, z))

# every configuration's posterior from the marginal density of all scores
brute_finemap <- function(z, W, max_enum, prior = 40, prb = 1e-3) {
    m <- length(z)
    sets <- list(integer(0))
    for (b in seq_len(2^m - 1)) sets[[b + 1]] <- which(bitwAnd(b, 2^(1:m - 1)) > 0)
    sets <- sets[lengths(sets) <= max_enum]
    lw <- vapply(sets, function(s) {
        S <- if (length(s)) W + prior / length(s) * tcrossprod(W[, s, drop = FALSE]) else W
        gaussian_log(z, S) + length(s) * log(prb) + (m - length(s)) * log(1 - prb)
    }, 0)
    post <- exp(lw - max(lw)) / sum(exp(lw - max(lw)))
    list(sets = sets, post = post, null = post[lengths(sets) == 0],
         pip = vapply(1:m, function(i)
             sum(post[vapply(sets, function(s) i %in% s, NA)]), 0))
}

run_focus <- function(Z, Omega, V, ...) {
    out <- twas_finemap(data.frame(id = seq_along(Z), Z = Z), Omega = Omega,
                        V = V, ...)
    out[order(out$id), ]
}

test_that("conditional tests are the standardized Gaussian residual", {
    d <- inference_data()
    run <- function(f, w = d$Omega) f(w[, 1], w[, 2:3], d$V, d$z, "G", c("a", "b"))
    got <- run(conditional_test)
    expect_identical(run(conditional_test_focus), got)
    expect_identical(got$Test, c("Overall: G", "Overall: a", "Overall: b",
                                 "G, conditional on a", "G, conditional on b",
                                 "G, conditional on a, b"))
    W <- d$W; Z <- d$Z
    one <- function(j) (Z[1] - W[1, j] * Z[j]) / sqrt(1 - W[1, j]^2)
    # joint: inverse of the full correlation gives the conditional law
    K <- solve(W[1:3, 1:3])
    expect_equal(got$Z, c(Z[1:3], one(2), one(3),
                          sum(K[1, ] * Z[1:3]) / sqrt(K[1, 1])), tolerance = 1e-10)
    expect_equal(got$P, 2 * stats::pnorm(-abs(got$Z)))
    # isoform units and signs, and positive gene units, are irrelevant
    scaled <- d$Omega[, 1:3] %*% diag(c(1e4, -1e-5, 30))
    expect_equal(run(conditional_test, scaled)$Z[c(1, 4:6)], got$Z[c(1, 4:6)],
                 tolerance = 1e-9)
})

test_that("conditioning handles singular and near-singular isoforms", {
    d <- inference_data()
    g <- d$Omega[, 1]; a <- d$Omega[, 2]; b <- d$Omega[, 3]
    z_of <- function(...) {
        w <- cbind(...)
        conditional_test(g, w, d$V, d$z, "G", letters[seq_len(ncol(w))])$Z
    }
    single <- z_of(a)[3]
    expect_equal(z_of(a, -2 * a)[6], single, tolerance = 1e-10)
    # a transcript without weights adds no information
    expect_warning(empty <- z_of(a, 0 * a), "undefined")
    expect_identical(is.na(empty), c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
    expect_equal(empty[c(5, 6)], c(d$Z[1], single), tolerance = 1e-10)
    # two isoforms differing by 1e-4 b span b: ginv's default would miss it
    expect_equal(z_of(a, a + 1e-4 * b)[6], z_of(a, b)[6], tolerance = 1e-6)
})

test_that("a gene determined by its isoforms has no conditional Z", {
    d <- inference_data()
    iso <- d$Omega[, 1:2]
    expect_warning(got <- conditional_test(iso[, 1] - 2 * iso[, 2], iso, d$V,
                                           d$z, "G", c("a", "b")), "undefined")
    expect_identical(is.na(got$Z), c(rep(FALSE, 5), TRUE))
    expect_identical(is.na(got$P), is.na(got$Z))
})

test_that("rounding of contrasts in strong LD is not taken for invalid LD", {
    r <- 1 - 1e-10
    V <- kronecker(diag(2), matrix(c(1, r, r, 1), 2))
    iso <- cbind(c(1, -1, 0, 0), c(0, 0, 1, -1))
    # the gene is the sum of two independent isoforms: given one, the other is left
    for (z in list(c(1, 1, 2, 2), c(1, 1 - 1e-5, 2, 2 + 3e-5))) {
        expect_warning(got <- conditional_test(c(1, -1, 1, -1), iso, V, z, "G",
                                               c("a", "b")), "undefined")
        Z <- c(z[1] - z[2], z[3] - z[4]) / sqrt(2 * (1 - r))
        expect_equal(got$Z, c(sum(Z) / sqrt(2), Z, Z[2:1], NA), tolerance = 1e-6)
        expect_identical(is.na(got$P), c(rep(FALSE, 5), TRUE))
    }
})

test_that("conditional Z stays accurate when the residual nearly cancels", {
    d <- inference_data()
    a <- d$Omega[, 1]; b <- d$Omega[, 2]
    # given a, only the direction of b is left, however little of it there is
    of <- function(eps) conditional_test(a + eps * b, a, d$V, d$z, "G", "a")$Z[3]
    want <- (d$Z[2] - d$W[1, 2] * d$Z[1]) / sqrt(1 - d$W[1, 2]^2)
    for (eps in c(1, 1e-2, 1e-4)) expect_equal(of(eps), want, tolerance = 1e-8)
})

test_that("inputs with SNPs in different orders are rejected", {
    d <- inference_data()
    ids <- paste0("rs", 1:12)
    z <- stats::setNames(d$z, ids)
    w <- d$Omega; rownames(w) <- rev(ids)
    expect_error(conditional_test(w[, 1], w[, 2:3], d$V, z, "G", c("a", "b")),
                 "different orders")
    V <- d$V; dimnames(V) <- list(ids, ids)
    expect_error(run_focus(d$Z, w, V), "different orders")
    rownames(w) <- ids
    expect_equal(run_focus(d$Z, w, V), run_focus(d$Z, d$Omega, d$V))
})

test_that("all supplied SNP names must agree exactly", {
    d <- inference_data()
    ids <- paste0("rs", 1:12)
    w <- d$Omega; rownames(w) <- ids
    run <- function(g = d$Omega[, 1], iso = d$Omega[, 2:3], z = d$z,
                    tx = c("a", "b")) conditional_test(g, iso, d$V, z, "G", tx)
    for (other in list(paste0("chr", 1:12), c(ids[1:11], "rs99"))) {
        V <- d$V; colnames(V) <- other
        expect_error(estimate_cor(w, V), "SNP names")
        expect_error(run_focus(d$Z, w, V), "SNP names")
        z <- stats::setNames(d$z, other)
        expect_error(run(iso = w[, 2:3], z = z), "SNP names")
        expect_error(run(iso = w[, 0], z = z, tx = NULL), "SNP names")
        expect_error(run(g = w[, 1], z = z), "SNP names")
        expect_error(run(g = w[, 1, drop = FALSE], z = z), "SNP names")
    }
    V <- d$V; dimnames(V) <- list(ids, ids)
    expect_equal(estimate_cor(w, V), estimate_cor(d$Omega, d$V))
})

test_that("conditional tests bound the isoforms and check labels", {
    d <- inference_data()
    run <- function(k, gene = "G", tx = letters[seq_len(k)])
        conditional_test(d$Omega[, 1], d$Omega[, 1 + seq_len(k), drop = FALSE],
                         d$V, d$z, gene, tx)
    # refused before the other inputs are even evaluated
    expect_error(conditional_test(1, matrix(0, 1, 21), stop("ld used"),
                                  stop("z used"), "G", 1:21), "at most 20")
    marginal <- run(0)
    expect_identical(marginal$Test, "Overall: G")
    expect_equal(marginal$Z, d$Z[1], tolerance = 1e-10)
    expect_equal(marginal$P, 2 * stats::pnorm(-abs(d$Z[1])))
    expect_equal(run(0, tx = NULL), marginal)
    for (gene in list(c("G", "H"), character(0), NULL, NA, "", list("G")))
        expect_error(run(2, gene), "gene_name")
    for (tx in list("a", NULL, c("a", NA), c("a", ""), c("a", "a"),
                    list("a", "b")))
        expect_error(run(2, tx = tx), "tx_name")
    expect_equal(run(2, tx = factor(c("b", "a"))), run(2, tx = c("b", "a")))
})

test_that("estimate_cor rejects indefinite projected correlations", {
    V <- matrix(c(1, .9, -.9, .9, 1, .9, -.9, .9, 1), 3)
    expect_error(estimate_cor(diag(3), V), "positive semidefinite")
    # only the projection matters, and a singular one is valid
    expect_equal(estimate_cor(diag(3)[, 1:2], V)[[1]], V[1:2, 1:2])
    expect_equal(estimate_cor(cbind(1:2, 2:3, 1:2), diag(2))[[1]][1, 3], 1)
    plain <- estimate_cor(diag(2), diag(2))
    expect_length(plain, 2)
    expect_identical(plain[[2]], NA)
})

test_that("posteriors match direct Gaussian marginal likelihoods", {
    d <- inference_data()
    for (k in c(1, 2, 4)) {
        got <- run_focus(d$Z, d$Omega, d$V, max_enum = k, intercept = FALSE,
                         prior_chisq = 25, prb = .05)
        want <- brute_finemap(d$Z, d$W, k, 25, .05)
        expect_equal(got$pip, want$pip, tolerance = 1e-9)
        expect_equal(got$null_posterior[1], want$null, tolerance = 1e-9)
        # greedy credible set over configurations, the null among them
        o <- order(-want$post)
        keep <- o[seq_len(which(cumsum(want$post[o]) >= .9)[1])]
        expect_identical(got$in_cred_set, 1:4 %in% unlist(want$sets[keep]))
        expect_equal(got$included_mass[1], sum(want$post[keep]), tolerance = 1e-9)
        expect_identical(got$null_in_cred_set[1], 1L %in% keep)
    }
    expect_identical(got$Z, d$Z)
})

test_that("the intercept is removed by GLS and scored with the same covariance", {
    d <- inference_data()
    x <- colSums(d$Omega * rowSums(d$V)) / sqrt(colSums(d$Omega * (d$V %*% d$Omega)))
    Wi <- solve(d$W)
    resid <- d$Z - x * sum(x * (Wi %*% d$Z)) / sum(x * (Wi %*% x))
    got <- run_focus(d$Z, d$Omega, d$V, max_enum = 2)
    expect_equal(got$pip, brute_finemap(resid, d$W, 2)$pip, tolerance = 1e-8)
    expect_identical(got$Z, d$Z)
})

test_that("a degenerate intercept is skipped with a warning", {
    # weights summing to zero leave an intercept of pure rounding error
    Omega <- cbind(c(.1, .2, -.3), c(.3, -.1, -.2))
    Z <- c(5, 1)
    expect_warning(got <- run_focus(Z, Omega, diag(3)), "degenerate")
    expect_equal(got, run_focus(Z, Omega, diag(3), intercept = FALSE))
    # a lone transcript would otherwise be residualized to exactly zero
    expect_warning(one <- run_focus(6, matrix(c(.4, .1, .2)), diag(3)), "degenerate")
    bf <- stats::dnorm(6, sd = sqrt(41)) / stats::dnorm(6)
    expect_equal(one$pip, .001 * bf / (.001 * bf + .999), tolerance = 1e-10)
})

test_that("extreme scores do not overflow", {
    d <- inference_data()
    got <- run_focus(c(300, 0, 0, 0), diag(4), diag(4), intercept = FALSE,
                     max_enum = 1)
    expect_equal(got$pip, c(1, 0, 0, 0))
    expect_identical(got$in_cred_set, c(TRUE, FALSE, FALSE, FALSE))
    expect_identical(got$null_posterior, rep(0, 4))
})

test_that("credible sets handle the null, ties and the limits of the search", {
    null <- run_focus(rep(0, 3), diag(3), diag(3), intercept = FALSE)
    expect_true(null$null_in_cred_set[1])
    expect_false(any(null$in_cred_set))
    # equal evidence: either all tied transcripts are included or none
    tied <- run_focus(c(6, -6, 6), diag(3), diag(3), intercept = FALSE,
                      max_enum = 1, cutoff = .3)
    expect_true(all(tied$in_cred_set))
    expect_equal(tied$included_mass[1], sum(tied$pip))
    expect_false(tied$null_in_cred_set[1])

    all <- run_focus(c(40, 0, 0), diag(3), diag(3), intercept = FALSE, cutoff = 1)
    expect_true(all(all$in_cred_set) && all$null_in_cred_set[1])
    expect_equal(all$included_mass[1], 1)

    none <- run_focus(c(40, 0, 0), diag(3), diag(3), intercept = FALSE, max_enum = 0)
    expect_identical(c(none$pip, none$null_posterior[1]), c(0, 0, 0, 1))
    expect_true(none$null_in_cred_set[1] && !any(none$in_cred_set))

    expect_error(run_focus(rep(1, 200), diag(200), diag(200)), "1e6")
})

test_that("singular correlations are permutation invariant and support aware", {
    d <- inference_data()
    # a copy, a sign-flipped copy and a sum, with scores as printed in a file
    w <- cbind(d$Omega[, 1:3], 2 * d$Omega[, 1], -d$Omega[, 2],
               d$Omega[, 1] + d$Omega[, 3])
    exact <- colSums(w * d$z) / sqrt(colSums(w * (d$V %*% w)))
    Z <- signif(exact, 7)
    for (int in c(TRUE, FALSE)) {
        got <- run_focus(Z, w, d$V, intercept = int)
        expect_equal(got$pip, run_focus(exact, w, d$V, intercept = int)$pip,
                     tolerance = 1e-4)
        expect_identical(got$Z, Z)
        expect_equal(got$pip[c(4, 5)], got$pip[1:2], tolerance = 1e-8)
        expect_identical(got$in_cred_set[c(4, 5)], got$in_cred_set[1:2])
        o <- c(5, 3, 6, 1, 4, 2)
        moved <- run_focus(Z[o], w[, o], d$V, intercept = int)
        expect_equal(moved$pip, got$pip[o], tolerance = 1e-8)
        expect_identical(moved$in_cred_set, got$in_cred_set[o])
    }
    bad <- Z; bad[5] <- Z[2]   # sign of the flipped copy not flipped
    expect_error(run_focus(bad, w, d$V), "contradict")
    # a large unrelated score must not hide a small contradiction
    expect_error(run_focus(c(1e4, .001, .002), cbind(c(1, 0), c(0, 1), c(0, 1)),
                           diag(2)), "contradict")
    # nor may it when a near-duplicate pair blurs the null eigenvectors
    near <- cbind(c(1, 0, 0), c(0, 1, 0), c(0, -1, 0), c(1, 0, 2e-6))
    expect_error(run_focus(c(1e8, .001, .002, 1e8), near, diag(3)), "contradict")
    expect_no_error(run_focus(c(1e8, .001, -.001, 1e8), near, diag(3)))
    V <- matrix(c(1, .9, -.9, .9, 1, .9, -.9, .9, 1), 3)
    expect_error(run_focus(c(1, 1, 1), diag(3), V), "positive semidefinite")
})

test_that("features without identifiable variance are refused", {
    V <- matrix(c(1, 1, 0, 1, 1, 0, 0, 0, 1), 3)   # SNPs 1 and 2 in perfect LD
    for (w in list(c(0, 0, 0), c(.3, -.3, 0))) {
        expect_error(estimate_cor(cbind(c(0, 0, 1), w), V), "column\\(s\\) 2")
        expect_error(run_focus(c(5, 1), cbind(c(0, 0, 1), w), V), "variance")
    }
    # units alone never make a variance unidentifiable
    d <- inference_data()
    tiny <- d$Omega %*% diag(c(1e-170, 1, 1e170, 1))
    expect_equal(estimate_cor(tiny, d$V)[[1]], d$W, tolerance = 1e-12)
})

test_that("bayes_factor scores a set by position or by name", {
    d <- inference_data()
    bf <- function(idx, z = d$Z, W = d$W, ...) bayes_factor(z, idx, W, ...)
    S <- d$W + 20 * tcrossprod(d$W[, c(3, 1)])
    want <- gaussian_log(d$Z, S) - gaussian_log(d$Z, d$W) +
        2 * log(1e-3) + 2 * log(1 - 1e-3)
    expect_equal(bf(c(3, 1)), want, tolerance = 1e-10)
    expect_equal(bf(c(3, 1), use_log = FALSE), exp(want), tolerance = 1e-9)
    expect_equal(bf(integer(0), prb = .2), 4 * log(.8))

    z <- stats::setNames(d$Z, letters[1:4])
    W <- d$W; dimnames(W) <- list(names(z), names(z))
    expect_equal(bf(c("c", "a"), z, W), want, tolerance = 1e-10)
    expect_equal(bf(c("c", "a"), z), want, tolerance = 1e-10)
    expect_error(bf(c("c", "a"), z, W[4:1, 4:1]), "idx_set")
    for (idx in list(c(1, 1), 0, 5, -1, 1.5, NA, TRUE, "a"))
        expect_error(bf(idx), "idx_set")
    expect_error(bf(c("a", "a"), z), "idx_set")
    expect_error(bf("e", z), "idx_set")
})

test_that("bayes_factor rejects invalid correlations, scores and priors", {
    bf <- function(z = c(2, 1), W = diag(2), ...) bayes_factor(z, 1, W, ...)
    expect_error(bf(W = diag(3)), "wcor")
    expect_error(bf(W = matrix(c(1, .2, .3, 1), 2)), "symmetric")
    expect_error(bf(W = 2 * diag(2)), "unit diagonal")
    expect_error(bf(W = matrix(c(1, 1.5, 1.5, 1), 2)), "semidefinite")
    expect_error(bf(c(5, -5), matrix(1, 2, 2)), "contradict")
    expect_error(bf(c(1, NA)), "finite")
    for (p in list(-1, Inf, NA, c(1, 2), "1"))
        expect_error(bf(prior_chisq = p), "prior_chisq")
    for (p in list(0, 1, NA, c(.1, .2))) expect_error(bf(prb = p), "prb")
    expect_error(bf(use_log = NA), "use_log")
    expect_error(bf(c(300, 0), use_log = FALSE), "overflow")
})

test_that("twas_finemap validates its settings and keeps the score column", {
    res <- data.frame(id = 1:2, score = c(1, 6), Z = c("x", "y"))
    run <- function(...) twas_finemap(res, "score", diag(2), diag(2),
                                      intercept = FALSE, ...)
    got <- run()
    expect_identical(names(got)[1:3], names(res))
    expect_identical(got$score, c(6, 1))
    expect_identical(got$Z, c("y", "x"))
    expect_error(twas_finemap(res, "none", diag(2), diag(2)), "one column")
    for (k in list(-1, 1.5, NA, Inf, 1:2))
        expect_error(run(max_enum = k), "max_enum")
    for (cut in list(0, 1.1, NA)) expect_error(run(cutoff = cut), "cutoff")
    expect_error(run(verbose = NA), "verbose")
    expect_error(twas_finemap(res, "score", diag(2), diag(2), intercept = 1),
                 "intercept")
})

test_that("ties are measured from the best configuration of their group", {
    # log Bayes factors fall by .7e-10 per feature: the third is tied with the
    # second but not with the first
    Z <- sqrt(36 - c(0, .7, 1.4) * 1e-10 * 2 * 41 / 40)
    got <- run_focus(Z, diag(3), diag(3), intercept = FALSE, max_enum = 1,
                     cutoff = .5)
    expect_identical(got$in_cred_set, c(TRUE, TRUE, FALSE))
})

test_that("get_resid is GLS and never returns an infinite intercept score", {
    d <- inference_data()
    swld <- estimate_cor(d$Omega, d$V, intercept = TRUE)[[2]]
    x <- rowSums(swld); Wi <- solve(d$W)
    alpha <- sum(x * (Wi %*% d$Z)) / sum(x * (Wi %*% x))
    r <- d$Z - alpha * x
    got <- get_resid(d$Z, swld, d$W)
    expect_equal(got[[1]], matrix(r, 1), tolerance = 1e-10)
    expect_equal(got[[2]], tolerance = 1e-10, matrix(
        alpha * sqrt(sum(x * (Wi %*% x)) / (sum(r * (Wi %*% r)) / 3))))

    # scores proportional to the intercept leave no residual variation
    exact <- get_resid(1:3, diag(1:3), diag(3))
    expect_equal(exact, list(matrix(0, 1, 3), matrix(NA_real_)))
    # an intercept that nearly cancels, or that lies in the null space
    expect_warning(
        near <- get_resid(c(5, 1), rbind(c(1, -1 + 1e-12), c(1, -1 - 1e-12)),
                          diag(2)), "degenerate")
    expect_identical(near, list(matrix(c(5, 1), 1), matrix(NA_real_)))
    W <- diag(3); W[1, 2] <- W[2, 1] <- 1
    expect_warning(null <- get_resid(c(1, 1, 2), diag(c(1, -1, 0)), W),
                   "degenerate")
    expect_equal(null[[1]], matrix(c(1, 1, 2), 1))

    expect_error(get_resid(1:3, diag(2), diag(3)), "swld")
    expect_error(get_resid(1:3, diag(3), diag(2)), "wcor")
})

test_that("conditional tests reject scores that contradict the LD", {
    V <- matrix(c(1, 1, .2, 1, 1, .2, .2, .2, 1), 3)
    run <- function(z) conditional_test(c(1, 0, 1), cbind(c(1, 0, 0), c(0, -1, 0)),
                                        V, z, "G", c("a", "b"))$Z
    expect_error(run(c(3, -3, 1)), "contradict")
    got <- run(c(3, 3, 1))
    expect_equal(got[4:6], rep((1 - .2 * 3) / sqrt(1 - .2^2), 3), tolerance = 1e-10)
    expect_error(conditional_test(1, matrix(1), diag(1), Inf, "G", "a"), "finite")
})
