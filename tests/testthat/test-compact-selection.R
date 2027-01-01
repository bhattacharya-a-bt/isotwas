# Which fits may be selected, and what happens when none may, or when a
# parallel worker fails.

test_that("only a finite score with weights can win, first maximum first", {
  expect_b_wins <- function(r2s, n_snps = rep(1L, length(r2s))) {
    mods <- lapply(seq_along(r2s), function(j) {
      mk_model(LETTERS[j], r2s[j], n_snps = n_snps[j])
    })
    for (empty_r2 in c(-Inf, 0)) {
      best <- get_best_isotwas(mods, 1, empty_r2)$best_methods
      expect_identical(best$best_method, "B")
    }
  }
  expect_b_wins(c(Inf, 0.3))                       # Inf used to win
  expect_b_wins(c(NaN, -0.2, -0.3))
  expect_b_wins(c(0.4, -0.01), c(0L, 2L))          # empty_r2 = 0 let A win
  expect_b_wins(c(-0.3, -0.1, -0.1))
})

test_that("a transcript without a winner has no label, scores or weights", {
  first <- mk_model("A", c(NA, 0.5))      # weights, but no usable score
  second <- mk_model("B", c(0.4, 0.2), n_snps = c(0L, 1L))
  for (empty_r2 in c(-Inf, 0)) {
    got <- get_best_isotwas(list(first, second), 2, empty_r2)
    expect_identical(got$best_methods$best_method, c(NA, "A"))
    expect_identical(got$best_methods$r2, c(NA, 0.5))
    expect_identical(got$summary$r2, c(NA, 0.5))
    expect_identical(got$summary$pvalue, c(NA, 0.05))
    expect_identical(got$summary$n_snps_selected, c(0L, 1L))
    expect_identical(unname(got$r2_comparison[1, ]), rep(empty_r2, 2))
    expect_identical(got$transcripts$t1$predicted,
                     first$transcripts$t1$predicted)

    # as an entry of a second selection, it does not win there either
    again <- get_best(list(got, mk_model("C", c(-0.1, 0.1))), 2, empty_r2)
    expect_identical(again$best_methods$best_method, c("C", "A"))
    alone <- get_best(list(got), 2, empty_r2)
    expect_identical(alone$best_methods, got$best_methods)
  }
})

test_that("a transcript without weights has P = 1, and one without a winner NA", {
  y <- withr::with_seed(508, stats::rnorm(30))
  Y <- cbind(t1 = y, t2 = y, t3 = y)
  w <- tibble::tibble(SNP = "rs1", Weight = .1)
  # already empty, emptied here, and kept
  mod <- create_isotwas_model("A", list(
    t1 = create_transcript_model("t1", w[0, ], 0, 1e-9, -y),
    t2 = create_transcript_model("t2", w, .3, 1e-9, -y),
    t3 = create_transcript_model("t3", w, .3, 1e-9, y)), 30, 1)
  got <- .drop_null_fits(mod, Y)
  expect_identical(got$summary$pvalue, c(1, 1, 1e-9))
  expect_identical(got$summary$r2, c(0, 0, .3))
  expect_identical(unname(sapply(got$transcripts, `[[`, "pvalue")),
                   got$summary$pvalue)
  expect_identical(lapply(got$transcripts, `[[`, "predicted"),
                   lapply(mod$transcripts, `[[`, "predicted"))

  # nested scoring of a selection must not give a no-winner a score
  best <- get_best(list(got), 3)
  X <- matrix(y + withr::with_seed(509, stats::rnorm(30)))
  nested <- .nest_cv(best, X, Y, lapply(1:3, function(k)
    which(rep_len(1:3, 30) != k)), function(X, Y, folds, seed)
      matrix(c(0, 0, 1), 1), seed = 1)
  for (m in list(best, nested)) {
    out <- .drop_null_fits(m, Y)
    expect_identical(is.na(out$summary$r2), c(TRUE, TRUE, FALSE))
    expect_identical(is.na(out$summary$pvalue), c(TRUE, TRUE, FALSE))
    for (tx in out$transcripts[1:2]) {
      expect_identical(tx[c("r2", "pvalue", "method")],
                       list(r2 = NA_real_, pvalue = NA_real_, method = NA_character_))
    }
    expect_identical(lapply(out$transcripts, `[[`, "predicted"),
                     lapply(m$transcripts, `[[`, "predicted"))
  }
})

test_that("an already empty fit keeps a negative or NA R2, not a positive one", {
  y <- withr::with_seed(511, stats::rnorm(30))
  w <- tibble::tibble(SNP = "rs1", Weight = .1)
  r2 <- c(.3, 0, -.2, NA, -.2)
  mod <- create_isotwas_model("A", lapply(c(t1 = 1, t2 = 2, t3 = 3, t4 = 4,
                                            t5 = 5), function(i) {
    # the last one has weights, and is emptied here
    create_transcript_model(paste0("t", i), if (i == 5) w else w[0, ], r2[i],
                            1e-9, -y)
  }), 30, 1)
  got <- .drop_null_fits(mod, matrix(y, 30, 5))
  want <- c(0, 0, -.2, NA, 0)
  expect_identical(got$summary$r2, want)
  expect_identical(unname(sapply(got$transcripts, `[[`, "r2")), want)
  expect_identical(got$summary$pvalue, rep(1, 5))
  expect_identical(got$summary$n_snps_selected, rep(0L, 5))
})

test_that("the driver reports a run in which no transcript has a winner", {
  # With no weights the predictions are fold means. They vary, and gave gene
  # weights of about -4. The verbose summary also stopped on the NaN mean.
  d <- withr::with_seed(504, mk_xy(60, 8, 2))
  noise <- withr::with_seed(505, matrix(stats::rnorm(120), 60, 2,
                                        dimnames = dimnames(d$Y)))
  flat <- replace(noise, TRUE, .1)
  run <- function(Y, method, ...) {
    compute_isotwas(d$X, Y, gene_exp = rowSums(noise), Y.rep = Y,
                    id = seq_len(60), method = method, run_all = FALSE,
                    omega_nlambda = 2, predict_nlambda = 3, sgl_nlambda = 3,
                    seed = 1, folds = rep_len(1:5, 60), ...)
  }
  rownames(noise) <- rownames(flat) <- rownames(d$X) <- NULL
  for (mode in c("plain", "nested")) {
    expect_no_warning(msg <- capture_messages(
      res <- run(flat, c("mrce_lasso", "sgl"), cv_mode = mode)))
    expect_match(msg, "No transcript has a usable model", all = FALSE)
    expect_false(any(grepl("BEST.*NaN|NaN.*BEST|Inf", msg)))
    expect_identical(names(res$comparison), c("Transcript", "mrce_lasso", "sgl"))
    expect_identical(res$best_models$best_methods$best_method, c(NA_character_, NA))
    expect_identical(res$tx2gene$Weight_tx2gene, c(0, 0))
    expect_true(all(is.na(res$tx2gene$R2)))
  }
})

test_that("a method that ran keeps an all-NA column, and a failed one has none", {
  d <- withr::with_seed(506, mk_xy(60, 8, 2))
  empty <- mk_model("univariate_blup", c(0, 0), colnames(d$Y), n_snps = 0L)
  empty$transcripts <- lapply(empty$transcripts, function(tx) {
    replace(tx, "predicted", list(rep_len(c(1, 5, 9), 60)))
  })
  class(empty) <- "isotwas_model"
  local_mocked_bindings(univariate_blup = function(...) empty,
                        multivariate_spls = function(...) stop("boom"))
  msg <- capture_messages(res <- compute_isotwas(
    d$X, d$Y, gene_exp = rep_len(c(1, 5, 9), 60), Y.rep = d$Y, id = seq_len(60),
    method = c("spls", "univariate"), univariate_methods = "blup",
    run_all = FALSE, seed = 1))
  expect_identical(names(res$comparison), c("Transcript", "univariate"))
  expect_true(all(is.na(res$comparison$univariate)))
  expect_match(msg, "univariate +NaN\n$", all = FALSE)
  expect_match(res$failed_methods$method, "spls")
  # the empty fits' predictions equal the gene, but carry no SNPs
  expect_identical(res$tx2gene$Weight_tx2gene, c(0, 0))
})

test_that("scoring a constant is 0, without lm's warning", {
  x <- withr::with_seed(507, stats::rnorm(20))
  for (method in c("refit", "oos")) {
    expect_no_warning(got <- .score_r2(rep(.1, 20), x, method))
    expect_identical(got, list(R2 = 0, P = 1))
  }
  expect_no_warning(got <- .score_r2(x, rep(.1, 20)))
  expect_identical(got, list(R2 = 0, P = 1))
})

test_that("fewer than 3 samples score 0", {
  for (method in c("refit", "oos")) for (n in 1:2) {
    x <- as.numeric(seq_len(n))
    expect_no_warning(got <- .score_r2(x, 2 * x, method))
    expect_identical(got, list(R2 = 0, P = 1))
    expect_identical(.score_r2(x, 2 * x, method, pvalue = FALSE),
                     list(R2 = 0, P = NA_real_))
  }
  expect_gt(.score_r2(c(1, 2, 4), 1:3)$R2, 0)
})

test_that("missing observations are left out of the score", {
  obs <- withr::with_seed(513, stats::rnorm(20))
  pred <- obs + withr::with_seed(514, stats::rnorm(20))
  gaps <- replace(obs, c(2, 7), NA)
  for (method in c("refit", "oos")) {
    want <- .score_r2(obs[-c(2, 7)], pred[-c(2, 7)], method)
    expect_true(is.finite(want$R2))
    expect_identical(.score_r2(gaps, pred, method), want)
    # a prediction for an unobserved sample is not used
    expect_identical(.score_r2(gaps, replace(pred, c(2, 7), c(NA, Inf)), method),
                     want)
    # fewer than 3 observed samples
    expect_identical(.score_r2(c(1, NA, 2, NA), 1:4, method), list(R2 = 0, P = 1))
  }
})

test_that("a nonfinite prediction or infinite observation cannot be selected", {
  x <- withr::with_seed(515, stats::rnorm(20))
  for (method in c("refit", "oos")) {
    for (bad in c(NA, NaN, Inf, -Inf)) {
      pred <- replace(x, 3, bad)
      expect_no_warning(got <- .score_r2(x, pred, method))
      expect_identical(got, list(R2 = NA_real_, P = 1))
      expect_identical(.score_r2(x, pred, method, pvalue = FALSE),
                       list(R2 = NA_real_, P = NA_real_))
    }
    for (bad in c(Inf, -Inf)) {
      expect_no_warning(got <- .score_r2(replace(x, 3, bad), x, method))
      expect_identical(got, list(R2 = NA_real_, P = 1))
    }
  }
  expect_identical(.eligible_r2(.score_r2(x, replace(x, 3, NA))$R2, matrix(1)),
                   NA_real_)
})

test_that("multi_enet names unnamed SNPs by input column", {
  d <- withr::with_seed(510, mk_xy(60, 8, 2))
  named <- unnamed <- unname(d$X)
  colnames(named) <- paste0("SNP", 1:8)
  for (mode in c("plain", "nested")) {
    run <- function(X) multivariate_elasticnet(
      X, d$Y, NULL, verbose = FALSE, seed = 1, folds = rep_len(1:3, 60),
      cv_mode = mode)
    m <- run(unnamed)
    expect_identical(rownames(m$coef), colnames(named))
    expect_gt(nrow(m$transcripts[[1]]$weights), 0)
    expect_identical(m, run(named))
  }
})

test_that("the driver names unnamed SNPs for BLUP", {
  d <- withr::with_seed(512, mk_xy(60, 8, 2))
  named <- unnamed <- unname(d$X)
  colnames(named) <- paste0("SNP", 1:8)
  run <- function(X) compute_isotwas(
    X, d$Y, Y.rep = d$Y, id = seq_len(60), method = "univariate",
    univariate_methods = "blup", run_all = FALSE, verbose = FALSE, seed = 1,
    folds = rep_len(1:3, 60))$best_models
  best <- run(unnamed)
  weights <- best$transcripts[[1]]$weights
  expect_identical(names(weights), c("SNP", "Weight"))
  expect_identical(weights$SNP, colnames(named))
  expect_identical(best, run(named))
})

test_that("a transcript the first model lacks is still selected", {
  a <- mk_model("A", c(0.5, 0.1))
  a$transcripts$t2 <- NULL
  got <- get_best_isotwas(list(a, mk_model("B", c(0.2, -0.8))), 2)
  expect_identical(got$best_methods$best_method, c("A", "B"))
})

test_that("get_best applies the same rule to the old list format", {
  entry <- function(r2, n) {
    list(Transcript = "t", Model = data.frame(SNP = rep("rs1", n),
                                              Weight = rep(1, n)),
         R2 = r2, P = 0.05, Pred = 1:3)
  }
  got <- get_best(list(list(entry(0.4, 0), entry(NA, 2)),
                       list(entry(-0.1, 1), entry(0.3, 0))), G = 2)
  expect_identical(got[[1]], entry(-0.1, 1))
  expect_identical(got[[2]]$R2, NA_real_)
  expect_identical(got[[2]]$P, NA_real_)
  expect_identical(nrow(got[[2]]$Model), 0L)
})

test_that("multi_enet does not prefer a null alpha to a usable one", {
  # A null alpha scored 0, beat a negative adjusted R2, and was then emptied.
  d <- withr::with_seed(501, mk_xy(80, 20, 6, h2 = 0.02))
  foldid <- rep_len(1:5, 80)
  m <- multivariate_elasticnet(d$X, d$Y, NULL, verbose = FALSE, seed = 1,
                               folds = foldid)
  fits <- lapply(c(0, 0.5, 1), function(a) {
    cv <- glmnet::cv.glmnet(d$X, d$Y, foldid = foldid, family = "mgaussian",
                            alpha = a, standardize = FALSE, keep = TRUE)
    list(pred = cv$fit.preval[, , match(cv$lambda.min, cv$glmnet.fit$lambda)],
         coef = sapply(coef(cv, s = "lambda.min"), function(b) b[-1]))
  })
  negative <- 0
  for (j in 1:6) {
    r2 <- vapply(fits, function(f) {
      r <- suppressWarnings(stats::cor(f$pred[, j], d$Y[, j]))
      if (is.na(r) || r <= 0 || all(f$coef[, j] == 0)) return(NA_real_)
      1 - (1 - r^2) * 79 / 78
    }, numeric(1))
    tx <- m$transcripts[[j]]
    if (all(is.na(r2))) {
      expect_identical(nrow(tx$weights), 0L)
      next
    }
    best <- fits[[which.max(r2)]]
    expect_equal(tx$r2, max(r2, na.rm = TRUE), tolerance = 1e-8)
    expect_equal(unname(tx$predicted), unname(best$pred[, j]), tolerance = 1e-8)
    expect_equal(unname(m$coef[, j]), unname(best$coef[, j]), tolerance = 1e-8)
    negative <- negative + (anyNA(r2) && tx$r2 < 0)
  }
  expect_gt(negative, 0)                  # the fixture has the failure case
})

test_that("a failed or dead parallel worker is an error", {
  skip_on_os("windows")
  run <- function(bad) {
    .mclapply_seeded(1:4, function(i) if (i == 3) bad() else i,
                     mc.cores = 2, seed = 1)
  }
  withr::with_seed(502, {
    before <- .Random.seed
    expect_error(suppressWarnings(run(function() stop("boom"))), "boom")
    expect_error(suppressWarnings(run(function() {
      tools::pskill(Sys.getpid(), tools::SIGKILL)
    })), "worker died")
    expect_identical(.Random.seed, before)
  })
})

test_that("cv.joinet and cv.glmnet folds report a failed worker", {
  # joinet's error text used to be stored as the fold's predictions
  skip_on_os("windows")
  d <- withr::with_seed(503, mk_xy(60, 10, 2))
  parent <- Sys.getpid()
  in_worker <- function(f) {
    force(f)                              # before the name is mocked
    function(...) if (Sys.getpid() != parent) stop("boom") else f(...)
  }
  local_mocked_bindings(.joinet_fit = in_worker(.joinet_fit),
                        .glmnet_compressed = in_worker(.glmnet_compressed))
  withr::local_options(isotwas.glmnet_compress = TRUE)
  expect_error(suppressWarnings(.cv_joinet(d$X, d$Y, 3, 3, n.cores = 2)),
               "parallel worker failed: boom")
  expect_error(suppressWarnings(
    .cv_glmnet(d$X, d$Y, rep_len(1:4, 60), "mgaussian", n.cores = 2)),
    "parallel worker failed: boom")
})
