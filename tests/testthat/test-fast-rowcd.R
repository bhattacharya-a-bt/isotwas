# The compiled solver sweeps from the residuals and, once X'X would have paid
# for itself, from X'X. The two make the same updates, so they must agree.

test_that("residual and covariance modes of the compiled solver agree", {
  X <- scale(sim_geno(120, 60, 1), scale = FALSE)
  Y <- scale(sim_expr(X, 3, 2), scale = FALSE)
  B0 <- withr::with_seed(3, matrix(stats::rnorm(60 * 3, 0, .01), 60, 3))
  S <- matrix(.3, 3, 3); diag(S) <- 1
  solve_with <- function(budget, pars, L) {
    cd <- .cd_data(X, Y)
    cd$budget <- budget
    fit <- .cd_solve(cd, pars, L, B0, max_iter = 300, tol = 1e-8)
    expect_true(fit$converged)
    expect_identical(is.null(cd$G), budget == Inf)
    fit$B
  }
  for (lam in c(0.2, 0.02)) {
    for (L in list(NULL, .compute_laplacian(S))) {
      pars <- c(lam * .5, lam * .5, .4)
      a <- solve_with(Inf, pars, L)
      expect_gt(sum(a != 0), 0)
      # X'X formed after the first sweep, and after several
      expect_equal(solve_with(0, pars, L), a, tolerance = 1e-10)
      expect_equal(solve_with(3 * 119 * 60 * 3, pars, L), a, tolerance = 1e-10)
    }
  }
})
