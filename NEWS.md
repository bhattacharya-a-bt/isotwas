# isotwas 2.0.0.9000

* When SuSiE credible sets contain fewer than two distinct SNPs,
  `finemap_regress()` and `compute_finemap_regress()` now supplement them
  with each transcript's two highest-PIP SNPs, where available.
* Seeded standalone training calls restore the caller's random number
  stream, including on error. Previously, fitting with the same seed in a
  simulation loop could make successive simulated datasets identical.
* MRCE shares each training fold's SNP cross-product across precision
  candidates and releases it before the next fold. Each parallel worker
  can hold a separate cross-product.
* MRCE estimates precision paths within training samples, including inner
  folds. MRCE, sparse group lasso, graph regression and fast L21 compare
  fractions of training-specific penalty maxima. Fixed penalties stay
  absolute. Only finite scores from nonempty models can win.
* Correct the sparse group and graph updates, fit stacking weights on the
  simplex, handle rank loss in sparse PLS and refine the BLUP variance ratio.
  Sparse PLS now uses the scoring folds to tune the full-data fit. It warns
  and uses the last iterate if a direction cycles or fails to meet the
  absolute tolerance of 1e-4 within 100 updates.
* `p_screen()` and `p_confirm()` reject unusable input. Their methods are
  unchanged. The documentation now describes screening as ACAT, not P_ACT,
  and states its limits at finite thresholds and the assumptions behind
  modified Shaffer confirmation.
* Both conditional tests standardize the residual gene predictor.
  Fine-mapping includes the null in posterior normalization and builds
  credible sets from configurations. Use `intercept = FALSE` to assess
  sensitivity to the historical common-effect adjustment.

* **CV default:** `compute_isotwas()` and the fitters now default to
  `cv_mode = "plain"`. Set `"nested"` to retune inside outer folds.
  Scores and model selection can change. Multivariate elastic net now
  reports each transcript's P-value for its winning alpha.
* **Allele alignment:** `burdenTest()` checks both alleles, recognizes
  opposite strands and reorients LD when supplied with a coding map.
  Provide GWAS and model alleles or explicitly confirm `prealigned = TRUE`.
  The default palindrome rule uses nearby strand matches.
* **Permutation default:** `burdenTest()` and `burdenTest_all()` now
  place weights across the full cis training window and recompute LD
  variance for each placement. Supply `window = list(snp, z, R)`.
  Without a window, the association is still tested and `permute.P`
  is `NA`. Use `perm_method = "selected"` for the previous SNP set.
  Fix the counted allele for every SNP
  before testing: selected permutations use model coding and window
  permutations use training-window coding. Recoding individual SNPs can
  change the permutation P-value even when the burden Z is unchanged.
  Both tests count ties in the tail,
  exclude invalid variances and support seeded Monte Carlo sampling.
  An inconsistent window leaves `permute.P` missing; check `perm_status`.
* Dense weight placements use batched matrix products. Batch tests reuse
  GWAS, LD and window preparation across transcripts.
* **Input and output checks:** conflicting duplicate keys and mixed-feature
  tables raise errors. Numeric factors use their labels. Explicit Z scores
  take precedence over beta and SE. Results include filtering counts,
  retained weight coverage and permutation diagnostics. Inspect `status`
  and report exclusions before passing finite P-values to `p_screen()`.

## Faster model training, same estimates

Seven fitting routines are reimplemented to do the same computation with
less work. Each reproduces what it replaces: the same folds and random
numbers, tuning grids, update order and stopping rules. Fitted weights,
cross-validated predictions and R-squared agree to rounding error except
where noted. `tests/testthat/test-fast-*.R` check each against the
original. `benchmarks/` (not installed) has the timing script, and the
speed-ups below were measured with it (OpenBLAS, one core, simulated
genes).

* The glmnet-based methods (`multivariate_elasticnet()`,
  `univariate_elasticnet()`, `multivariate_joinet()`, `multivariate_stacking()`)
  can fit each elastic-net path on compressed rows. A gaussian or mgaussian
  path depends on the data only through the centred X'X, X'Y and Y'Y, so
  `R/glmnet_compress.R` replaces the n rows by rank(X) + 1 rows per response
  (rank(X) + q for mgaussian) with the same cross-products, from a pivoted
  Cholesky factor of X'X, and calls `glmnet()` on those. Each training fold's
  cross-products are the full ones minus its held-out rows. `.cv_glmnet()`
  reproduces `cv.glmnet(keep = TRUE)` around these fits with the same folds,
  lambda interpolation and choice of `lambda.min`. With `verbose = TRUE`,
  `multivariate_elasticnet()` and `multivariate_joinet()` no longer print
  glmnet's progress bars, and `par = TRUE` runs their folds with `mclapply()`
  rather than a doParallel backend, as `univariate_elasticnet()` already did
  (so serially on Windows). joinet is reimplemented in
  R (`R/joinet_fast.R`) the same way, with joinet 1.0.0's random draws, and no
  longer fits an unused mgaussian model in every external fold; joinet moves
  to Suggests. Results agree with the originals to 1e-11 to 1e-14, and are
  identical where the original rows are used.

  Called on their own, the methods compress only with
  `options(isotwas.glmnet_compress = TRUE)` (for `compute_isotwas()`, see
  below). It then applies wherever it removes enough rows (p + q + 1 at most
  `getOption("isotwas.glmnet_compress_ratio", 0.75)` times the training fold
  size), never depending on timings, so a rerun gives identical results. It
  saves glmnet time roughly in proportion to the rows removed, while building
  the rows is BLAS work, so whether it is faster depends on the BLAS. With
  OpenBLAS on the cluster, at n = 2011, the four methods ran 1.2-2.3x as fast
  at p = 550-850 and 0.9-1.5x at p = 1150. With R's reference BLAS, building
  the rows can cost more than it saves (at p = 850: 0.5-1.3x, slowest for
  `univariate_elasticnet()`, whose fold designs each serve one transcript).

  Inside `compute_isotwas()` with the shared folds (see Changes to fitted
  models) or folds given in `folds`, compression is on by default, and the
  glmnet-based methods share the cross-products and designs built for the
  same rows: each fold's design is built once for multi_enet's three alphas,
  every transcript of univariate_enet and stacking's base learners. A run
  with the four methods
  at n = 2011 ran 1.5-1.8x as fast as before with OpenBLAS at p = 550-850
  and 0.9-1.6x at p = 1150, and 0.91-1.33x as fast with R's reference BLAS
  (slowest for a single transcript, where only univariate_enet uses each
  design).
  `options(isotwas.glmnet_compress = FALSE)` turns compression off. It is
  documented under Details in `?compute_isotwas`.

* `univariate_blup()` no longer calls `rrBLUP::mixed.solve()` once per
  transcript. It decomposes each training set once, shares that across
  transcripts, and runs `mixed.solve()`'s REML search on it. Fitted values
  agree with `mixed.solve()` to about 1e-6 relative. 29-142x faster in local
  timings, more at larger n. Its model has also changed (see Changes to
  fitted models). rrBLUP moves to Suggests.

* `univariate_susie()` no longer calls `susieR::susie()` on a sparse copy of
  the dosages. `.susie_fit()` runs the same IBSS iterations as susieR 0.14.2
  (the CRAN release) for this fixed-prior-variance configuration, whatever
  susieR version is installed (see Changes to fitted models). It forms X'r
  from X'y and the training set's standardised X'X (or from cached fitted
  values when p > n). The training sets' X'X come from one full crossprod
  minus the held-out rows. Agrees with susieR 0.14.2's `susie()` to 1e-15,
  iteration count included. 2.8-7.5x faster.

* `multivariate_spls()` no longer calls `spls::cv.spls()` and `spls::spls()`.
  `.cv_spls()` and `.spls_fit()` reproduce them for the arguments
  multivariate_spls uses, calling `pls::simpls.fit()` directly instead of
  through a model frame, centring each training set once for all nine `eta`,
  and forming the direction vectors' Z Z' v products as Z (Z' v). Results are
  bit-identical in every benchmark. 2.4-10x faster, more at larger p. `pls`
  is now in Imports.

* `multivariate_sgl()`, `multivariate_mtlasso()` (L21 backend) and
  `multivariate_graph_reg()` share one compiled block coordinate-descent solver
  (`src/rowcd.c`). It makes the same row updates in the same order as the R
  solvers, which are kept as `.fit_sgl_r()`, `.fit_mtl_l21_r()` and
  `.fit_graph_reg_r()`. The gradient comes from X'X, updated by one column when a
  row changes, rather than from three n x q residual updates per SNP.
  graph_reg's per-SNP q x q `solve()` becomes a product with the Laplacian's
  eigenvectors. Each training set's X'X is the full X'X minus its held-out
  rows. Above `getOption("isotwas.gram_max_p", 5000)` SNPs the solver works
  from residuals instead. Agrees with the R solvers to 1e-14. 7-67x faster.

* MRCE's coordinate descent (`rblasso()`) uses a new kernel,
  `src/mrce-fast.c`. `blasso()` updates all p*q soft-threshold values whenever
  one coefficient changes. The new kernel keeps S B instead, which one change
  touches in one column, and forms each soft-threshold value when it is
  visited. Agrees with `blasso()` to 1e-14 with the same iteration counts,
  warm starts included. `options(isotwas.mrce_reference = TRUE)` restores
  the old kernel. `compute_isotwas()` computes each fold's variance filters
  and cross-products once for all `omega_nlambda` Omegas. It also computes the
  cor.test p-value only at the selected lambda, the only one used. 3.4-7.2x
  faster for one Omega, 4.5-7.1x for `compute_isotwas()`'s 10 Omegas.

* `univariate_elasticnet()`, `univariate_blup()` and `univariate_susie()` no
  longer run a `cor.test()` they discard when scoring R-squared.

## Changes to fitted models

* `univariate_susie()`'s cross-validated predictions now include each fold's
  intercept. **This changes its cross-validated R-squared and p-values, and so
  which method `compute_isotwas()` selects.** Without it the scores depended on
  which allele was counted. SuSiE's weights do not change.

* `compute_finemap_regress()`'s cross-validated predictions also include each
  fold's intercept, which changes its R-squared and p-values in the same way.
  A SNP that the regression drops as collinear now counts as a zero effect in
  that fold; before, it set the whole fold's predictions to 0. The model fitted
  to all samples does not change.

* Set `cv_mode = "nested"` to score tuned methods on outer folds.
  **This can change cross-validated R-squared, P-values and the method
  selected for each transcript.** Each method still estimates weights
  from the full sample, though which fits are emptied can change.

  Plain CV scores methods using the same predictions used for tuning:
  `univariate_elasticnet()` and `multivariate_elasticnet()` by glmnet's
  `lambda.min` (and, for the latter, each transcript's best alpha);
  `multivariate_sgl()`, `multivariate_mtlasso()` and
  `multivariate_graph_reg()` by their best penalty on the same folds;
  `compute_mrce()` and `compute_isotwas()`'s mrce_lasso by the best lambda
  and Omega; `multivariate_spls()` by K and eta chosen by CV on all
  samples; and `multivariate_stacking()` by base-learner penalties and
  stacking weights fitted to all samples. This can inflate R-squared,
  especially for methods that search more settings.

  In nested mode, each fold repeats tuning and fitting on that
  fold's training samples alone, with inner folds drawn from them, and the
  fit predicts the held-out samples. All methods use the same inner folds,
  except mtlasso's RMTL backend, whose `cvMTL()` draws its own. Each fold's
  intercept is the fit's own: glmnet's, spls's, RMTL's, or for the methods
  that centre their data, that of the fold's training samples. sgl, mtlasso
  and graph_reg no longer centre each fold by all samples' means.
  `multivariate_joinet()` was already nested, and `univariate_blup()` and
  `univariate_susie()` tune nothing outside their folds. Selection across
  methods, and among the univariate methods, still takes the best score.
  A method called without `folds` draws its outer folds as
  `compute_isotwas()` draws its shared ones.

  Nested CV adds one refit per outer fold. In simulations
  (300 samples, 150 SNPs, 3 transcripts; 40 genes of pure noise and 40 with
  3 causal SNPs) with univariate (enet and SuSiE), mtlasso, graph_reg, spls
  and sgl, the share of pure-noise transcripts whose selected model scored
  above 0.01 fell from 17.5% to 10%; under noise, mtlasso, sgl and
  graph_reg no longer won far more often than spls; and `compute_isotwas()`
  took about five times as long.

* `univariate_blup()` now uses the standard ridge-BLUP prior, K = I, as in
  `rrBLUP::mixed.solve(y, Z = X, K = diag(m))`. **This changes published
  models.** The old prior, K = X'X / (m - 1) on uncentred dosages, pulled
  the weights towards the vector of allele frequencies. When the cis signal
  was weak, nearly all weights took the same sign, in proportion to ALT
  allele frequency, so the model predicted a count of ALT alleles across the
  window rather than a cis effect. In simulations this happened in 59% of
  fits to pure noise, and none with the new prior, which also predicted
  simulated cis signal about twice as well.

  The cross-validated predictions now also include each fold's intercept,
  which can move the cross-validated R-squared slightly. Because BLUP's
  R-squared takes part in model selection, `compute_isotwas()` can select a
  different method for some transcripts. To reproduce models trained with
  earlier versions, install the last commit before this change:
  `remotes::install_github("bhattacharya-a-bt/isotwas@438673e")`.

* `compute_isotwas()` gives every method the same cross-validation folds
  (`shared_folds = TRUE`, the default), so the cross-validated R-squared that
  `get_best_isotwas()` compares across methods come from the same splits. The
  folds are those drawn by `set.seed(seed)` then
  `caret::createFolds(1:N, k = nfolds, returnTrain = TRUE)`, which
  `univariate_blup()`, `univariate_susie()`, `compute_mrce()`,
  `multivariate_sgl()`, `multivariate_graph_reg()` and `multivariate_spls()`
  already drew for themselves, so their results do not change. The others
  did not: `multivariate_elasticnet()` drew a different fold set for each of
  its three alphas, `univariate_elasticnet()` one per transcript,
  `multivariate_joinet()` its own external folds, `multivariate_stacking()`
  folds drawn after its tuning had moved the random stream, and
  `multivariate_mtlasso()` a second set for scoring R-squared. With the same
  seed their R-squared, and for all but mtlasso their weights, now differ
  from earlier versions. mtlasso's R-squared now comes from the folds that
  chose its lambda, as every other method's does, so it can be slightly
  higher. `shared_folds = FALSE` restores each method's own draw, and
  `folds` takes the user's own folds (training-row indices per fold, or one
  fold label per sample). Each fitting function also gains `folds`; its
  default, `NULL`, keeps the function's own draw.

* `univariate_elasticnet()` and the final fit of `univariate_susie()` now fit
  an intercept. Both used `intercept = FALSE` on expression that still carries
  each feature's mean, so the weights largely reproduced the expression level
  rather than cis-genetic effects: dense, almost all one sign, with a sum that
  tracked the feature mean. Weights are now unchanged by adding a constant to
  expression. SuSiE's cross-validation folds already fitted an intercept, so
  its reported R-squared did not describe the weights it returned.

* A cross-validated prediction that is constant or not positively correlated
  with expression now scores an R-squared of 0, and its model is emptied, as
  for a model that selected no SNPs. `calc.r2()` and the univariate methods
  score by the adjusted R-squared of `lm(obs ~ pred)`, which refits the slope,
  so an anti-correlated prediction used to score a positive R-squared. This
  happened mostly where cross-validation chose the null end of the lambda
  path: multi_enet at `alpha = 0` then returns weights of about 1e-38, which
  were kept and could win selection. Weights all below 1e-8 in absolute value
  are now also treated as empty. multi_enet's choice of `alpha` uses the same
  score, so it changes too.

* A warm-started MRCE lasso fit now converges to the lasso solution.
  `rblasso()` started its soft-threshold values at M - S B0 Omega, which
  still holds each coefficient's own term S[r,r] Omega[c,c] B0[r,c].
  `blasso()` never updates an entry's soft value when that entry changes, so
  the offset stayed for the whole fit: restarting at the exact solution moved
  it, for example from 0.92 to 0 for the largest coefficient. `rblasso()` now
  adds the own term back. Cold starts are unchanged, so the final model at a
  given lambda is the same. The cross-validation fits along the lambda path
  are warm-started, so the chosen lambda and the reported cross-validated
  R-squared can change, in either direction and sometimes by a lot. On 16
  simulated genes (n = 300, p = 150, q = 4) the lambda changed for 4 of them
  and the mean R-squared went from 0.044 to 0.040. On the simulated gene of
  `benchmarks/` (n = 300, p = 400, q = 8) it rose for all 8 isoforms,
  by up to 0.31, with the same weights. Before the fix, the reported R-squared came from fits that were not
  the estimator whose weights were returned.

* `univariate_susie()` no longer depends on the installed susieR version. It
  used `susieR::susie()`'s defaults, and susieR 0.16.x (GitHub) runs IBSS
  differently from 0.14.2 (CRAN): a tolerance of 1e-4 rather than 1e-3, an
  ELBO decrease not counted as converged, prior log odds rather than log
  posterior odds 0 for a SNP with no variance (common within
  cross-validation folds), and trimming of null effects. It now always
  follows 0.14.2, so fits are unchanged for users of the CRAN release and
  change slightly for users of 0.16.x. `finemap_regress()` still calls
  `susieR::susie()` and so still follows the installed version.

* `compute_isotwas()` now defaults to `r2_scale = 'coherent'` (see New
  features). Clamped methods no longer win transcripts that no method
  predicts, and a transcript for which every model is empty is
  labelled `NA` instead of being assigned an empty model. The fitting
  functions' `floor_r2` now defaults to `FALSE` and `get_best_isotwas()`'s
  `empty_r2` to `-Inf`, to match. `r2_scale = 'legacy'` reproduces earlier
  selection.

* Under the default `r2_scale = 'coherent'`, `compute_isotwas()` now scores
  every method's cross-validated R-squared the same way: by the adjusted
  R-squared of `lm(obs ~ pred)`, as `calc.r2()` does. `mrce_lasso`, `sgl`,
  `mtlasso`, `stacking` and `graph_reg` used the out-of-sample R-squared
  `1 - SS_res/SS_tot`, which also penalises a prediction that is shrunk,
  scaled or shifted. On the same prediction it is never higher and can be far
  below 0 (MRCE's cross-validated predictions also left out the intercept;
  see below), so the `which.max` across methods favoured `multi_enet`,
  `joinet`, `spls` and `univariate`. A TWAS association does not depend on
  the scale of the prediction, so neither does the score now.

  The `r2_method` argument of those five fitting functions now defaults to
  `"refit"`. `compute_isotwas()` passes `"refit"` under `'coherent'` and
  `"oos"` under `'legacy'`, which reproduces the earlier scoring rules
  (mrce_lasso's numbers still change; see below).
  `compute_mrce()` also chooses lambda by the mean of this score across
  transcripts, so its lambda, weights and predictions can change. It now
  returns its lambda path (`lambda`), the value chosen (`best_lambda`) and the
  cross-validated R-squared along the path (`cv_r2`). The other four choose
  their penalties by mean squared error, so only the R-squared they report
  changes. On 20 simulated genes (70 transcripts) the winner changed for 14,
  10 of them from one of the other methods to one of these five.

* `compute_mrce()`'s cross-validated predictions now include each fold's
  intercept. The fits are on centred data and return the intercept
  `my - mx'B`, but the held-out predictions were `X %*% B` alone, off by
  roughly the expression mean. Under `"oos"` scoring that offset dominated:
  on 30 simulated genes (mean expression about 5) the reported R-squared
  averaged -19 and was unrelated to performance on new data, so lambda was
  chosen badly, and adding the intercept changed it for 28 genes and doubled
  the R-squared on independent test data (0.026 to 0.052). Under `"refit"`
  scoring, which fits its own intercept, it changed lambda for 2 of the 30.
  The weights at a given lambda are unchanged; the predictions, the reported
  R-squared and the lambda chosen change, under `r2_scale = 'legacy'` too.

* `compute_isotwas()`'s transcript-to-gene model now returns the weights of
  the model it reports. It cross-validated a relaxed lasso over
  `gamma = c(0, .25, .5, .75, 1)` and chose a gamma and lambda, then refitted
  an elastic net with `alpha` set to the chosen gamma, so the weights came
  from a different model than the reported R-squared. As gamma 0 was usually
  chosen, the weights were mostly ridge weights at a lambda tuned for the
  lasso. Each alpha in the same grid now gets a cross-validated path on the
  same folds, and the alpha and lambda with the best held-out adjusted
  R-squared give the weights. On 200 simulated genes the weights changed for
  nearly all of them and the R-squared on independent test data was about
  the same (0.030 vs 0.030, 0.105 vs 0.104).

* `compute_isotwas()`'s transcript-to-gene model changes its fitted weights
  in two cases.
  * A prediction whose SD is at most 1/100 of that of `gene_exp`
    (`getOption("isotwas.tx2gene_min_sd_ratio", 0.01)`) gets weight 0. glmnet
    standardises its predictors, so such a prediction got a weight of order
    one over its SD: -966 for one transcript in a fetal brain panel whose
    other weights were at most 1.1.
  * A lambda is a candidate only if its held-out predictions correlate
    positively with `gene_exp`. The adjusted R-squared ignores the sign, so on
    weak genes null-end lambdas, whose held-out predictions are the folds'
    training means, won with an R-squared of up to about 0.04 and weights of
    about 1e-37, or unpenalised `lm(gene ~ pred)` weights from a fallback
    that is now removed. Such a gene now gets either no model or one whose
    held-out predictions correlate positively with it, though its adjusted
    R-squared can still be negative.

  Each lambda's R-squared is now computed from a correlation instead of
  `lm()`, which makes the step about three times faster.

## Bug fixes

* `compute_finemap_regress()` no longer stops with "subscript out of bounds"
  when SNP names are not syntactic R names, such as `1:123:A:G`. The
  regression returned those names in backticks, which `finemap_regress()` now
  removes, so the `SNP` column of the fitted model matches the genotype names.

* The compressed glmnet fits gave a SNP that does not vary within a fold's
  training samples a variance of about -1e-16 rather than 0, hence a NaN
  scale, and glmnet stopped ("x has missing values"), failing
  `univariate_elasticnet()`, `multivariate_elasticnet()` or stacking for
  that gene. Nested cross-validation draws many more training sets, which
  makes this more common. Such a SNP is now left out of that fit, as glmnet
  does on the original rows.

* `compute_isotwas()` with `gene_exp` no longer stops with glmnet's "All used
  predictors have zero variance" (error 7777) when none of the selected
  models' cross-validated predictions varies, as when `sgl` runs alone on a
  gene it cannot predict. The transcript-to-gene model is then not fitted: its
  weights are 0 and its R-squared is `NA`.

* `compute_isotwas()` with `gene_exp` no longer stops with error 7777 when
  predictions are constant within the training samples of a fold.
  `multivariate_sgl()` predicts the full-data mean wherever it selects no SNP,
  so if it selects SNPs in one fold only, its predictions are constant in the
  fit that holds that fold out, and glmnet stops when every column of a fit
  is constant. Such a prediction now gets weight 0.

* `compute_isotwas()` with `gene_exp` now fits the transcript-to-gene model
  for a gene with one transcript, where it stopped with "x should be a matrix
  with 2 or more columns". It rejects a `gene_exp` of the wrong length or
  with missing values before fitting any model, and gives a prediction with
  missing values weight 0 with a warning.

* `compute_omega()` now calls `match.arg()` on `method`. Its documented default
  is `c('replicates','mean')`, which reached `if (method == 'mean')` as a
  length-2 condition — an error since R 4.2, so the exported function could not
  be called at its own default. An unrecognised `method` is now rejected by
  name instead of falling through both branches and returning `NULL`.

* `compute_omega()` releases its output sink with `on.exit()`. An error between
  `sink(tempfile())` and the closing `sink()` previously left the caller's
  console redirected for the rest of the session.

* `univariate_elasticnet(par = TRUE)` no longer fails with "object 'x' not
  found". The parallel branch built its list of responses from an undefined
  lowercase `x`. Because `compute_isotwas()` runs each method inside a
  `tryCatch`, this removed the whole `univariate` method from the comparison
  silently whenever `par = TRUE` and `verbose = FALSE` — and for a
  single-transcript gene, where the method set is forced to `univariate`, it
  meant "All methods failed".

* `compute_isotwas()` passes `omega_list$icov[[omega_nlambda]]` to the
  univariate methods, matching the multivariate ones. They previously received
  `omega_list[[omega_nlambda]]`, which indexes a component of the `huge` object
  itself rather than a precision matrix. This was inert at the default
  `scale = FALSE` and silently wrong at `scale = TRUE`.

* `compute_isotwas()` prunes all-NA columns from the comparison matrix with
  `drop = FALSE`, so a run in which only one method survives still returns a
  matrix rather than a vector.

* `compute_isotwas()` ignores `scale = TRUE` with a warning when `G == 1`. No
  isoform covariance is estimated for a single transcript, so `Omega` is `NULL`
  and scaling reached `eigen(NULL)`.

## Breaking changes

* `compute_blup()` is deprecated; use `univariate_blup()`. It now calls
  `univariate_blup()` and returns the result in its old list format, so it
  fits the new BLUP model (see Changes to fitted models) and, like
  `univariate_blup()`, returns an empty model with R-squared 0 when the
  cross-validated prediction does not track expression.

* Four fitting functions now label their output with the name the method
  appears under in the comparison table, so `model$method` can be matched
  against `colnames(result$comparison)` directly:

  | was | now |
  |---|---|
  | `multivariate_enet` | `multi_enet` |
  | `sparse_group_lasso` | `sgl` |
  | `mtlasso_l21` | `mtlasso` |
  | `graph_regularized` | `graph_reg` |

  The RMTL backend of `multivariate_mtlasso()` built its label as
  `paste0("mtlasso_", tolower(regularization))`, so it also emitted
  `mtlasso_trace` and `mtlasso_lasso`; all three are now `mtlasso`. The variant
  is recorded in `result$regularization` and on each transcript model as
  `$regularization`, so it survives into the selected model.

  Code that matches on the old strings needs updating. The univariate leaf
  labels (`univariate_enet`, `univariate_blup`, `univariate_susie`) are
  unchanged: they name members of the `univariate` ensemble rather than
  comparison columns.

## New features

* `compute_isotwas()` gains `univariate_methods`, the univariate fitters
  that the `"univariate"` method selects among for each transcript: any of
  `'enet'`, `'blup'` and `'susie'`. The default is all three, as before, so
  existing results reproduce. A single transcript, which is fitted by the
  univariate methods only, uses the same set. Leaving a fitter out also
  saves its fitting time.

* `compute_omega()` gains `method = 'residuals'`, which runs the graphical
  lasso on the within-sample deviations of `Y.rep` rather than on the fitted
  values of a fixed-effect fit on `id`. The existing `'replicates'` computes
  `H %*% Y.rep`, which replaces every replicate with its sample's mean, so the
  within-sample quantification noise is removed rather than extracted. At
  `R = 1` the design is square, the hat matrix is the identity, and
  `'replicates'` is identical to `'mean'`.

  `'replicates'` remains the default, so existing results reproduce.
  `'residuals'` requires at least two replicates per sample and errors
  otherwise, since the within-sample covariance is unidentifiable at `R = 1`.

* `compute_isotwas()` gains `r2_scale`. Methods are compared by a `which.max`
  over a transcripts-by-methods matrix of cross-validated R-squared, but two
  scales are in use: `mrce_lasso`, `sgl`, `mtlasso`, `graph_reg` and
  `stacking` compute a direct out-of-sample R-squared and clamp it at 0, while
  every other method is scored by `calc.r2()`, the adjusted R-squared of
  `lm(obs ~ pred)`, which passes negatives through. A model that selected no
  SNPs is scored 0 as well.

  On a transcript no method can predict, a clamped method's 0 therefore beats
  every rival's negative score, and an empty model beats a real one.
  `r2_scale = 'coherent'` removes the clamp and scores an empty model `-Inf`,
  leaving a transcript no model could fit labelled `NA` rather than assigned
  an empty winner. `'coherent'` is the default; `'legacy'` reproduces earlier
  selection. `'coherent'` also scores every method by the same R-squared (see
  Changes to fitted models).

  The underlying `r2_method` and `floor_r2` arguments are also available on
  the individual fitting functions.

## Bug fixes (selection labels)

* `get_best_isotwas()` keeps a nested ensemble's leaf label. `compute_isotwas()`
  builds its `univariate` entry by calling `get_best()` a second time, and that
  entry's own `$method` is the literal `"best"`; stamping it over the inner
  label meant every transcript won by the ensemble reported `"best"` instead of
  `univariate_enet`, `univariate_blup` or `univariate_susie`. Which model wins
  is unchanged -- only what it is called.

## Reproducibility

* `univariate_elasticnet(par = TRUE)` is now reproducible, and independent of
  `n.cores`. Once its parallel branch runs (see the fix under Bug fixes), each
  forked `mclapply()` child draws its CV folds from a different RNG state, so
  repeated runs at the same seed gave different answers. Setting
  `RNGkind("L'Ecuyer-CMRG")` would fix the repeatability but not the dependence
  on core count -- with the default `mc.preschedule = TRUE` the stream advances
  per child rather than per job. Each job is now given its own seed, derived
  from the caller's `seed`, which removes both problems.

  The other parallel paths draw their folds before forking, so they were
  already reproducible: `multivariate_mtlasso()`, `multivariate_stacking()` and
  `multivariate_graph_reg()` give the same results as before, in parallel and
  serially. The per-job seeding is applied at all nine `mclapply()` sites so
  that any random draw inside a worker is covered.

  Serial results are unchanged. For `univariate_elasticnet()`, a parallel run
  still differs from a serial one at the same seed: the serial path draws its
  folds from one stream in order, the parallel path gives each job an
  independent seed. Both are reproducible; they are not the same partition.

* `compute_isotwas()` no longer draws a defaulted `seed` with `sample()`, which
  both consumed the caller's RNG stream and made the drawn seed depend on it.
  The function now restores the caller's RNG state on exit, and the seed the
  run actually used is recorded in the result as `$seed` -- without which a run
  left to the default could not be reproduced at all.

## Performance and tuning

* The MRCE coordinate-descent kernel in `src/mrce-solveb.c` now calls
  `R_CheckUserInterrupt()` once per outer sweep. It is a `.C()` call, so
  without it neither Ctrl-C nor `setTimeLimit()` could stop it: one sweep is
  O((p*q)^2) and `maxit` defaults to 1000, so a single gene could hold a core
  for tens of minutes with no way to bound it from R. Checked per sweep rather
  than in the inner loops, where the call overhead would be material; safe
  because every buffer in the kernel is caller-owned.

* `multivariate_joinet()` exposes `nfolds.int`, previously hardcoded to 10 in
  both its branches, and `compute_isotwas()` plumbs it through as
  `joinet_nfolds_int`. joinet is the most expensive method at moderate
  transcript counts and most of that time is this inner CV.

* `compute_isotwas()` plumbs `sgl_nlambda` through to `multivariate_sgl()`,
  which could not be tuned without editing the package.

* `similarity_from_gtf()` accepts an already-imported `GRanges` in place of a
  path, and restricts its own import to `feature.type = "exon"`. It imported
  the entire annotation on every call, so building matrices for many genes
  re-read the whole file each time. It also now splits exons by transcript
  once rather than rebuilding the same subsets inside the O(K^2) pair loop.

  Defaults are unchanged in all four cases.

## Documentation

* `create_similarity_from_exons()` notes that it compares exon IDENTIFIERS, so
  two isoforms score as dissimilar whenever they share sequence through exons
  with different IDs -- which is what happens at an alternative 5' or 3' end.
  `similarity_from_gtf()` is the base-pair measure, and is now cross-referenced.

### Also

* `compute_omega()` no longer forms the `(R*N) x (R*N)` hat matrix. Because the
  design is one-way on sample id, the projection and its residual are exactly
  "replace by, or subtract, each sample's mean", for balanced and unbalanced
  designs alike. This is O(nrow * ncol) rather than O(nrow^2): at N = 1000 and
  R = 50 the explicit matrix is 18.6 GB. Results are unchanged.

## Improvements

* `compute_isotwas()` records failed methods in its result. `isotwas_result`
  gains a `failed_methods` data frame of the method name and the message it
  failed with, and `print()` reports it. Failures were previously visible only
  as a `verbose` console message.

* `isotwas_methods()` is the single source of truth for the method names, used
  both to build the comparison columns and to check each model's label.
