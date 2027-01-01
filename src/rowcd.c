/*
 * Row-wise coordinate descent shared by multivariate_sgl,
 * multivariate_mtlasso and multivariate_graph_reg.
 *
 * With g = X_j'R_{-j} / n the partial-residual gradient of row j and
 * d = X_j'X_j / n, a sweep replaces each row b of B in turn:
 *   L NULL   sparse group lasso (L21 when l1 = 0), the exact minimiser
 *              s = soft(g, l1);  b = max(0, 1 - l2 / ||s||) s / d
 *   L given  graph-regularised elastic net, one exact scalar minimiser per
 *            response k
 *              b_k = soft(g_k - lg sum_{m != k} L_km b_m, l1)
 *                    / (d + l2 + lg L_kk)
 *            cycling over k until the row settles, at most ROW_CYCLES times:
 *            a large lg ties the row together, and a cycle costs q^2 where
 *            another sweep costs a pass over the data
 * A column with d = 0 gets a zero row. Sweeps stop when no coefficient moves
 * by tol or more. The R references .fit_sgl_r, .fit_mtl_l21_r and
 * .fit_graph_reg_r make the same updates in the same order.
 *
 * The gradient comes from one of
 *   residual mode    R = Y - X B (n x q)
 *   covariance mode  C = X'Y - X'X B (p x q), when G = X'X is given
 * which agree to rounding error.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <Rmath.h>
#include <string.h>

#define ROW_CYCLES 20

static inline double soft1(double x, double t)
{
    double a = fabs(x) - t;
    return (a > 0.0) ? copysign(a, x) : 0.0;
}

/* b: the current row on entry, the new row on exit */
static void row_update(int q, const double *g, double d, double l1, double l2,
                       double lg, const double *L, double tol, double *b)
{
    if (L) {
        double change = R_PosInf;
        for (int cycle = 0; cycle < ROW_CYCLES && change >= tol / 10; cycle++) {
            change = 0.0;
            for (int k = 0; k < q; k++) {
                const double *Lk = L + (size_t) q * k;
                double off = 0.0, old = b[k];
                for (int m = 0; m < q; m++) if (m != k) off += Lk[m] * b[m];
                b[k] = soft1(g[k] - lg * off, l1) / (d + l2 + lg * Lk[k]);
                change = fmax2(change, fabs(b[k] - old));
            }
        }
        return;
    }
    double norm = 0.0;
    for (int k = 0; k < q; k++) {
        b[k] = soft1(g[k], l1);
        norm += b[k] * b[k];
    }
    norm = sqrt(norm);
    double scale = (norm > l2) ? (1.0 - l2 / norm) / d : 0.0;
    for (int k = 0; k < q; k++) b[k] *= scale;
}

static inline void subtract(double *y, const double *x, double a, int len)
{
    for (int i = 0; i < len; i++) y[i] -= x[i] * a;
}

static void check_matrix(SEXP x, int nr, int nc, const char *name)
{
    if (!isReal(x) || !isMatrix(x) || nrows(x) != nr || ncols(x) != nc)
        error("%s must be a %d x %d double matrix", name, nr, nc);
}

static void check_nonneg(SEXP x, int len, const char *name)
{
    if (!isReal(x) || XLENGTH(x) != len)
        error("%s must be a double vector of length %d", name, len);
    for (int i = 0; i < len; i++)
        if (!R_FINITE(REAL(x)[i]) || REAL(x)[i] < 0.0)
            error("%s must be finite and nonnegative", name);
}

/*
 * X, Y      n x p and n x q
 * G, XtY    X'X and X'Y, or NULL for residual mode
 * B0        p x q start
 * d         length-p X_j'X_j / n
 * pars      c(l1, l2, lg)
 * L         q x q symmetric, or NULL
 * budget    residual mode returns early once covariance mode would have saved
 *           more than this many multiplications of a dot product, but never
 *           before the first sweep, which is all that an all-zero fit needs
 * Returns list(B, iter, converged, saved).
 */
SEXP isotwas_rowcd(SEXP sX, SEXP sY, SEXP sG, SEXP sXtY, SEXP sB0, SEXP sD,
                   SEXP sPars, SEXP sL, SEXP sMaxit, SEXP sTol, SEXP sBudget)
{
    if (!isMatrix(sX) || !isMatrix(sB0)) error("X and B0 must be matrices");
    const int cov = !isNull(sG);
    const int nobs = nrows(sX), p = ncols(sX), q = ncols(sB0);
    if (nobs < 1 || p < 1 || q < 1) error("X and Y must not be empty");
    check_matrix(sX, nobs, p, "X");
    check_matrix(sY, nobs, q, "Y");
    check_matrix(sB0, p, q, "B0");
    if (cov) {
        check_matrix(sG, p, p, "G");
        check_matrix(sXtY, p, q, "XtY");
    }
    if (!isNull(sL)) check_matrix(sL, q, q, "L");
    check_nonneg(sD, p, "d");
    check_nonneg(sPars, 3, "pars");

    const double n = nobs, tol = asReal(sTol), budget = asReal(sBudget);
    const double l1 = REAL(sPars)[0], l2 = REAL(sPars)[1], lg = REAL(sPars)[2];
    const double *L = isNull(sL) ? NULL : REAL(sL), *d = REAL(sD);
    const int maxit = asInteger(sMaxit);
    if (maxit < 0 || !R_FINITE(tol) || tol < 0.0 || ISNAN(budget))
        error("maxit, tol or budget is invalid");

    /* M holds what the gradient is read from: C, or R with X as its design */
    const double *D = REAL(cov ? sG : sX);
    const int len = cov ? p : nobs;
    double *M = (double *) R_alloc((size_t) len * q, sizeof(double));
    memcpy(M, REAL(cov ? sXtY : sY), sizeof(double) * len * q);

    SEXP sB = PROTECT(duplicate(sB0));
    double *B = REAL(sB);
    double *g = (double *) R_alloc(q, sizeof(double));
    double *b = (double *) R_alloc(q, sizeof(double));
    const size_t P = p, N = len;

    for (int j = 0; j < p; j++)
        for (int k = 0; k < q; k++)
            if (B[j + P * k] != 0.0)
                subtract(M + N * k, D + N * j, B[j + P * k], len);

    int iter = 0, converged = 0;
    double saved = 0.0;
    while (iter < maxit && !converged && (cov || iter == 0 || saved <= budget)) {
        R_CheckUserInterrupt();
        iter++;
        double max_change = 0.0, changed = 0.0;
        for (int j = 0; j < p; j++) {
            const double *dj = D + N * j;
            for (int k = 0; k < q; k++) {
                const double *mk = M + N * k;
                double s = 0.0;
                if (cov) s = mk[j];
                else for (int i = 0; i < nobs; i++) s += dj[i] * mk[i];
                b[k] = B[j + P * k];
                g[k] = s / n + d[j] * b[k];
            }
            if (d[j] > 0.0) row_update(q, g, d[j], l1, l2, lg, L, tol, b);
            else memset(b, 0, sizeof(double) * q);
            for (int k = 0; k < q; k++) {
                double delta = b[k] - B[j + P * k];
                if (delta == 0.0) continue;
                if (fabs(delta) > max_change || ISNAN(delta))
                    max_change = fabs(delta);
                B[j + P * k] = b[k];
                subtract(M + N * k, dj, delta, len);
                changed++;
            }
        }
        converged = max_change < tol;
        /* covariance mode skips the dot products but updates p entries
           instead of n per change; an update costs about a quarter of a dot
           product of the same length */
        saved += (n - 1.0) * p * q + changed * (n - p) / 4.0;
    }

    const char *names[] = {"B", "iter", "converged", "saved", ""};
    SEXP out = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, sB);
    SET_VECTOR_ELT(out, 1, ScalarInteger(iter));
    SET_VECTOR_ELT(out, 2, ScalarLogical(converged));
    SET_VECTOR_ELT(out, 3, ScalarReal(saved));
    UNPROTECT(2);
    return out;
}
