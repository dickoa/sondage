/*
 * balance.c: cell sums for the spatial balance measures of
 * sample_balance().
 *
 * Each population unit j belongs to the cells of its nearest sample units
 * (squared Euclidean distance on the spreading variables), shared equally
 * among them when several sit at the same minimum distance. For each
 * sample unit i this returns
 *
 *   column 0:      sum_j a_ij (I_j - pi_j)
 *   column 1 + c:  sum_j a_ij X_jc (I_j / pi_j - 1)
 *
 * where a_ij is the share of j in the cell of i, I_j the inclusion
 * indicator and X the columns of the local balance measure. The Voronoi
 * measure of Stevens and Olsen (2004) reads column 0, the local balance
 * measure of Prentius and Grafstrom (2024) reads the others. R finishes
 * both.
 *
 * The nearest sample units come from the k-d tree of kdtree_core.h, built
 * over the sample. Its query returns every unit at the exact minimum
 * distance, with the distance of kd_dist() that the local pivotal method
 * uses, so the cells see the same metric and the same ties as the sampler.
 *
 * References:
 * - Prentius, W. and Grafstrom, A. (2024). How to find the best sampling
 *   design: A new measure of spatial balance. Environmetrics, 35(7),
 *   e2878.
 * - Stevens, D. L. and Olsen, A. R. (2004). Spatially balanced sampling
 *   of natural resources. Journal of the American Statistical
 *   Association, 99(465), 262-278.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "kdtree_core.h"

SEXP C_balance_cells(SEXP spread_sexp, SEXP pik_sexp, SEXP sample_sexp,
                     SEXP x_sexp) {
    if (!isReal(spread_sexp) || !isMatrix(spread_sexp) ||
        !isReal(pik_sexp) || !isInteger(sample_sexp) ||
        !isReal(x_sexp) || !isMatrix(x_sexp)) {
        error("internal error: C_balance_cells argument types");
    }
    const int N = nrows(spread_sexp);
    const int d = ncols(spread_sexp);
    const int n = length(sample_sexp);
    const int m = ncols(x_sexp);
    if (length(pik_sexp) != N || nrows(x_sexp) != N || d < 1 || n < 1) {
        error("internal error: C_balance_cells argument sizes");
    }

    const double *z = REAL(spread_sexp);
    const double *pik = REAL(pik_sexp);
    const double *X = REAL(x_sexp);
    const int *s1 = INTEGER(sample_sexp);

    /* pos[j] = row of unit j in the result, or -1 when j is not sampled */
    int *ids = (int *)R_alloc(n, sizeof(int));
    int *pos = (int *)R_alloc(N, sizeof(int));
    for (int j = 0; j < N; j++) pos[j] = -1;
    for (int k = 0; k < n; k++) {
        int id = s1[k] - 1;
        if (s1[k] == NA_INTEGER || id < 0 || id >= N || pos[id] >= 0) {
            error("internal error: sample indices must be distinct and in "
                  "range");
        }
        if (!(pik[id] > 0.0)) {
            error("internal error: a sampled unit has pik <= 0");
        }
        ids[k] = id;
        pos[id] = k;
    }

    KdTree *tree = kd_build_ids(z, N, d, ids, n);

    SEXP out = PROTECT(allocMatrix(REALSXP, n, 1 + m));
    double *res = REAL(out);
    for (R_xlen_t i = 0; i < (R_xlen_t)n * (1 + m); i++) res[i] = 0.0;

    for (int j = 0; j < N; j++) {
        if ((j & 1023) == 0) R_CheckUserInterrupt();
        int n_ties = kd_nearest_all(tree, j);
        if (n_ties < 1) {
            error("internal error: no nearest sample unit");
        }
        const double share = 1.0 / (double)n_ties;
        const int sampled = pos[j] >= 0;
        const double vo_term = share * ((sampled ? 1.0 : 0.0) - pik[j]);
        const double lb_weight = share * (sampled ? 1.0 / pik[j] - 1.0 : -1.0);
        for (int t = 0; t < n_ties; t++) {
            const int row = pos[tree->ties[t]];
            res[row] += vo_term;
            for (int c = 0; c < m; c++) {
                res[row + (R_xlen_t)(1 + c) * n] +=
                    X[j + (R_xlen_t)c * N] * lb_weight;
            }
        }
    }

    UNPROTECT(1);
    return out;
}
