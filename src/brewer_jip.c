/*
 * Exact joint inclusion probabilities of Brewer's method by enumeration
 *
 * The chance of the next draw depends on the units already drawn only
 * through their set, so the probability of every set of k units is built
 * from the sets of k - 1 units, for k = 1, ..., n. Sets of one size are
 * indexed by their rank in colexicographic order,
 * rank(c_1 < ... < c_k) = sum_t C(c_t, t). The draw weights are those of
 * up_brewer.c, divisor floor included.
 *
 * The last draw adds to the matrix without storing the samples.
 *
 * Cost: m * sum_{k < n} C(m, k) weights, and as much memory as the sets
 * of n - 1 units. The caller bounds it.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>

/* Next k-subset of 0..m-1 in colexicographic order; 0 after the last */
static inline int next_subset(int *c, int k, int m) {
    for (int t = 0; t < k; t++) {
        const int limit = (t + 1 < k) ? c[t + 1] : m;
        if (c[t] + 1 < limit) {
            c[t]++;
            for (int u = 0; u < t; u++) c[u] = u;
            return 1;
        }
    }
    return 0;
}

/* pik: the units with 0 < pik < 1. Returns their m x m joint matrix, with
 * the marginals the enumerated law realizes on the diagonal. */
SEXP C_brewer_jip(SEXP pik, SEXP n_draws) {
    const int m = LENGTH(pik);
    const int nd = asInteger(n_draws);
    const double *p = REAL(pik);
    if (nd < 1 || nd > m) error("n_draws must be between 1 and length(pik)");

    /* The sampler's n: the unrounded sum, in frame order */
    double n = 0.0;
    for (int k = 0; k < m; k++) n += p[k];

    /* B[c * (nd + 2) + t] = C(c, t), exact in double under the work bound */
    const int nb = nd + 2;
    double *B = (double *) R_alloc((size_t)(m + 1) * nb, sizeof(double));
    for (int c = 0; c <= m; c++) {
        B[(size_t)c * nb] = 1.0;
        for (int t = 1; t < nb; t++) {
            B[(size_t)c * nb + t] = (c == 0) ? 0.0 :
                B[(size_t)(c - 1) * nb + t - 1] + B[(size_t)(c - 1) * nb + t];
        }
    }

    SEXP res = PROTECT(allocMatrix(REALSXP, m, m));
    double *J = REAL(res);
    for (R_xlen_t i = 0; i < (R_xlen_t)m * m; i++) J[i] = 0.0;

    int *c = (int *) R_alloc(nd + 1, sizeof(int));
    int *in_set = (int *) R_alloc(m, sizeof(int));
    double *w = (double *) R_alloc(m, sizeof(double));
    double *pre = (double *) R_alloc(nd + 1, sizeof(double));
    double *suf = (double *) R_alloc(nd + 1, sizeof(double));
    for (int j = 0; j < m; j++) in_set[j] = 0;

    double *cur = (double *) R_alloc(1, sizeof(double));
    cur[0] = 1.0;

    for (int k = 0; k < nd; k++) {
        const int last = (k == nd - 1);
        double *nxt = NULL;
        if (!last) {
            const R_xlen_t n_next = (R_xlen_t) B[(size_t)m * nb + k + 1];
            nxt = (double *) R_alloc((size_t)n_next, sizeof(double));
            for (R_xlen_t i = 0; i < n_next; i++) nxt[i] = 0.0;
        }

        const double r = (double)(nd - k);
        for (int t = 0; t < k; t++) c[t] = t;
        R_xlen_t idx = 0;
        do {
            if ((idx & 0xFFF) == 0) R_CheckUserInterrupt();
            const double P = cur[idx++];
            if (P <= 0.0) continue;

            double a = 0.0;
            for (int t = 0; t < k; t++) {
                a += p[c[t]];
                in_set[c[t]] = 1;
            }
            const double rem = n - a;
            double total = 0.0;
            for (int j = 0; j < m; j++) {
                if (in_set[j]) continue;
                double prob;
                if (last) {
                    prob = p[j];
                } else {
                    const double denom = rem - p[j] * r;
                    prob = p[j] * (rem - p[j]) /
                        (denom < 1e-15 ? 1e-15 : denom);
                }
                w[j] = prob > 0.0 ? prob : 0.0;
                total += w[j];
            }
            if (total > 0.0 && !last) {
                /* Rank of the set with j inserted at position t */
                pre[0] = 0.0;
                for (int t = 0; t < k; t++) {
                    pre[t + 1] = pre[t] + B[(size_t)c[t] * nb + t + 1];
                }
                suf[k] = 0.0;
                for (int t = k - 1; t >= 0; t--) {
                    suf[t] = suf[t + 1] + B[(size_t)c[t] * nb + t + 2];
                }
                const double scale = P / total;
                int t = 0;
                for (int j = 0; j < m; j++) {
                    if (in_set[j]) {
                        t++;
                        continue;
                    }
                    const R_xlen_t to = (R_xlen_t)
                        (pre[t] + B[(size_t)j * nb + t + 1] + suf[t]);
                    nxt[to] += scale * w[j];
                }
            } else if (total > 0.0) {
                /* Last draw: the drawn units keep P, unit j gets its share */
                const double scale = P / total;
                for (int u = 0; u < k; u++) {
                    double *col = J + (size_t)c[u] * m;
                    for (int v = u; v < k; v++) col[c[v]] += P;
                }
                for (int j = 0; j < m; j++) {
                    if (in_set[j]) continue;
                    const double q = scale * w[j];
                    J[(size_t)j * m + j] += q;
                    for (int u = 0; u < k; u++) {
                        const int lo = c[u] < j ? c[u] : j;
                        const int hi = c[u] < j ? j : c[u];
                        J[(size_t)lo * m + hi] += q;
                    }
                }
            }
            for (int t = 0; t < k; t++) in_set[c[t]] = 0;
        } while (next_subset(c, k, m));
        cur = nxt;
    }

    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            J[(size_t)j * m + i] = J[(size_t)i * m + j];
        }
    }

    UNPROTECT(1);
    return res;
}
