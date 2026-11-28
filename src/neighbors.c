/*
 * neighbors.c: the nearest sampled neighbors of each sampled unit, for
 * spread_neighbors().
 *
 * For a sampled unit q, its neighbors are the k nearest other sampled
 * units, plus every unit at the same distance as the k-th, so a
 * neighborhood can hold more than k units. Distances are squared
 * Euclidean distances on the spreading variables from kd_dist(), the
 * function of the local pivotal method and of sample_balance(), so the
 * neighborhoods see the samplers' metric and their ties: two units tie
 * when kd_dist() returns the same value for both.
 *
 * The search is a branch-and-bound k-nearest query on the k-d tree of
 * kdtree_core.h built over the sample. The candidates are kept sorted by
 * distance, and any candidate beyond the k-th distance is dropped. Units
 * at one distance are put in order once the search ends: ordering them on
 * every insertion shifted a whole tie group each time, so a group of m
 * coincident points cost O(m^3) where its m (m - 1) pairs need O(m^2). A subtree is pruned only when its box bound exceeds the
 * k-th distance by the tree's relative margin, so a unit tied at the
 * k-th distance is never pruned.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "kdtree_core.h"

typedef struct {
    double *dist;  /* squared distances, ascending */
    int *id;       /* units, ascending within a distance */
    int len;
} KnnList;

/* k-th smallest distance kept so far, or +Inf with fewer than k */
static double knn_bound(const KnnList *L, int k) {
    return (L->len < k) ? R_PosInf : L->dist[k - 1];
}

static void knn_insert(KnnList *L, double dist, int id, int k) {
    int pos = L->len;
    while (pos > 0 && L->dist[pos - 1] > dist) {
        L->dist[pos] = L->dist[pos - 1];
        L->id[pos] = L->id[pos - 1];
        pos--;
    }
    L->dist[pos] = dist;
    L->id[pos] = id;
    L->len++;
    /* Keep the k nearest and everything tied with the k-th */
    if (L->len > k && pos < k) {
        const double dk = L->dist[k - 1];
        while (L->len > k && L->dist[L->len - 1] > dk) L->len--;
    }
}

/* Units in ascending order within each run of equal distances */
static void knn_order_ties(KnnList *L) {
    int a = 0;
    while (a < L->len) {
        int b = a + 1;
        while (b < L->len && L->dist[b] == L->dist[a]) b++;
        if (b - a > 1) R_isort(L->id + a, b - a);
        a = b;
    }
}

static void kd_knn(KdTree *t, int q, int k, KnnList *L) {
    const double *z = t->z;
    const int N = t->N;
    const int d = t->d;
    int top = 0;

    L->len = 0;
    if (t->n_node == 0) return;
    t->stack[top] = 0;
    t->stack_lb[top] = 0.0;
    top++;

    while (top > 0) {
        top--;
        const int nk = t->stack[top];
        const KdNode *nd = &t->node[nk];
        if (nd->live == 0 || t->stack_lb[top] > knn_bound(L, k) * t->margin) {
            continue;
        }
        if (nd->left < 0) {
            for (int i = nd->lo; i < nd->hi; i++) {
                const int id = t->perm[i];
                if (!t->alive[id] || id == q) continue;
                const double bound = knn_bound(L, k);
                const double dist = kd_dist(z, N, d, id, q, bound);
                if (dist <= bound) knn_insert(L, dist, id, k);
            }
            continue;
        }
        const int l = nd->left, r = nd->right;
        const double lb_l = kd_box_bound(t, l, q);
        const double lb_r = kd_box_bound(t, r, q);
        if (top + 2 > KD_STACK_SIZE) {
            error("internal error: k-d tree search stack overflow");
        }
        if (lb_l <= lb_r) {
            t->stack[top] = r;
            t->stack_lb[top++] = lb_r;
            t->stack[top] = l;
            t->stack_lb[top++] = lb_l;
        } else {
            t->stack[top] = l;
            t->stack_lb[top++] = lb_l;
            t->stack[top] = r;
            t->stack_lb[top++] = lb_r;
        }
    }
    knn_order_ties(L);
}

/*
 * spread: N x d double matrix. sample: distinct 1-based units. k >= 1 and
 * k < length(sample). Returns list(unit, neighbor, dist2, rank), one entry
 * per pair, units in the order of sample, then by distance and unit. rank
 * is 1 plus the number of the unit's neighbors strictly nearer.
 */
SEXP C_spread_neighbors(SEXP spread_sexp, SEXP sample_sexp, SEXP k_sexp) {
    if (!isReal(spread_sexp) || !isMatrix(spread_sexp) ||
        !isInteger(sample_sexp)) {
        error("internal error: C_spread_neighbors argument types");
    }
    const int N = nrows(spread_sexp);
    const int d = ncols(spread_sexp);
    const int n = length(sample_sexp);
    const int k = asInteger(k_sexp);
    if (d < 1 || n < 2 || k < 1 || k >= n) {
        error("internal error: C_spread_neighbors argument sizes");
    }
    const double *z = REAL(spread_sexp);
    const int *s1 = INTEGER(sample_sexp);

    int *ids = (int *)R_alloc(n, sizeof(int));
    for (int i = 0; i < n; i++) ids[i] = s1[i] - 1;
    KdTree *t = kd_build_ids(z, N, d, ids, n);

    KnnList L;
    L.dist = (double *)R_alloc(n, sizeof(double));
    L.id = (int *)R_alloc(n, sizeof(int));

    /* Two passes: count, then fill, so the result is allocated once */
    R_xlen_t total = 0;
    for (int i = 0; i < n; i++) {
        if ((i & 1023) == 0) R_CheckUserInterrupt();
        kd_knn(t, ids[i], k, &L);
        total += L.len;
    }

    SEXP unit = PROTECT(allocVector(INTSXP, total));
    SEXP nb = PROTECT(allocVector(INTSXP, total));
    SEXP d2 = PROTECT(allocVector(REALSXP, total));
    SEXP rank = PROTECT(allocVector(INTSXP, total));
    R_xlen_t pos = 0;
    for (int i = 0; i < n; i++) {
        if ((i & 1023) == 0) R_CheckUserInterrupt();
        kd_knn(t, ids[i], k, &L);
        for (int j = 0; j < L.len; j++) {
            INTEGER(unit)[pos] = s1[i];
            INTEGER(nb)[pos] = L.id[j] + 1;
            REAL(d2)[pos] = L.dist[j];
            INTEGER(rank)[pos] = (j > 0 && L.dist[j] == L.dist[j - 1])
                ? INTEGER(rank)[pos - 1] : j + 1;
            pos++;
        }
    }

    SEXP out = PROTECT(allocVector(VECSXP, 4));
    SET_VECTOR_ELT(out, 0, unit);
    SET_VECTOR_ELT(out, 1, nb);
    SET_VECTOR_ELT(out, 2, d2);
    SET_VECTOR_ELT(out, 3, rank);
    UNPROTECT(5);
    return out;
}
