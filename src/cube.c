/*
 * cube.c - Cube method for balanced sampling
 *
 * C port of the cube method from BalancedSampling version 2.0.6,
 * the last release under GPL (>= 2); the package moved to AGPL-3
 * at 2.1.1 (2024-11-18), after the version ported here.
 * Original C++ implementation by Wilmer Prentius (GPL >= 2).
 * https://cran.r-project.org/src/contrib/Archive/BalancedSampling/BalancedSampling_2.0.6.tar.gz
 *
 * References:
 * - Deville, J.C. and Tillé, Y. (2004). Efficient balanced sampling:
 *   the cube method. Biometrika, 91(4), 893-912.
 * - Chauvet, G. and Tillé, Y. (2006). A fast algorithm for balanced
 *   sampling. Computational Statistics, 21(1), 53-62.
 * - Chauvet, G. (2009). Stratified balanced sampling. Survey
 *   Methodology, 35, 115-119.
 * - Tripet, A. and Tillé, Y. (2026). Balanced sampling with
 *   inequalities. JASA, 121(553), 796-806. (Flight phase with
 *   inequality constraints B's <= r: step sizes are capped so the
 *   walk stays inside the polytope, and a constraint whose slack
 *   reaches 0 becomes an equality from then on.)
 * - Rubin, J. and Chauvet, G. (2026). With-replacement balanced
 *   sampling. Scandinavian Journal of Statistics,
 *   doi:10.1111/sjos.70091. (Algorithm 5: the flight without the upper
 *   bound, whole parts carried into hit counts.)
 *
 * The with-replacement mode (ws->wr) is original code written from
 * Rubin and Chauvet's description, not ported from BalancedSampling. It
 * books the whole part of each unit's expected hits first and walks on
 * the fractional parts, and it adds the landing of the without-
 * replacement path, which the paper does not have.
 *
 * NOTE on auxiliary variable ordering:
 *   The landing phase relaxes constraints starting from the LAST variable.
 *   Users must order auxiliary variables by importance (most important first).
 *   For the stratified cube, the within-stratum sample size constraint is
 *   automatically placed in position 0 (always preserved).
 *   With inequality bounds, the landing priority is: size constraint,
 *   then bounds that became equalities during flight, then auxiliary
 *   variables (still relaxed from the last).
 */

#include "sampling_core.h"
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <limits.h>

/* Row-major indexing (for the row reduction working matrix). The
 * product is formed in size_t: an int product overflows once a matrix
 * holds more than INT_MAX entries, which N x p reaches for a large frame
 * with many balancing columns. */
#define IDX_RM(row, col, ncols) \
    ((size_t)(row) * (size_t)(ncols) + (size_t)(col))

/* Column-major indexing (for R matrices) */
#define IDX_CM(row, col, nrows) \
    ((size_t)(col) * (size_t)(nrows) + (size_t)(row))

/* Check if probability is effectively 0 or 1 */
#define PROB_IS_ZERO(p, eps) ((p) < (eps))
#define PROB_IS_ONE(p, eps)  ((p) > 1.0 - (eps))
#define PROB_IS_INT(p, eps)  (PROB_IS_ZERO(p, eps) || PROB_IS_ONE(p, eps))

/* Tolerance for pivoting in the row reduction (relative to eps) */
#define PIVOT_TOL(eps) ((eps) * 0.01)

/* Inequality row states (cube with bounds) */
#define ROW_INACTIVE 0  /* strict inequality: slack > 0, caps the step */
#define ROW_ACTIVE   1  /* slack hit 0: enforced as an equality */
#define ROW_DROPPED  2  /* relaxed during landing (infeasible to keep) */

/* A row is "on its face" (activatable) when its slack is this small.
 * Scaled by the bound magnitude so large-count bounds behave like
 * small ones. */
#define ROW_ACT_TOL(r) (1e-9 * (1.0 + fabs(r)))

typedef struct {
    int *list;      /* Active indices: list[0..len-1] are valid */
    int *reverse;   /* reverse[id] = position in list, or capacity if removed */
    int len;        /* Current number of active indices */
    int capacity;   /* Maximum capacity (= N) */
} IndexList;

typedef struct {
    int N;              /* Population size */
    int p;              /* Number of balancing variables */
    int q;              /* Number of inequality rows (0 = classic cube) */
    double eps;         /* Numerical tolerance */
    double *prob;       /* Working probabilities [N] */
    double *amat;       /* A = X / pi, column-major [N x p] */
    double *bmat;       /* Working matrix, row-major, for row reduction */
    int *pivcol;        /* Pivot column of each reduced row [p+q+1] */
    double *uvec;       /* Null space vector [p+q+1] */
    int *candidates;    /* Current candidate indices [p+q+1] */
    IndexList *idx;     /* Active index list */

    /* Inequality constraints B's <= r. In `cons`, id < p is an amat column
     * and id >= p is bcols column id - p. */
    const double *bcols;    /* B, column-major [N x q] (borrowed) */
    double *rvec;           /* Bounds r [q] */
    double *slack;          /* r_j - B_j' prob [q] */
    double *dvec;           /* Work: B_j' u over the candidate window [q] */
    int *row_state;         /* ROW_INACTIVE / ROW_ACTIVE / ROW_DROPPED [q] */
    int *in_kernel;         /* Work: row currently enforced via kernel [q] */
    int *cons;              /* Equality constraint ids [p + q] */
    int *landing_cons;      /* Landing priority order [p + q] */
    int n_eq;               /* Current number of equality constraints */
    int n_dropped;          /* Rows dropped during landing */
    int bind1;              /* Row capping lambda1 in last update, or -1 */
    int bind2;              /* Row capping lambda2 in last update, or -1 */

    /* Landing diagnostics for $balance, never read by the algorithm */
    unsigned char *relaxed_flag;  /* [p] */
    int landing_units;

    /* With-replacement mode: prob holds fractional parts in [0, 1) and
     * hits the whole parts carried so far */
    int wr;
    int *hits;          /* [N], allocated by cube_wr_mode() */
} CubeWorkspace;

static IndexList *indexlist_alloc(int capacity) {
    IndexList *il = (IndexList *)R_alloc(1, sizeof(IndexList));
    il->list = (int *)R_alloc(capacity, sizeof(int));
    il->reverse = (int *)R_alloc(capacity, sizeof(int));
    il->len = 0;
    il->capacity = capacity;
    return il;
}

static void indexlist_clear(IndexList *il) {
    il->len = 0;
    for (int i = 0; i < il->capacity; i++) {
        il->reverse[i] = il->capacity;  /* Mark all as removed */
    }
}

static void indexlist_add(IndexList *il, int id) {
    il->list[il->len] = id;
    il->reverse[id] = il->len;
    il->len++;
}

static void indexlist_remove(IndexList *il, int id) {
    int k = il->reverse[id];
    if (k >= il->len) return;  /* Already removed */

    il->len--;
    il->reverse[id] = il->capacity;  /* Mark as removed */

    if (k < il->len) {
        int last_id = il->list[il->len];
        il->list[k] = last_id;
        il->reverse[last_id] = k;
    }
}

static void indexlist_shuffle(IndexList *il) {
    for (int i = 0; i < il->len - 1; i++) {
        int j = i + (int)(unif_rand() * (il->len - i));
        if (j >= il->len) j = il->len - 1;  /* Safety clamp */
        if (i != j) {
            int tmp = il->list[i];
            il->list[i] = il->list[j];
            il->list[j] = tmp;
            il->reverse[il->list[i]] = i;
            il->reverse[il->list[j]] = j;
        }
    }
}

/* Reduce mat (nrows x ncols, row-major) to row echelon form by Gaussian
 * elimination with partial pivoting. Each pivot is scaled to 1 and
 * eliminated from the rows below it only. pivcol[i] receives the pivot
 * column of row i. Returns the rank (number of pivots placed).
 *
 * The pivot rows and the rows below them see the same operations as in
 * a full Gauss-Jordan reduction, so pivots and rank are the same. Back
 * substitution in cube_null_vector() replaces the upward elimination,
 * which saves about a third of the work. */
static int cube_echelon(double *mat, int nrows, int ncols, double tol,
                     int *pivcol) {
    int lead = 0;
    int rank = 0;

    for (int r = 0; r < nrows; r++) {
        if (lead >= ncols)
            return rank;

        int best = r;
        double best_val = fabs(mat[IDX_RM(r, lead, ncols)]);
        for (int i = r + 1; i < nrows; i++) {
            double v = fabs(mat[IDX_RM(i, lead, ncols)]);
            if (v > best_val) {
                best = i;
                best_val = v;
            }
        }

        if (best_val < tol) {
            /* No valid pivot in this column, skip it */
            r--;
            lead++;
            continue;
        }

        if (best != r) {
            for (int k = lead; k < ncols; k++) {
                double tmp = mat[IDX_RM(best, k, ncols)];
                mat[IDX_RM(best, k, ncols)] = mat[IDX_RM(r, k, ncols)];
                mat[IDX_RM(r, k, ncols)] = tmp;
            }
        }

        double pivot = mat[IDX_RM(r, lead, ncols)];
        mat[IDX_RM(r, lead, ncols)] = 1.0;
        for (int k = lead + 1; k < ncols; k++) {
            mat[IDX_RM(r, k, ncols)] /= pivot;
        }

        for (int j = r + 1; j < nrows; j++) {
            double factor = mat[IDX_RM(j, lead, ncols)];
            if (fabs(factor) < tol) {
                mat[IDX_RM(j, lead, ncols)] = 0.0;
                continue;
            }
            mat[IDX_RM(j, lead, ncols)] = 0.0;
            for (int k = lead + 1; k < ncols; k++) {
                mat[IDX_RM(j, k, ncols)] -= mat[IDX_RM(r, k, ncols)] * factor;
            }
        }

        pivcol[rank] = lead;
        lead++;
        rank++;
    }

    return rank;
}

/* A vector u with mat u = 0, from the echelon form of cube_echelon().
 * Free entries are set to alternating -1, +1, then the pivot entries are
 * solved from the last pivot row upward. When the only free column is
 * the last one, it is set to +1. Requires rank < ncols. */
static void cube_null_vector(double *uvec, const double *mat, int nrows,
                             int ncols, const int *pivcol, int rank) {
    if (nrows <= 0) {
        for (int k = 0; k < ncols; k++) {
            uvec[k] = 0.0;
        }
        uvec[0] = 1.0;
        return;
    }

    if (nrows == ncols - 1 && rank == nrows && rank > 0 &&
        pivcol[rank - 1] == rank - 1) {
        uvec[ncols - 1] = 1.0;
    } else {
        for (int k = 0; k < ncols; k++) {
            uvec[k] = (k % 2 == 0) ? -1.0 : 1.0;
        }
    }

    for (int i = rank - 1; i >= 0; i--) {
        int lead = pivcol[i];
        double v = 0.0;
        for (int k = lead + 1; k < ncols; k++) {
            v -= uvec[k] * mat[IDX_RM(i, k, ncols)];
        }
        uvec[lead] = v;
    }
}

static CubeWorkspace *cube_workspace_alloc(int N, int p, int q, double eps) {
    CubeWorkspace *ws = (CubeWorkspace *)R_alloc(1, sizeof(CubeWorkspace));
    int pq = p + q;

    ws->N = N;
    ws->p = p;
    ws->q = q;
    ws->eps = eps;

    ws->prob = (double *)R_alloc(N, sizeof(double));
    ws->amat = (double *)R_alloc((size_t)N * p, sizeof(double));
    ws->bmat = (double *)R_alloc((size_t)(pq + 1) * (pq + 1), sizeof(double));
    ws->uvec = (double *)R_alloc(pq + 1, sizeof(double));
    ws->pivcol = (int *)R_alloc(pq + 1, sizeof(int));
    ws->candidates = (int *)R_alloc(pq + 1, sizeof(int));

    ws->idx = indexlist_alloc(N);

    ws->bcols = NULL;
    ws->rvec = (double *)R_alloc(q > 0 ? q : 1, sizeof(double));
    ws->slack = (double *)R_alloc(q > 0 ? q : 1, sizeof(double));
    ws->dvec = (double *)R_alloc(q > 0 ? q : 1, sizeof(double));
    ws->row_state = (int *)R_alloc(q > 0 ? q : 1, sizeof(int));
    ws->in_kernel = (int *)R_alloc(q > 0 ? q : 1, sizeof(int));
    ws->cons = (int *)R_alloc(pq > 0 ? pq : 1, sizeof(int));
    ws->landing_cons = (int *)R_alloc(pq > 0 ? pq : 1, sizeof(int));
    /* The first p entries are the original equality constraints and are
     * never reordered; activations append after them. */
    for (int j = 0; j < pq; j++) {
        ws->cons[j] = j;
    }
    ws->n_eq = p;
    ws->n_dropped = 0;
    ws->bind1 = -1;
    ws->bind2 = -1;

    ws->relaxed_flag = (unsigned char *)R_alloc(p > 0 ? p : 1, 1);
    memset(ws->relaxed_flag, 0, (size_t)(p > 0 ? p : 1));
    ws->landing_units = 0;

    ws->wr = 0;
    ws->hits = NULL;

    return ws;
}

/* Switch a workspace without inequality rows to with-replacement mode. */
static void cube_wr_mode(CubeWorkspace *ws) {
    if (ws->q > 0) {
        error("internal error: the with-replacement cube takes no bounds");
    }
    ws->wr = 1;
    ws->hits = (int *)R_alloc(ws->N > 0 ? ws->N : 1, sizeof(int));
}

/* Clear the landing diagnostics, for a new replicate. */
static void cube_diag_clear(CubeWorkspace *ws) {
    memset(ws->relaxed_flag, 0, (size_t)(ws->p > 0 ? ws->p : 1));
    ws->landing_units = 0;
}

/* Mark the equality constraints c < p that a move did not enforce. The
 * first p entries of ws->cons are 0 .. p - 1 in order and never move, so
 * on that list the constraints left out are exactly ncons .. p - 1, which
 * is empty during the flight. Other lists (the bounds landing) are
 * scanned. */
static void cube_mark_relaxed(CubeWorkspace *ws, const int *cons_ids,
                              int ncons) {
    if (cons_ids == ws->cons) {
        for (int c = ncons; c < ws->p; c++) ws->relaxed_flag[c] = 1;
        return;
    }
    for (int c = 0; c < ws->p; c++) {
        int present = 0;
        for (int i = 0; i < ncons; i++) {
            if (cons_ids[i] == c) {
                present = 1;
                break;
            }
        }
        if (!present) ws->relaxed_flag[c] = 1;
    }
}

static void cube_workspace_build_amat(CubeWorkspace *ws, const double *prob,
                                      const double *X) {
    int N = ws->N;
    int p = ws->p;
    double eps = ws->eps;

    for (int j = 0; j < p; j++) {
        for (int i = 0; i < N; i++) {
            double pi = prob[i];
            if (pi > eps) {
                ws->amat[IDX_CM(i, j, N)] = X[IDX_CM(i, j, N)] / pi;
            } else {
                ws->amat[IDX_CM(i, j, N)] = 0.0;
            }
        }
    }
}

static void cube_workspace_reset(CubeWorkspace *ws, const double *prob) {
    int N = ws->N;
    double eps = ws->eps;

    cube_diag_clear(ws);
    memcpy(ws->prob, prob, N * sizeof(double));

    indexlist_clear(ws->idx);
    for (int i = 0; i < N; i++) {
        if (!PROB_IS_INT(ws->prob[i], eps)) {
            indexlist_add(ws->idx, i);
        }
    }

    indexlist_shuffle(ws->idx);
}

static void cube_workspace_init(CubeWorkspace *ws, const double *prob,
                                const double *X) {
    cube_workspace_build_amat(ws, prob, X);
    cube_workspace_reset(ws, prob);
}

/* --- Inequality constraints (Tripet & Tillé 2026) --------------------- */

/* Turn inequality row j into an equality constraint: the walk has
 * reached the face B_j'prob = r_j and must stay on it. */
static void cube_row_activate(CubeWorkspace *ws, int j) {
    ws->row_state[j] = ROW_ACTIVE;
    ws->slack[j] = 0.0;
    ws->cons[ws->n_eq++] = ws->p + j;
}

/* Recompute slacks from the current working probabilities and reset
 * the constraint bookkeeping for a fresh draw. Rows starting on their
 * face (slack ~ 0, e.g. equality bounds lower == upper) are activated
 * immediately. Errors if the starting probabilities are infeasible. */
static void cube_ineq_reset(CubeWorkspace *ws) {
    ws->n_eq = ws->p;
    ws->n_dropped = 0;
    ws->bind1 = -1;
    ws->bind2 = -1;

    for (int j = 0; j < ws->q; j++) {
        double dot = 0.0;
        for (int i = 0; i < ws->N; i++) {
            dot += ws->bcols[IDX_CM(i, j, ws->N)] * ws->prob[i];
        }
        double g = ws->rvec[j] - dot;
        if (g < -1e-7 * (1.0 + fabs(ws->rvec[j]))) {
            error(
                "bounds are infeasible at the initial inclusion "
                "probabilities (constraint %d: value %g exceeds bound %g)",
                j + 1, dot, ws->rvec[j]
            );
        }
        ws->slack[j] = g;
        ws->row_state[j] = ROW_INACTIVE;
        if (g <= ROW_ACT_TOL(ws->rvec[j])) {
            cube_row_activate(ws, j);
        }
    }
}

/* Largest steps along +u (lambda1) and -u (lambda2) that keep every
 * candidate in [0, 1], or in [0, Inf) in with-replacement mode. Entries of
 * u below tol are left out. */
static void cube_step_bounds(const CubeWorkspace *ws, int n_cand, double tol,
                             double *l1, double *l2) {
    double lambda1 = DBL_MAX;
    double lambda2 = DBL_MAX;

    for (int i = 0; i < n_cand; i++) {
        int id = ws->candidates[i];
        double pi = ws->prob[id];
        double u = ws->uvec[i];

        if (fabs(u) < tol) continue;

        double lval1 = fabs(pi / u);
        double lval2 = fabs((1.0 - pi) / u);

        if (ws->wr) {
            /* Only the lower bound 0: a value may pass 1, and its whole
             * part is then carried into the hits */
            if (u > 0.0) {
                if (lambda2 > lval1) lambda2 = lval1;
            } else {
                if (lambda1 > lval1) lambda1 = lval1;
            }
        } else if (u > 0.0) {
            if (lambda1 > lval2) lambda1 = lval2;
            if (lambda2 > lval1) lambda2 = lval1;
        } else {
            if (lambda1 > lval1) lambda1 = lval1;
            if (lambda2 > lval2) lambda2 = lval2;
        }
    }

    *l1 = lambda1;
    *l2 = lambda2;
}

/* One basic step of the flight/landing random walk over the candidate
 * window. The kernel direction is computed from the ncons constraint
 * ids in cons_ids (id < p: amat column; id >= p: inequality row
 * id - p). ncons may exceed n_cand - 1 during landing: dependent
 * constraints (e.g. redundant margin systems) then cost nothing, and
 * only a genuinely full-rank system reports "no kernel".
 *
 * With inequality rows (q > 0), the step sizes are additionally capped
 * so B'prob <= r stays feasible, and any row whose slack reaches 0 is
 * converted to an equality (Tripet & Tillé 2026, Algorithm 2).
 *
 * Returns 1 when progress was made (a move and/or an activation),
 * 0 on a stall (degenerate direction, or a binding row that cannot be
 * activated (the landing phase then relaxes it), and -1 when the
 * constraint system has full column rank (no direction exists; the
 * caller must relax a constraint). No RNG is consumed unless a move
 * is made. */
static int cube_update(CubeWorkspace *ws, int n_cand,
                       const int *cons_ids, int ncons) {
    double eps = ws->eps;
    double tol = PIVOT_TOL(eps);

    int nrows = ncons;
    int ncols = n_cand;

    ws->bind1 = -1;
    ws->bind2 = -1;

    for (int i = 0; i < nrows; i++) {
        for (int j = 0; j < ncols; j++) {
            int id = ws->candidates[j];
            int c = cons_ids[i];
            ws->bmat[IDX_RM(i, j, ncols)] = (c < ws->p)
                ? ws->amat[IDX_CM(id, c, ws->N)]
                : ws->bcols[IDX_CM(id, c - ws->p, ws->N)];
        }
    }

    int rank = cube_echelon(ws->bmat, nrows, ncols, tol, ws->pivcol);
    if (rank >= ncols) {
        return -1;
    }
    cube_null_vector(ws->uvec, ws->bmat, nrows, ncols, ws->pivcol, rank);

    if (ws->q > 0) {
        /* Max-norm normalization, skipped for q == 0 to keep that path as is */
        double umax = 0.0;
        for (int i = 0; i < n_cand; i++) {
            double a = fabs(ws->uvec[i]);
            if (a > umax) umax = a;
        }
        if (umax > 0.0) {
            for (int i = 0; i < n_cand; i++) {
                ws->uvec[i] /= umax;
            }
        }
    }

    double lambda1, lambda2;
    cube_step_bounds(ws, n_cand, tol, &lambda1, &lambda2);

    /* A rank-deficient window can stall the step; rescaling u to unit
     * max-norm recovers it */
    if (ws->q == 0 && lambda1 != DBL_MAX && lambda2 != DBL_MAX &&
        lambda1 + lambda2 < tol) {
        double umax = 0.0;
        for (int i = 0; i < n_cand; i++) {
            double a = fabs(ws->uvec[i]);
            if (a > umax) umax = a;
        }
        if (umax > 1.0) {
            for (int i = 0; i < n_cand; i++) ws->uvec[i] /= umax;
            cube_step_bounds(ws, n_cand, tol, &lambda1, &lambda2);
        }
    }

    /* No candidate entry (lambdas still DBL_MAX), or a degenerate range */
    if (lambda1 == DBL_MAX || lambda2 == DBL_MAX) return 0;

    if (ws->q > 0) {
        /* Which inequality rows are enforced through the kernel in this
         * step? Those move orthogonally (B_j'u = 0) and must not cap. */
        for (int j = 0; j < ws->q; j++) {
            ws->in_kernel[j] = 0;
        }
        for (int i = 0; i < ncons; i++) {
            if (cons_ids[i] >= ws->p) {
                ws->in_kernel[cons_ids[i] - ws->p] = 1;
            }
        }

        for (int j = 0; j < ws->q; j++) {
            ws->dvec[j] = 0.0;
            if (ws->row_state[j] == ROW_DROPPED || ws->in_kernel[j]) {
                continue;
            }
            double d = 0.0;
            for (int i = 0; i < n_cand; i++) {
                d += ws->bcols[IDX_CM(ws->candidates[i], j, ws->N)] *
                     ws->uvec[i];
            }
            ws->dvec[j] = d;
            if (d > tol) {
                double cap = ws->slack[j] / d;
                if (cap < lambda1) {
                    lambda1 = cap;
                    ws->bind1 = j;
                }
            } else if (d < -tol) {
                double cap = ws->slack[j] / (-d);
                if (cap < lambda2) {
                    lambda2 = cap;
                    ws->bind2 = j;
                }
            }
        }
        if (lambda1 < 0.0) lambda1 = 0.0;
        if (lambda2 < 0.0) lambda2 = 0.0;
    }

    /* Stall test: with bounds, either side capped at ~0 is a stall */
    int stalled = (ws->q > 0)
        ? (lambda1 < tol || lambda2 < tol)
        : (lambda1 + lambda2 < tol);
    if (stalled) {
        /* A binding row on its face becomes an equality: progress without a
         * move or a random draw */
        int activated = 0;
        int binds[2] = {ws->bind1, ws->bind2};
        for (int b = 0; b < 2; b++) {
            int j = binds[b];
            if (j >= 0 && ws->row_state[j] == ROW_INACTIVE &&
                ws->slack[j] <= ROW_ACT_TOL(ws->rvec[j])) {
                cube_row_activate(ws, j);
                activated = 1;
            }
        }
        return activated;
    }

    double lambda = (unif_rand() * (lambda1 + lambda2) < lambda2)
                    ? lambda1 : -lambda2;

    for (int i = 0; i < n_cand; i++) {
        int id = ws->candidates[i];
        ws->prob[id] += lambda * ws->uvec[i];

        if (ws->wr) {
            /* Carry the whole part; a value within eps of a whole number
             * is that number */
            double v = ws->prob[id];
            double f = floor(v + eps);
            if (f > 0.0) {
                ws->hits[id] += (int)f;
                v -= f;
            }
            ws->prob[id] = (v < eps) ? 0.0 : v;
            continue;
        }
        if (ws->prob[id] < eps) ws->prob[id] = 0.0;
        if (ws->prob[id] > 1.0 - eps) ws->prob[id] = 1.0;
    }
    cube_mark_relaxed(ws, cons_ids, ncons);

    if (ws->q > 0) {
        for (int j = 0; j < ws->q; j++) {
            double d = ws->dvec[j];
            if (d == 0.0) continue;  /* dropped, in kernel, or untouched */
            double g = ws->slack[j] - lambda * d;
            if (ws->row_state[j] == ROW_INACTIVE &&
                g <= ROW_ACT_TOL(ws->rvec[j])) {
                cube_row_activate(ws, j);
            } else {
                /* ROW_ACTIVE outside the kernel: landing only */
                ws->slack[j] = g < 0.0 ? 0.0 : g;
            }
        }
    }

    return 1;
}

static void cube_flight(CubeWorkspace *ws) {
    double eps = ws->eps;
    int max_iter = (ws->N > 31622) ? 1000000000 : ws->N * ws->N;
    int iter = 0;

    if (ws->q == 0) {
        /* Legacy entry paths (stratified phases) manage prob/idx
         * directly; make sure the constraint count is in sync. */
        ws->n_eq = ws->p;
    }

    /* Interrupt check about every 2^24 / m^3 steps for a window of m units */
    int until_check = 0;
    while (ws->idx->len >= ws->n_eq + 1) {
        if (--until_check <= 0) {
            R_CheckUserInterrupt();
            double m = (double)(ws->n_eq + 1);
            double stride = 16777216.0 / (m * m * m);
            until_check = (stride >= 1024.0) ? 1024
                : (stride < 1.0) ? 1 : (int)stride;
        }
        if (++iter > max_iter) {
            error("cube flight phase did not converge after %d iterations. "
                  "This usually indicates collinear balancing variables.",
                  max_iter);
        }

        int max_cand = ws->n_eq + 1;
        for (int i = 0; i < max_cand; i++) {
            ws->candidates[i] = ws->idx->list[i];
        }

        int progress = cube_update(ws, max_cand, ws->cons, ws->n_eq);

        for (int i = 0; i < max_cand; i++) {
            int id = ws->candidates[i];
            if (PROB_IS_INT(ws->prob[id], eps)) {
                indexlist_remove(ws->idx, id);
            }
        }

        /* With bounds, a no-progress step is deterministic (no RNG was
         * consumed), so retrying the same window cannot help. */
        if (ws->q > 0 && !progress) {
            error("cube flight phase stalled; this usually indicates "
                  "collinear balancing variables or badly scaled bounds");
        }
    }
}

static void cube_landing(CubeWorkspace *ws) {
    double eps = ws->eps;
    int max_iter = (ws->N > 31622) ? 1000000000 : ws->N * ws->N;
    int iter = 0;

    ws->landing_units += ws->idx->len;

    if (ws->q == 0) {
        ws->n_eq = ws->p;

        while (ws->idx->len > 1) {
            R_CheckUserInterrupt();
            if (++iter > max_iter) {
                error(
                    "cube landing phase did not converge after %d iterations.",
                    max_iter
                );
            }

            int n_cand = ws->idx->len;

            for (int i = 0; i < n_cand; i++) {
                ws->candidates[i] = ws->idx->list[i];
            }

            cube_update(ws, n_cand, ws->cons, n_cand - 1);

            for (int i = 0; i < n_cand; i++) {
                int id = ws->candidates[i];
                if (PROB_IS_INT(ws->prob[id], eps)) {
                    indexlist_remove(ws->idx, id);
                }
            }
        }

        /* Single remaining unit: resolve by coin flip */
        if (ws->idx->len == 1) {
            int id = ws->idx->list[0];
            cube_mark_relaxed(ws, ws->cons, 0);
            int hit = unif_rand() < ws->prob[id];
            if (ws->wr) {
                ws->hits[id] += hit;
                ws->prob[id] = 0.0;
            } else {
                ws->prob[id] = hit ? 1.0 : 0.0;
            }
            indexlist_remove(ws->idx, id);
        }
        return;
    }

    /* Landing with bounds: size, then bounds turned equalities, then
     * auxiliaries; a bound that blocks completion is dropped */
    while (ws->idx->len > 0) {
        R_CheckUserInterrupt();
        if (++iter > max_iter) {
            error("cube landing phase did not converge after %d iterations.",
                  max_iter);
        }

        int n_cand = ws->idx->len;
        for (int i = 0; i < n_cand; i++) {
            ws->candidates[i] = ws->idx->list[i];
        }

        /* Kernel priority: size, tight bounds, auxiliaries. The tail is relaxed
         * one constraint at a time only at full column rank. */
        int m = 0;
        ws->landing_cons[m++] = 0;
        for (int i = ws->p; i < ws->n_eq; i++) {
            int c = ws->cons[i];
            int j = c - ws->p;
            if (ws->row_state[j] != ROW_ACTIVE) continue;
            if (ws->slack[j] > ROW_ACT_TOL(ws->rvec[j])) continue;
            int supported = 0;
            for (int k = 0; k < n_cand; k++) {
                if (ws->bcols[IDX_CM(ws->candidates[k], j, ws->N)] != 0.0) {
                    supported = 1;
                    break;
                }
            }
            if (supported) {
                ws->landing_cons[m++] = c;
            }
        }
        for (int c = 1; c < ws->p; c++) {
            ws->landing_cons[m++] = c;
        }

        int progress = -1;
        while (m >= 0) {
            progress = cube_update(ws, n_cand, ws->landing_cons, m);
            if (progress != -1) break;
            m--;
        }

        if (progress == 1) {
            for (int i = 0; i < n_cand; i++) {
                int id = ws->candidates[i];
                if (PROB_IS_INT(ws->prob[id], eps)) {
                    indexlist_remove(ws->idx, id);
                }
            }
            continue;
        }

        /* Stalled: relax the binding bound. No move was made, so E(s) = pik. */
        int j = (ws->bind1 >= 0) ? ws->bind1 : ws->bind2;
        if (j >= 0) {
            ws->row_state[j] = ROW_DROPPED;
            ws->n_dropped++;
        }
    }
}

static void build_amat_stratum(CubeWorkspace *ws, const double *prob,
                               const double *X, const int *subset,
                               int n_subset) {
    int N = ws->N;
    int p = ws->p;
    double eps = ws->eps;

    for (int i = 0; i < n_subset; i++) {
        int id = subset[i];
        ws->amat[IDX_CM(id, 0, N)] = 1.0;
    }

    for (int j = 1; j < p; j++) {
        for (int i = 0; i < n_subset; i++) {
            int id = subset[i];
            double pi = prob[id];
            if (pi > eps) {
                ws->amat[IDX_CM(id, j, N)] = X[IDX_CM(id, j - 1, N)] / pi;
            } else {
                ws->amat[IDX_CM(id, j, N)] = 0.0;
            }
        }
    }
}

/* Build A matrix for global flight (phase 2 of stratified cube):
 * Columns 0..H-1: stratum indicator dummies (per-stratum size constraints)
 * Columns H..H+p-1: X[,j] / pi (balancing variables) */
static void build_amat_global(CubeWorkspace *ws, const double *prob,
                              const double *X, int p_orig, int n_strata,
                              const int *strata, const int *strata_levels) {
    int N = ws->N;
    double eps = ws->eps;

    for (int i = 0; i < ws->idx->len; i++) {
        int id = ws->idx->list[i];

        for (int h = 0; h < n_strata; h++) {
            ws->amat[IDX_CM(id, h, N)] =
                (strata[id] == strata_levels[h]) ? 1.0 : 0.0;
        }

        double pi = prob[id];
        for (int j = 0; j < p_orig; j++) {
            if (pi > eps) {
                ws->amat[IDX_CM(id, n_strata + j, N)] =
                    X[IDX_CM(id, j, N)] / pi;
            } else {
                ws->amat[IDX_CM(id, n_strata + j, N)] = 0.0;
            }
        }
    }
}

/* Precompute X/pi for original auxiliary variables (N x p_orig, column-major).
 * Used by stratified batch to avoid repeated division across replicates. */
static void build_x_over_pi(double *Xpi, const double *prob, const double *X,
                            int N, int p_orig, double eps) {
    for (int j = 0; j < p_orig; j++) {
        for (int i = 0; i < N; i++) {
            double pi = prob[i];
            if (pi > eps) {
                Xpi[IDX_CM(i, j, N)] = X[IDX_CM(i, j, N)] / pi;
            } else {
                Xpi[IDX_CM(i, j, N)] = 0.0;
            }
        }
    }
}

/* Like build_amat_stratum, but reads from precomputed Xpi instead of dividing. */
static void build_amat_stratum_xpi(CubeWorkspace *ws, const double *Xpi,
                                   const int *subset, int n_subset) {
    int N = ws->N;
    int p = ws->p;

    for (int i = 0; i < n_subset; i++) {
        int id = subset[i];
        ws->amat[IDX_CM(id, 0, N)] = 1.0;
    }

    for (int j = 1; j < p; j++) {
        for (int i = 0; i < n_subset; i++) {
            int id = subset[i];
            ws->amat[IDX_CM(id, j, N)] = Xpi[IDX_CM(id, j - 1, N)];
        }
    }
}

/* Like build_amat_global, but reads from precomputed Xpi instead of dividing. */
static void build_amat_global_xpi(CubeWorkspace *ws, const double *Xpi,
                                  int p_orig, int n_strata,
                                  const int *strata, const int *strata_levels) {
    int N = ws->N;

    for (int i = 0; i < ws->idx->len; i++) {
        int id = ws->idx->list[i];

        for (int h = 0; h < n_strata; h++) {
            ws->amat[IDX_CM(id, h, N)] =
                (strata[id] == strata_levels[h]) ? 1.0 : 0.0;
        }

        for (int j = 0; j < p_orig; j++) {
            ws->amat[IDX_CM(id, n_strata + j, N)] = Xpi[IDX_CM(id, j, N)];
        }
    }
}

/* --- Shared utilities --------------------------------------------------- */

static int cube_strata_nlevels(const int *strata, int N) {
    int n_strata = 0;
    for (int i = 0; i < N; i++) {
        if (strata[i] < 1) {
            error("strata values must be positive integers, got %d", strata[i]);
        }
        if (strata[i] > n_strata) n_strata = strata[i];
    }
    return n_strata;
}

static void cube_check_X_dim(SEXP X_sexp, int N, int *p_out) {
    SEXP dim = getAttrib(X_sexp, R_DimSymbol);
    int p = isNull(dim) ? 1 : INTEGER(dim)[1];
    int X_nrow = isNull(dim) ? length(X_sexp) : INTEGER(dim)[0];

    if (X_nrow != N) {
        error("nrow(X) = %d does not match length(prob) = %d", X_nrow, N);
    }
    *p_out = p;
}

/* Validate the inequality system (B, r) and return q = ncol(B).
 * The R layer always passes a double N x q matrix (q may be 0). */
static int cube_check_bounds(SEXP B_sexp, SEXP r_sexp, int N) {
    SEXP dim = getAttrib(B_sexp, R_DimSymbol);
    if (isNull(dim)) {
        error("'B' must be a numeric matrix");
    }
    int B_nrow = INTEGER(dim)[0];
    int q = INTEGER(dim)[1];
    if (q > 0 && B_nrow != N) {
        error("nrow(B) = %d does not match length(prob) = %d", B_nrow, N);
    }
    if (length(r_sexp) != q) {
        error("length(r) = %d does not match ncol(B) = %d",
              length(r_sexp), q);
    }
    return q;
}

/* --- Internal draw helpers (no RNG state management) -------------------- */

/* Copy the landing diagnostics of ws into diag[0] (landing units) and
 * diag[1 .. p] (relaxed flags). */
static void cube_diag_copy(const CubeWorkspace *ws, int *diag) {
    diag[0] = ws->landing_units;
    for (int c = 0; c < ws->p; c++) diag[1 + c] = ws->relaxed_flag[c];
}

/* Attach the diagnostics of nrep replicates, stored column by column in
 * diag (1 + p values each), as the attributes "landing_units" (integer
 * vector of length nrep) and "landing_relaxed" (integer p x nrep). */
static void cube_diag_attach(SEXP result, const int *diag, int p, int nrep) {
    SEXP units = PROTECT(allocVector(INTSXP, nrep));
    SEXP flags = PROTECT(allocMatrix(INTSXP, p, nrep));
    for (int s = 0; s < nrep; s++) {
        const int *d = diag + (R_xlen_t)s * (1 + p);
        INTEGER(units)[s] = d[0];
        for (int c = 0; c < p; c++) {
            INTEGER(flags)[c + (R_xlen_t)s * p] = d[1 + c];
        }
    }
    setAttrib(result, install("landing_units"), units);
    setAttrib(result, install("landing_relaxed"), flags);
    UNPROTECT(2);
}

static int cube_draw_unstratified(const double *prob, const double *X,
                                  const double *B, const double *r,
                                  int N, int p, int q, double eps,
                                  int *out_idx, int *n_dropped, int *diag) {
    CubeWorkspace *ws = cube_workspace_alloc(N, p, q, eps);
    if (q > 0) {
        ws->bcols = B;
        memcpy(ws->rvec, r, (size_t)q * sizeof(double));
    }
    cube_workspace_init(ws, prob, X);
    cube_ineq_reset(ws);
    cube_flight(ws);
    cube_landing(ws);
    *n_dropped = ws->n_dropped;
    cube_diag_copy(ws, diag);
    return sampling_extract_selected(
        ws->prob, N, 1.0 - eps, out_idx, N
    );
}

/* Stratified cube (Chauvet & Tille, 2006; Chauvet, 2009): a flight within
 * each stratum, a flight across strata on the units left, and a landing
 * within each stratum that keeps its size constraint to the end. With
 * hits_out (with replacement, balanced_wr()), prob holds expected hits:
 * each unit's whole part is booked in hits_out first, the walk runs on the
 * fractional parts in with-replacement mode, and the hits accumulate in
 * hits_out; out_idx is then unused and the total number of hits is
 * returned. */
static int cube_draw_stratified(const double *prob, const double *X,
                                const int *strata, int N, int p_orig,
                                int n_strata, double eps, int *out_idx,
                                int *diag, int *hits_out) {
    const int wr = (hits_out != NULL);
    int *strata_levels = (int *)R_alloc(n_strata, sizeof(int));
    for (int h = 0; h < n_strata; h++) {
        strata_levels[h] = h + 1;
    }

    double *work_prob = (double *)R_alloc(N, sizeof(double));
    memcpy(work_prob, prob, N * sizeof(double));
    if (wr) {
        for (int i = 0; i < N; i++) {
            double whole = floor(prob[i]);
            hits_out[i] = (int)whole;
            work_prob[i] = prob[i] - whole;
        }
    }

    int *stratum_sizes = (int *)R_alloc(n_strata, sizeof(int));
    memset(stratum_sizes, 0, n_strata * sizeof(int));

    for (int i = 0; i < N; i++) {
        if (PROB_IS_ONE(work_prob[i], eps)) {
            work_prob[i] = 1.0;
        } else if (PROB_IS_ZERO(work_prob[i], eps)) {
            work_prob[i] = 0.0;
        } else {
            stratum_sizes[strata[i] - 1]++;
        }
    }

    int *offsets = (int *)R_alloc(n_strata, sizeof(int));
    offsets[0] = 0;
    for (int h = 1; h < n_strata; h++) {
        offsets[h] = offsets[h - 1] + stratum_sizes[h - 1];
    }
    int total_active = offsets[n_strata - 1] + stratum_sizes[n_strata - 1];

    int *all_units = (int *)R_alloc(total_active > 0 ? total_active : 1,
                                    sizeof(int));
    int **stratum_units = (int **)R_alloc(n_strata, sizeof(int *));
    for (int h = 0; h < n_strata; h++) {
        stratum_units[h] = all_units + offsets[h];
    }

    int *fill_pos = (int *)R_alloc(n_strata, sizeof(int));
    memset(fill_pos, 0, n_strata * sizeof(int));
    for (int i = 0; i < N; i++) {
        if (!PROB_IS_INT(work_prob[i], eps)) {
            int h = strata[i] - 1;
            stratum_units[h][fill_pos[h]++] = i;
        }
    }

    /* PHASE 1: Flight per stratum */
    int p_stratum = p_orig + 1;  /* 1 (size constraint) + p_orig */
    int max_cand_stratum = p_stratum + 1;

    CubeWorkspace *ws = cube_workspace_alloc(N, p_stratum, 0, eps);
    if (wr) {
        ws->wr = 1;
        ws->hits = hits_out;
    }
    memcpy(ws->prob, work_prob, N * sizeof(double));

    for (int h = 0; h < n_strata; h++) {
        R_CheckUserInterrupt();
        if (stratum_sizes[h] < max_cand_stratum) continue;

        indexlist_clear(ws->idx);
        for (int i = 0; i < stratum_sizes[h]; i++) {
            indexlist_add(ws->idx, stratum_units[h][i]);
        }
        indexlist_shuffle(ws->idx);

        build_amat_stratum(ws, prob, X, stratum_units[h], stratum_sizes[h]);

        cube_flight(ws);

        int new_size = 0;
        for (int i = 0; i < stratum_sizes[h]; i++) {
            int id = stratum_units[h][i];
            if (!PROB_IS_INT(ws->prob[id], eps)) {
                stratum_units[h][new_size++] = id;
            }
        }
        stratum_sizes[h] = new_size;
    }

    memcpy(work_prob, ws->prob, N * sizeof(double));

    /* PHASE 2: Global flight across strata */
    int total_remaining = 0;
    int active_strata = 0;
    for (int h = 0; h < n_strata; h++) {
        total_remaining += stratum_sizes[h];
        if (stratum_sizes[h] > 0) active_strata++;
    }

    if (total_remaining > 0 && active_strata > 0) {
        int p_global = active_strata + p_orig;
        int max_cand_global = p_global + 1;

        if (total_remaining >= max_cand_global) {
            CubeWorkspace *ws_global =
                cube_workspace_alloc(N, p_global, 0, eps);
            if (wr) {
                /* The same hit counts as the phases within strata */
                ws_global->wr = 1;
                ws_global->hits = hits_out;
            }
            memcpy(ws_global->prob, work_prob, N * sizeof(double));

            int *active_levels = (int *)R_alloc(active_strata, sizeof(int));
            int ai = 0;
            for (int h = 0; h < n_strata; h++) {
                if (stratum_sizes[h] > 0) {
                    active_levels[ai++] = h + 1;
                }
            }

            indexlist_clear(ws_global->idx);
            for (int h = 0; h < n_strata; h++) {
                for (int i = 0; i < stratum_sizes[h]; i++) {
                    indexlist_add(ws_global->idx, stratum_units[h][i]);
                }
            }
            indexlist_shuffle(ws_global->idx);

            build_amat_global(ws_global, prob, X, p_orig, active_strata,
                              strata, active_levels);

            cube_flight(ws_global);

            memcpy(work_prob, ws_global->prob, N * sizeof(double));
            for (int h = 0; h < n_strata; h++) {
                int new_size = 0;
                for (int i = 0; i < stratum_sizes[h]; i++) {
                    int id = stratum_units[h][i];
                    if (!PROB_IS_INT(ws_global->prob[id], eps)) {
                        stratum_units[h][new_size++] = id;
                    }
                }
                stratum_sizes[h] = new_size;
            }
        }
    }

    /* PHASE 3: Landing per stratum */
    memcpy(ws->prob, work_prob, N * sizeof(double));

    for (int h = 0; h < n_strata; h++) {
        R_CheckUserInterrupt();
        if (stratum_sizes[h] == 0) continue;

        indexlist_clear(ws->idx);
        for (int i = 0; i < stratum_sizes[h]; i++) {
            indexlist_add(ws->idx, stratum_units[h][i]);
        }

        build_amat_stratum(ws, prob, X, stratum_units[h], stratum_sizes[h]);

        cube_landing(ws);
    }

    cube_diag_copy(ws, diag);
    if (wr) {
        int total = 0;
        for (int i = 0; i < N; i++) {
            if (ws->prob[i] != 0.0) {
                error("internal error: the stratified with-replacement cube "
                      "left unit %d with a fractional part %g", i + 1,
                      ws->prob[i]);
            }
            total += hits_out[i];
        }
        return total;
    }
    return sampling_extract_selected(
        ws->prob, N, 1.0 - eps, out_idx, N
    );
}

/* --- R-callable entry points -------------------------------------------- */

/* A batch replicate of the wrong size cannot fill its column of n rows
 * (the extractor stops at the capacity). The first one is reported as
 * attribute "bad_size" = c(replicate, size), and .check_cube_takes()
 * raises the error in R, as for a single draw. */
static void cube_attach_bad_size(SEXP result, const int *bad) {
    if (bad[0] == 0) return;
    SEXP b = PROTECT(allocVector(INTSXP, 2));
    INTEGER(b)[0] = bad[0];
    INTEGER(b)[1] = bad[1];
    setAttrib(result, install("bad_size"), b);
    UNPROTECT(1);
}

SEXP C_cube(SEXP prob_sexp, SEXP X_sexp, SEXP B_sexp, SEXP r_sexp,
            SEXP eps_sexp) {
    const int N = length(prob_sexp);
    int p = 0;
    cube_check_X_dim(X_sexp, N, &p);
    const int q = cube_check_bounds(B_sexp, r_sexp, N);

    const double eps = asReal(eps_sexp);
    const double *prob = REAL(prob_sexp);
    const double *X = REAL(X_sexp);
    const double *B = REAL(B_sexp);
    const double *r = REAL(r_sexp);
    int *selected = (int *)R_alloc(N, sizeof(int));
    int *diag = (int *)R_alloc(1 + p, sizeof(int));
    int n_dropped = 0;

    GetRNGstate();
    int n_selected = cube_draw_unstratified(
        prob, X, B, r, N, p, q, eps, selected, &n_dropped, diag
    );
    PutRNGstate();

    SEXP result = PROTECT(allocVector(INTSXP, n_selected));
    memcpy(INTEGER(result), selected, (size_t)n_selected * sizeof(int));
    cube_diag_attach(result, diag, p, 1);
    if (n_dropped > 0) {
        SEXP relaxed = PROTECT(ScalarInteger(n_dropped));
        setAttrib(result, install("relaxed"), relaxed);
        UNPROTECT(1);
    }
    UNPROTECT(1);
    return result;
}

SEXP C_cube_batch(SEXP prob_sexp, SEXP X_sexp, SEXP B_sexp, SEXP r_sexp,
                  SEXP eps_sexp, SEXP nrep_sexp) {
    const int N = length(prob_sexp);
    int p = 0;
    cube_check_X_dim(X_sexp, N, &p);
    const int q = cube_check_bounds(B_sexp, r_sexp, N);

    const int nrep = INTEGER(nrep_sexp)[0];
    const double eps = asReal(eps_sexp);
    const double *prob = REAL(prob_sexp);
    const double *X = REAL(X_sexp);

    double n_sum = 0.0;
    for (int i = 0; i < N; i++) n_sum += prob[i];
    const int n_target = (int)(n_sum + 0.5);

    SEXP result = PROTECT(allocMatrix(INTSXP, n_target, nrep));
    int bad[2] = {0, 0};
    int *res = INTEGER(result);

    if (nrep <= 0) {
        UNPROTECT(1);
        return result;
    }

    /* Allocate workspace once; build A = X/pi once (constant across reps) */
    CubeWorkspace *ws = cube_workspace_alloc(N, p, q, eps);
    if (q > 0) {
        ws->bcols = REAL(B_sexp);
        memcpy(ws->rvec, REAL(r_sexp), (size_t)q * sizeof(double));
    }
    cube_workspace_build_amat(ws, prob, X);

    int relaxed_reps = 0;
    int *diag = (int *)R_alloc((size_t)nrep * (1 + p), sizeof(int));

    GetRNGstate();
    for (int s = 0; s < nrep; s++) {
        if (s % 32 == 0) R_CheckUserInterrupt();

        cube_workspace_reset(ws, prob);
        cube_ineq_reset(ws);
        cube_flight(ws);
        cube_landing(ws);
        if (ws->n_dropped > 0) relaxed_reps++;
        cube_diag_copy(ws, diag + (R_xlen_t)s * (1 + p));

        int *col = res + (R_xlen_t)s * n_target;
        int n_selected = sampling_extract_selected(
            ws->prob, N, 1.0 - eps, col, n_target
        );
        if (n_selected != n_target && bad[0] == 0) {
            bad[0] = s + 1;
            bad[1] = n_selected;
        }
    }
    PutRNGstate();
    cube_attach_bad_size(result, bad);

    cube_diag_attach(result, diag, p, nrep);
    if (relaxed_reps > 0) {
        SEXP relaxed_reps_sexp = PROTECT(ScalarInteger(relaxed_reps));
        setAttrib(result, install("relaxed_reps"), relaxed_reps_sexp);
        UNPROTECT(1);
    }
    UNPROTECT(1);
    return result;
}


/* --- With-replacement cube (Rubin and Chauvet 2026) ---------------------- */

/* Start a with-replacement draw: book the whole part of each expected hit
 * and walk on the fractional parts. The R layer refuses a fractional part
 * within eps of 0 or 1, so the whole parts are exact. */
static void cube_wr_reset(CubeWorkspace *ws, const double *hits_exp,
                          double *frac) {
    for (int i = 0; i < ws->N; i++) {
        double whole = floor(hits_exp[i]);
        ws->hits[i] = (int)whole;
        frac[i] = hits_exp[i] - whole;
    }
    cube_workspace_reset(ws, frac);
}

/* Hits of the draw in ws, checked to sum to n; returns the sum */
static int cube_wr_collect(const CubeWorkspace *ws, int *out) {
    int total = 0;
    for (int i = 0; i < ws->N; i++) {
        if (ws->prob[i] != 0.0) {
            error("internal error: the with-replacement cube left unit %d "
                  "with a fractional part %g", i + 1, ws->prob[i]);
        }
        out[i] = ws->hits[i];
        total += ws->hits[i];
    }
    return total;
}

static CubeWorkspace *cube_wr_setup(SEXP prob_sexp, SEXP X_sexp,
                                    SEXP eps_sexp, int *p_out,
                                    double **frac) {
    const int N = length(prob_sexp);
    int p = 0;
    cube_check_X_dim(X_sexp, N, &p);
    CubeWorkspace *ws = cube_workspace_alloc(N, p, 0, asReal(eps_sexp));
    cube_wr_mode(ws);
    /* A = X / expected hits, the balancing equations of the paper */
    cube_workspace_build_amat(ws, REAL(prob_sexp), REAL(X_sexp));
    *frac = (double *)R_alloc(N > 0 ? N : 1, sizeof(double));
    *p_out = p;
    return ws;
}

/* One with-replacement draw: the integer hit counts, with the landing
 * diagnostics as attributes, as C_cube. The R layer checks the totals
 * (.check_cube_takes), since a large eps can move them. */
SEXP C_cube_wr(SEXP prob_sexp, SEXP X_sexp, SEXP eps_sexp) {
    int p;
    double *frac;
    CubeWorkspace *ws = cube_wr_setup(prob_sexp, X_sexp, eps_sexp, &p, &frac);
    const int N = ws->N;
    int *diag = (int *)R_alloc(1 + p, sizeof(int));

    GetRNGstate();
    cube_wr_reset(ws, REAL(prob_sexp), frac);
    cube_flight(ws);
    cube_landing(ws);
    PutRNGstate();
    cube_diag_copy(ws, diag);

    SEXP result = PROTECT(allocVector(INTSXP, N));
    cube_wr_collect(ws, INTEGER(result));
    cube_diag_attach(result, diag, p, 1);
    UNPROTECT(1);
    return result;
}

/* nrep draws: an N x nrep matrix of hit counts, one workspace for all,
 * totals checked in R as for C_cube_wr */
SEXP C_cube_wr_batch(SEXP prob_sexp, SEXP X_sexp, SEXP eps_sexp,
                     SEXP nrep_sexp) {
    int p;
    double *frac;
    CubeWorkspace *ws = cube_wr_setup(prob_sexp, X_sexp, eps_sexp, &p, &frac);
    const int N = ws->N;
    const int nrep = INTEGER(nrep_sexp)[0];
    int *diag = (int *)R_alloc((size_t)(nrep > 0 ? nrep : 1) * (1 + p),
                               sizeof(int));

    SEXP result = PROTECT(allocMatrix(INTSXP, N, nrep));
    GetRNGstate();
    for (int s = 0; s < nrep; s++) {
        if (s % 32 == 0) R_CheckUserInterrupt();
        cube_wr_reset(ws, REAL(prob_sexp), frac);
        cube_flight(ws);
        cube_landing(ws);
        cube_diag_copy(ws, diag + (R_xlen_t)s * (1 + p));
        cube_wr_collect(ws, INTEGER(result) + (R_xlen_t)s * N);
    }
    PutRNGstate();
    cube_diag_attach(result, diag, p, nrep);
    UNPROTECT(1);
    return result;
}

/* The flight alone: hits carried plus the fractional parts left, as
 * doubles. Internal, for the balance invariant of the flight. */
SEXP C_cube_wr_flight(SEXP prob_sexp, SEXP X_sexp, SEXP eps_sexp) {
    int p;
    double *frac;
    CubeWorkspace *ws = cube_wr_setup(prob_sexp, X_sexp, eps_sexp, &p, &frac);
    GetRNGstate();
    cube_wr_reset(ws, REAL(prob_sexp), frac);
    cube_flight(ws);
    PutRNGstate();
    SEXP result = PROTECT(allocVector(REALSXP, ws->N));
    for (int i = 0; i < ws->N; i++) {
        REAL(result)[i] = (double)ws->hits[i] + ws->prob[i];
    }
    UNPROTECT(1);
    return result;
}

/*
 * C_cube_stratified: Stratified cube method (Chauvet & Tillé, 2006/2009)
 *
 * Three phases:
 *   1. Per-stratum flight: balance within each stratum
 *   2. Global flight: balance across strata with stratum size constraints
 *   3. Per-stratum landing: resolve remaining undecided units
 */
/* Stratified with replacement: the hit counts of one draw, with the landing
 * diagnostics as attributes */
SEXP C_cube_wr_stratified(SEXP prob_sexp, SEXP X_sexp, SEXP strata_sexp,
                          SEXP eps_sexp) {
    const int N = length(prob_sexp);
    int p_orig = 0;
    cube_check_X_dim(X_sexp, N, &p_orig);
    if (length(strata_sexp) != N) {
        error("length(strata) = %d does not match length(hits) = %d",
              length(strata_sexp), N);
    }
    const int *strata = INTEGER(strata_sexp);
    const int n_strata = cube_strata_nlevels(strata, N);
    int *diag = (int *)R_alloc(2 + p_orig, sizeof(int));

    SEXP result = PROTECT(allocVector(INTSXP, N));
    GetRNGstate();
    cube_draw_stratified(REAL(prob_sexp), REAL(X_sexp), strata, N, p_orig,
                         n_strata, asReal(eps_sexp), NULL, diag,
                         INTEGER(result));
    PutRNGstate();
    cube_diag_attach(result, diag, p_orig + 1, 1);
    UNPROTECT(1);
    return result;
}

/* nrep stratified draws with replacement: an N x nrep matrix of hit counts.
 * Each draw's working memory is released before the next (vmaxset). */
SEXP C_cube_wr_stratified_batch(SEXP prob_sexp, SEXP X_sexp, SEXP strata_sexp,
                                SEXP eps_sexp, SEXP nrep_sexp) {
    const int N = length(prob_sexp);
    int p_orig = 0;
    cube_check_X_dim(X_sexp, N, &p_orig);
    if (length(strata_sexp) != N) {
        error("length(strata) = %d does not match length(hits) = %d",
              length(strata_sexp), N);
    }
    const int nrep = INTEGER(nrep_sexp)[0];
    const int *strata = INTEGER(strata_sexp);
    const int n_strata = cube_strata_nlevels(strata, N);
    const double eps = asReal(eps_sexp);
    int *diag = (int *)R_alloc((size_t)(nrep > 0 ? nrep : 1) * (2 + p_orig),
                               sizeof(int));

    SEXP result = PROTECT(allocMatrix(INTSXP, N, nrep));
    GetRNGstate();
    for (int s = 0; s < nrep; s++) {
        if (s % 32 == 0) R_CheckUserInterrupt();
        const void *vmax = vmaxget();
        cube_draw_stratified(REAL(prob_sexp), REAL(X_sexp), strata, N, p_orig,
                             n_strata, eps, NULL,
                             diag + (R_xlen_t)s * (2 + p_orig),
                             INTEGER(result) + (R_xlen_t)s * N);
        vmaxset(vmax);
    }
    PutRNGstate();
    cube_diag_attach(result, diag, p_orig + 1, nrep);
    UNPROTECT(1);
    return result;
}

SEXP C_cube_stratified(SEXP prob_sexp, SEXP X_sexp, SEXP strata_sexp,
                       SEXP eps_sexp) {
    const int N = length(prob_sexp);
    int p_orig = 0;
    cube_check_X_dim(X_sexp, N, &p_orig);

    if (length(strata_sexp) != N) {
        error("length(strata) = %d does not match length(prob) = %d",
              length(strata_sexp), N);
    }

    const double eps = asReal(eps_sexp);
    const double *prob = REAL(prob_sexp);
    const double *X = REAL(X_sexp);
    const int *strata = INTEGER(strata_sexp);
    const int n_strata = cube_strata_nlevels(strata, N);
    int *selected = (int *)R_alloc(N, sizeof(int));
    int *diag = (int *)R_alloc(2 + p_orig, sizeof(int));

    GetRNGstate();
    int n_selected = cube_draw_stratified(
        prob, X, strata, N, p_orig, n_strata, eps, selected, diag, NULL
    );
    PutRNGstate();

    SEXP result = PROTECT(allocVector(INTSXP, n_selected));
    memcpy(INTEGER(result), selected, (size_t)n_selected * sizeof(int));
    cube_diag_attach(result, diag, p_orig + 1, 1);
    UNPROTECT(1);
    return result;
}

SEXP C_cube_stratified_batch(SEXP prob_sexp, SEXP X_sexp, SEXP strata_sexp,
                             SEXP eps_sexp, SEXP nrep_sexp) {
    const int N = length(prob_sexp);
    int p_orig = 0;
    cube_check_X_dim(X_sexp, N, &p_orig);

    if (length(strata_sexp) != N) {
        error("length(strata) = %d does not match length(prob) = %d",
              length(strata_sexp), N);
    }

    const int nrep = INTEGER(nrep_sexp)[0];
    const double eps = asReal(eps_sexp);
    const double *prob = REAL(prob_sexp);
    const double *X = REAL(X_sexp);
    const int *strata = INTEGER(strata_sexp);
    const int n_strata = cube_strata_nlevels(strata, N);

    double n_sum = 0.0;
    for (int i = 0; i < N; i++) n_sum += prob[i];
    const int n_target = (int)(n_sum + 0.5);

    SEXP result = PROTECT(allocMatrix(INTSXP, n_target, nrep));
    int bad[2] = {0, 0};
    int *res = INTEGER(result);

    if (nrep <= 0) {
        UNPROTECT(1);
        return result;
    }

    /* Precompute base state (constant across replicates) */
    double *base_prob = (double *)R_alloc(N, sizeof(double));
    memcpy(base_prob, prob, N * sizeof(double));

    int *base_sizes = (int *)R_alloc(n_strata, sizeof(int));
    memset(base_sizes, 0, n_strata * sizeof(int));
    for (int i = 0; i < N; i++) {
        if (PROB_IS_ONE(base_prob[i], eps)) {
            base_prob[i] = 1.0;
        } else if (PROB_IS_ZERO(base_prob[i], eps)) {
            base_prob[i] = 0.0;
        } else {
            base_sizes[strata[i] - 1]++;
        }
    }

    int *offsets = (int *)R_alloc(n_strata, sizeof(int));
    offsets[0] = 0;
    for (int h = 1; h < n_strata; h++) {
        offsets[h] = offsets[h - 1] + base_sizes[h - 1];
    }
    int total_active = offsets[n_strata - 1] + base_sizes[n_strata - 1];

    int *base_all_units = (int *)R_alloc(total_active > 0 ? total_active : 1,
                                         sizeof(int));
    int **base_units = (int **)R_alloc(n_strata, sizeof(int *));
    for (int h = 0; h < n_strata; h++) {
        base_units[h] = base_all_units + offsets[h];
    }

    int *fill_pos = (int *)R_alloc(n_strata, sizeof(int));
    memset(fill_pos, 0, n_strata * sizeof(int));
    for (int i = 0; i < N; i++) {
        if (!PROB_IS_INT(base_prob[i], eps)) {
            int h = strata[i] - 1;
            base_units[h][fill_pos[h]++] = i;
        }
    }

    /* Working copies restored from base each replicate */
    int *stratum_sizes = (int *)R_alloc(n_strata, sizeof(int));
    int *work_all_units = (int *)R_alloc(total_active > 0 ? total_active : 1,
                                         sizeof(int));
    int **stratum_units = (int **)R_alloc(n_strata, sizeof(int *));
    for (int h = 0; h < n_strata; h++) {
        stratum_units[h] = work_all_units + offsets[h];
    }
    int *active_levels = (int *)R_alloc(n_strata, sizeof(int));

    /* Precompute X/pi once (avoids N*p_orig divisions per replicate) */
    double *Xpi = (double *)R_alloc((size_t)N * p_orig, sizeof(double));
    build_x_over_pi(Xpi, prob, X, N, p_orig, eps);

    /* Allocate workspaces once (reused across replicates) */
    int p_stratum = p_orig + 1;
    int max_cand_stratum = p_stratum + 1;
    CubeWorkspace *ws = cube_workspace_alloc(N, p_stratum, 0, eps);
    /* ws_global allocated with max p = n_strata + p_orig; actual p set per rep */
    CubeWorkspace *ws_global = cube_workspace_alloc(N, n_strata + p_orig, 0, eps);
    int *diag = (int *)R_alloc((size_t)nrep * (1 + p_stratum), sizeof(int));

    GetRNGstate();
    for (int s = 0; s < nrep; s++) {
        if (s % 32 == 0) R_CheckUserInterrupt();

        /* Restore base state */
        memcpy(ws->prob, base_prob, N * sizeof(double));
        memcpy(stratum_sizes, base_sizes, n_strata * sizeof(int));
        cube_diag_clear(ws);
        if (total_active > 0) {
            memcpy(work_all_units, base_all_units, total_active * sizeof(int));
        }

        /* PHASE 1: Flight per stratum */
        for (int h = 0; h < n_strata; h++) {
            if (stratum_sizes[h] < max_cand_stratum) continue;

            indexlist_clear(ws->idx);
            for (int i = 0; i < stratum_sizes[h]; i++) {
                indexlist_add(ws->idx, stratum_units[h][i]);
            }
            indexlist_shuffle(ws->idx);

            build_amat_stratum_xpi(ws, Xpi, stratum_units[h], stratum_sizes[h]);
            cube_flight(ws);

            int new_size = 0;
            for (int i = 0; i < stratum_sizes[h]; i++) {
                int id = stratum_units[h][i];
                if (!PROB_IS_INT(ws->prob[id], eps)) {
                    stratum_units[h][new_size++] = id;
                }
            }
            stratum_sizes[h] = new_size;
        }

        /* PHASE 2: Global flight across strata */
        int total_remaining = 0;
        int active_strata = 0;
        for (int h = 0; h < n_strata; h++) {
            total_remaining += stratum_sizes[h];
            if (stratum_sizes[h] > 0) active_strata++;
        }

        if (total_remaining > 0 && active_strata > 0) {
            int p_global = active_strata + p_orig;
            int max_cand_global = p_global + 1;

            if (total_remaining >= max_cand_global) {
                ws_global->p = p_global;
                memcpy(ws_global->prob, ws->prob, N * sizeof(double));

                int ai = 0;
                for (int h = 0; h < n_strata; h++) {
                    if (stratum_sizes[h] > 0) {
                        active_levels[ai++] = h + 1;
                    }
                }

                indexlist_clear(ws_global->idx);
                for (int h = 0; h < n_strata; h++) {
                    for (int i = 0; i < stratum_sizes[h]; i++) {
                        indexlist_add(ws_global->idx, stratum_units[h][i]);
                    }
                }
                indexlist_shuffle(ws_global->idx);

                build_amat_global_xpi(
                    ws_global, Xpi, p_orig, active_strata,
                    strata, active_levels
                );
                cube_flight(ws_global);

                for (int h = 0; h < n_strata; h++) {
                    int new_size = 0;
                    for (int i = 0; i < stratum_sizes[h]; i++) {
                        int id = stratum_units[h][i];
                        if (!PROB_IS_INT(ws_global->prob[id], eps)) {
                            stratum_units[h][new_size++] = id;
                        }
                    }
                    stratum_sizes[h] = new_size;
                }

                memcpy(ws->prob, ws_global->prob, N * sizeof(double));
            }
        }

        /* PHASE 3: Landing per stratum */
        for (int h = 0; h < n_strata; h++) {
            if (stratum_sizes[h] == 0) continue;

            indexlist_clear(ws->idx);
            for (int i = 0; i < stratum_sizes[h]; i++) {
                indexlist_add(ws->idx, stratum_units[h][i]);
            }

            build_amat_stratum_xpi(ws, Xpi, stratum_units[h], stratum_sizes[h]);
            cube_landing(ws);
        }
        cube_diag_copy(ws, diag + (R_xlen_t)s * (1 + p_stratum));

        int *col = res + (R_xlen_t)s * n_target;
        int n_selected = sampling_extract_selected(
            ws->prob, N, 1.0 - eps, col, n_target
        );
        if (n_selected != n_target && bad[0] == 0) {
            bad[0] = s + 1;
            bad[1] = n_selected;
        }
    }
    PutRNGstate();
    cube_attach_bad_size(result, bad);

    cube_diag_attach(result, diag, p_stratum, nrep);
    UNPROTECT(1);
    return result;
}
