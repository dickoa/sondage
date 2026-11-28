/*
 * up_scps.c: Spatially correlated Poisson sampling (Grafstrom, 2012)
 *
 * This is an independent implementation of the maximal-weight strategy
 * described in:
 *   Grafstrom, A. (2012). Spatially correlated Poisson sampling.
 *   Journal of Statistical Planning and Inference, 142(1), 139-147.
 *
 * At each step an undecided unit i is chosen uniformly at random and its
 * outcome is fixed by a Bernoulli draw with its current conditional
 * probability p_i.  The resulting probability displacement is distributed
 * to nearby undecided units with non-negative weights that sum to one.
 * Each neighbor receives as much weight as its feasibility bound allows,
 * beginning with the closest distance group.  Equal-distance units share
 * the remaining weight as evenly as their bounds permit.
 *
 * Finding the distance at which the cumulative feasible weight reaches one
 * is a weighted-selection problem.  Only the units up to that distance
 * receive weight, so a step visits the undecided units in increasing
 * distance through the k-d tree of kdtree_core.h, whole distance groups at
 * a time, and stops at the first group where the cumulative capacity
 * reaches one.  With continuous spreading variables a step then touches a
 * few dozen units instead of the whole pool.  When distances tie over a
 * large share of the pool, as with a 0/1 spreading variable, every tied
 * unit receives weight anyway, and the step falls back to the linear scan:
 * all undecided units, with randomized three-way quickselect for the
 * cutoff.  Both routes find the same cutoff group and assign the same
 * weights, up to the order in which capacities are summed.  The linear
 * scan costs O(N * d) per step and stores no distance matrix.
 *
 * With permanent random numbers u (Grafstrom & Matei, 2018), the method is
 * the list-sequential correlated Poisson scheme of Bondesson & Thorburn
 * (2008): units are visited in row order, unit k is selected when
 * u_k < p_k, and its displacement goes only to undecided units after k.
 * The quickselect pivot then comes from a local generator reset at each
 * draw, so the sample is a function of pik, spread and u alone and R's
 * random number stream is left untouched.
 */

#include "sampling_core.h"
#include "spatial_core.h"
#include "kdtree_core.h"
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int id;
    double distance;
    double capacity;
    double weight;
} ScpsCandidate;

typedef struct {
    SpatialPool pool;
    ScpsCandidate *candidate;
    /* k-d tree over the units undecided at the start, kept in step with
     * the pool, and the min-heap of its search */
    KdTree *tree;
    double *heap_key;
    int *heap_item;     /* node index, or -(unit + 1) for a unit */
    int heap_cap;
    int linear_hold;    /* steps left on the linear scan after a fallback */
} ScpsWorkspace;

static void scps_workspace_init(ScpsWorkspace *work, int N, const double *prob,
                                const double *spread, int d) {
    spatial_pool_init(&work->pool, N);
    work->candidate = (ScpsCandidate *)R_alloc(N, sizeof(ScpsCandidate));
    work->tree = kd_build(spread, N, d, prob);
    work->heap_cap = work->tree->n_node + N + 1;
    work->heap_key = (double *)R_alloc(work->heap_cap, sizeof(double));
    work->heap_item = (int *)R_alloc(work->heap_cap, sizeof(int));
    work->linear_hold = 0;
}

/* A unit leaves the pool and the tree together */
static void scps_remove(ScpsWorkspace *work, int id) {
    spatial_pool_remove(&work->pool, id);
    kd_remove(work->tree, id);
}

static void scps_swap(ScpsCandidate *left, ScpsCandidate *right) {
    ScpsCandidate tmp = *left;
    *left = *right;
    *right = tmp;
}

/* Uniform on [0, 1) for the quickselect pivot: R's generator, or with
 * permanent random numbers a splitmix64 stream local to the draw. */
static double scps_pivot_uniform(uint64_t *state) {
    if (state == NULL) return unif_rand();
    uint64_t z = (*state += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    z ^= z >> 31;
    return (double)(z >> 11) * (1.0 / 9007199254740992.0);
}

/* Return the smallest distance whose cumulative candidate capacity reaches
 * target.  Equal distances are kept together, which is important on grids.
 * The randomized pivot gives expected linear work per selection. */
static double scps_weighted_cutoff(ScpsCandidate *candidate, int n,
                                   double target, uint64_t *pivot_state) {
    int lo = 0;
    int hi = n;

    while (hi - lo > 1) {
        int pivot_position =
            lo + (int)(scps_pivot_uniform(pivot_state) * (hi - lo));
        if (pivot_position >= hi) pivot_position = hi - 1;
        double pivot = candidate[pivot_position].distance;

        int less = lo;
        int scan = lo;
        int greater = hi;
        double less_capacity = 0.0;
        double equal_capacity = 0.0;

        while (scan < greater) {
            double value = candidate[scan].distance;
            if (value < pivot) {
                less_capacity += candidate[scan].capacity;
                scps_swap(candidate + less, candidate + scan);
                less++;
                scan++;
            } else if (value > pivot) {
                greater--;
                scps_swap(candidate + scan, candidate + greater);
            } else {
                equal_capacity += candidate[scan].capacity;
                scan++;
            }
        }

        /* If the lower group alone can carry target, continue there */
        double tol = 64.0 * DBL_EPSILON * (1.0 + target);
        if (target < less_capacity - tol) {
            hi = less;
        } else if (target <= less_capacity + equal_capacity + tol) {
            return pivot;
        } else {
            target -= less_capacity + equal_capacity;
            lo = greater;
        }
    }

    return candidate[lo].distance;
}

static int scps_capacity_compare(const void *left, const void *right) {
    double a = ((const ScpsCandidate *)left)->capacity;
    double b = ((const ScpsCandidate *)right)->capacity;
    return (a > b) - (a < b);
}

/* Assign maximal weights once the cutoff distance is known. */
static void scps_assign_weights(ScpsCandidate *candidate, int n,
                                double cutoff) {
    int closer = 0;
    int scan = 0;
    int farther = n;

    /* Regroup so the cutoff-distance candidates are contiguous. */
    while (scan < farther) {
        double value = candidate[scan].distance;
        if (value < cutoff) {
            scps_swap(candidate + closer, candidate + scan);
            closer++;
            scan++;
        } else if (value > cutoff) {
            farther--;
            scps_swap(candidate + scan, candidate + farther);
        } else {
            scan++;
        }
    }

    double remaining = 1.0;
    for (int k = 0; k < closer; k++) {
        candidate[k].weight = candidate[k].capacity;
        remaining -= candidate[k].weight;
    }
    for (int k = farther; k < n; k++) candidate[k].weight = 0.0;

    if (remaining < 0.0 && remaining > -128.0 * DBL_EPSILON) {
        remaining = 0.0;
    }

    int tied = farther - closer;

    /* Equal shares for the whole cutoff group: no sort needed */
    if (tied > 0) {
        double min_capacity = candidate[closer].capacity;
        for (int k = closer + 1; k < farther; k++) {
            if (candidate[k].capacity < min_capacity) {
                min_capacity = candidate[k].capacity;
            }
        }
        double share = remaining / tied;
        if (min_capacity > share) {
            for (int k = closer; k < farther; k++) {
                candidate[k].weight = share;
            }
            return;
        }
    }

    qsort(candidate + closer, (size_t)tied, sizeof(ScpsCandidate),
          scps_capacity_compare);

    /* Water filling: equal weights within the cutoff group, except where a
     * unit's feasibility capacity is too small to receive the equal share. */
    int first_equal = closer;
    while (first_equal < farther) {
        int left = farther - first_equal;
        double share = remaining / left;
        if (candidate[first_equal].capacity <= share) {
            candidate[first_equal].weight = candidate[first_equal].capacity;
            remaining -= candidate[first_equal].weight;
            first_equal++;
        } else {
            for (int k = first_equal; k < farther; k++) {
                candidate[k].weight = share;
            }
            remaining = 0.0;
            break;
        }
    }

    /* Absorb the final few ulps so the weights sum exactly to one in the
     * arithmetic subsequently used by the probability update. */
    if (remaining != 0.0 && farther > closer) {
        candidate[farther - 1].weight += remaining;
    }
}

static void scps_settle(ScpsWorkspace *work, double *prob, int id,
                        double eps) {
    if (prob[id] <= eps) {
        prob[id] = 0.0;
        scps_remove(work, id);
    } else if (prob[id] >= 1.0 - eps) {
        prob[id] = 1.0;
        scps_remove(work, id);
    }
}

/* Restore the probability mass lost or gained through floating-point
 * arithmetic and boundary snapping in one update.  In exact arithmetic the
 * step-unit displacement and the weighted neighbor displacements cancel.
 * Keeping that invariant numerically prevents tiny errors from accumulating
 * until a later maximal-weight system appears infeasible. */
static int scps_correct_mass(ScpsWorkspace *work, double *prob,
                             double correction, double eps,
                             double mass_tolerance) {
    SpatialPool *pool = &work->pool;
    double tolerance = 4.0 * DBL_EPSILON * (1.0 + fabs(correction));

    while (fabs(correction) > tolerance && pool->len > 0) {
        int best_id = -1;
        double best_room = 0.0;
        for (int k = 0; k < pool->len; k++) {
            int id = pool->list[k];
            double room = (correction > 0.0) ? 1.0 - prob[id] : prob[id];
            if (room > best_room) {
                best_room = room;
                best_id = id;
            }
        }

        if (best_id < 0 || best_room <= 0.0) return 0;
        double amount = fmin(fabs(correction), best_room);
        double change = (correction > 0.0) ? amount : -amount;
        double before = prob[best_id];
        prob[best_id] += change;
        double actual_change = prob[best_id] - before;
        if (actual_change == 0.0) return fabs(correction) <= mass_tolerance;
        correction -= actual_change;
        scps_settle(work, prob, best_id, eps);
    }

    return fabs(correction) <= mass_tolerance;
}

static int scps_build_candidates(ScpsWorkspace *work, const double *prob,
                                 const double *spread, int N, int d,
                                 int step_id, double step_prob) {
    int n = 0;
    for (int k = 0; k < work->pool.len; k++) {
        int id = work->pool.list[k];
        if (id == step_id) continue;

        double distance = 0.0;
        for (int column = 0; column < d; column++) {
            const size_t off = (size_t)column * (size_t)N;
            double delta = spread[off + (size_t)id] -
                           spread[off + (size_t)step_id];
            distance += delta * delta;
        }

        double p = prob[id];
        double capacity_selected = (1.0 - p) / step_prob;
        double capacity_rejected = p / (1.0 - step_prob);

        work->candidate[n].id = id;
        work->candidate[n].distance = distance;
        work->candidate[n].capacity = fmin(capacity_selected,
                                            capacity_rejected);
        work->candidate[n].weight = 0.0;
        n++;
    }
    return n;
}

/* Min-heap of the tree search: by key, and a node before a unit at the
 * same key, so every unit tied at a distance is reached before a farther
 * one is returned. */
static int scps_heap_less(const ScpsWorkspace *w, int a, int b) {
    if (w->heap_key[a] != w->heap_key[b]) {
        return w->heap_key[a] < w->heap_key[b];
    }
    return w->heap_item[a] >= 0 && w->heap_item[b] < 0;
}

static void scps_heap_swap(ScpsWorkspace *w, int a, int b) {
    double k = w->heap_key[a];
    int it = w->heap_item[a];
    w->heap_key[a] = w->heap_key[b];
    w->heap_item[a] = w->heap_item[b];
    w->heap_key[b] = k;
    w->heap_item[b] = it;
}

static void scps_heap_push(ScpsWorkspace *w, int *len, double key, int item) {
    if (*len >= w->heap_cap) error("internal error: SCPS heap overflow");
    int i = (*len)++;
    w->heap_key[i] = key;
    w->heap_item[i] = item;
    while (i > 0) {
        int parent = (i - 1) / 2;
        if (!scps_heap_less(w, i, parent)) break;
        scps_heap_swap(w, i, parent);
        i = parent;
    }
}

static void scps_heap_pop(ScpsWorkspace *w, int *len) {
    (*len)--;
    w->heap_key[0] = w->heap_key[*len];
    w->heap_item[0] = w->heap_item[*len];
    int i = 0;
    for (;;) {
        int l = 2 * i + 1, r = l + 1, m = i;
        if (l < *len && scps_heap_less(w, l, m)) m = l;
        if (r < *len && scps_heap_less(w, r, m)) m = r;
        if (m == i) break;
        scps_heap_swap(w, i, m);
        i = m;
    }
}

/* Candidates in increasing distance from step_id, whole distance groups
 * at a time, until the cumulative capacity reaches one within the
 * tolerance of scps_weighted_cutoff(); the group where it does is the
 * cutoff. Distances come from kd_dist(), the same arithmetic as the linear
 * scan, so the groups are the same. A node's key is its box bound shrunk
 * by the tree margin, never above the distance of a unit inside it.
 *
 * Returns the number of candidates, with the cutoff in *cutoff, or -1
 * when more than `limit` units were visited, or -2 when the pool ran out
 * first (the caller then takes the linear scan, which handles a total
 * capacity below one). */
static int scps_tree_candidates(ScpsWorkspace *work, const double *prob,
                                int step_id, double step_prob, int limit,
                                double *cutoff) {
    KdTree *t = work->tree;
    const double *z = t->z;
    const int N = t->N;
    const int d = t->d;
    const double tol = 64.0 * DBL_EPSILON * 2.0;
    int len = 0;
    int n = 0;
    double cum_before = 0.0;  /* capacity of the groups closer than the current */
    double group_cap = 0.0;
    double group_dist = -1.0;

    if (t->n_node > 0 && t->node[0].live > 0) {
        scps_heap_push(work, &len, 0.0, 0);
    }
    while (len > 0) {
        const double key = work->heap_key[0];
        const int item = work->heap_item[0];
        scps_heap_pop(work, &len);
        if (item >= 0) {
            const KdNode *nd = &t->node[item];
            if (nd->live == 0) continue;
            if (nd->left < 0) {
                for (int i = nd->lo; i < nd->hi; i++) {
                    const int id = t->perm[i];
                    if (!t->alive[id] || id == step_id) continue;
                    scps_heap_push(work, &len,
                                   kd_dist(z, N, d, id, step_id, R_PosInf),
                                   -(id + 1));
                }
            } else {
                scps_heap_push(work, &len,
                               kd_box_bound(t, nd->left, step_id) / t->margin,
                               nd->left);
                scps_heap_push(work, &len,
                               kd_box_bound(t, nd->right, step_id) / t->margin,
                               nd->right);
            }
            continue;
        }
        /* A unit at distance key; a farther distance closes the group */
        if (n > 0 && key != group_dist) {
            if (1.0 <= cum_before + group_cap + tol) {
                *cutoff = group_dist;
                return n;
            }
            cum_before += group_cap;
            group_cap = 0.0;
        }
        if (n >= limit) return -1;
        const int id = -item - 1;
        const double p = prob[id];
        const double capacity = fmin((1.0 - p) / step_prob,
                                     p / (1.0 - step_prob));
        work->candidate[n].id = id;
        work->candidate[n].distance = key;
        work->candidate[n].capacity = capacity;
        work->candidate[n].weight = 0.0;
        group_dist = key;
        group_cap += capacity;
        n++;
    }
    if (n > 0 && 1.0 <= cum_before + group_cap + tol) {
        *cutoff = group_dist;
        return n;
    }
    return -2;
}

/* prn is NULL for the random-order design, or the permanent random
 * numbers for the list-sequential one. */
static int scps_run(double *prob, const double *spread, int N, int d,
                    double eps, const double *prn, ScpsWorkspace *work) {
    spatial_pool_fill(&work->pool, prob, N);
    kd_reset(work->tree);
    work->linear_hold = 0;

    /* A residue of the pik total stays in the pool until the last step,
     * where it is dropped */
    double pool_mass = 0.0;
    for (int k = 0; k < work->pool.len; k++) {
        pool_mass += prob[work->pool.list[k]];
    }
    double mass_excess = pool_mass - round(pool_mass);
    double mass_tolerance = fabs(mass_excess) +
                            128.0 * work->pool.capacity * DBL_EPSILON;
    double correction_tolerance = fmax(1e-12, mass_tolerance);

    uint64_t pivot_state = 0;
    uint64_t *pivot_stream = (prn == NULL) ? NULL : &pivot_state;
    int cursor = 0;

    int steps = 0;
    while (work->pool.len > 1) {
        if ((++steps & 255) == 0) R_CheckUserInterrupt();

        int step_id;
        if (prn == NULL) {
            int position = (int)(unif_rand() * work->pool.len);
            if (position >= work->pool.len) position = work->pool.len - 1;
            step_id = work->pool.list[position];
        } else {
            /* Units only leave the pool, so every unit before the cursor is
             * decided and the next undecided row is the step unit. */
            while (work->pool.reverse[cursor] >= work->pool.len) cursor++;
            step_id = cursor;
        }
        double step_prob = prob[step_id];

        /* The tree search first, unless a recent step fell back */
        int n_candidates = -1;
        double cutoff = 0.0;
        if (work->linear_hold > 0) {
            work->linear_hold--;
        } else {
            int limit = work->pool.len / 8;
            if (limit < 64) limit = 64;
            n_candidates = scps_tree_candidates(
                work, prob, step_id, step_prob, limit, &cutoff
            );
            if (n_candidates == -1) work->linear_hold = 32;
        }

        if (n_candidates < 0) {
            n_candidates = scps_build_candidates(
                work, prob, spread, N, d, step_id, step_prob
            );

            double total_capacity = 0.0;
            for (int k = 0; k < n_candidates; k++) {
                total_capacity += work->candidate[k].capacity;
            }

            /* Follows from the CPS feasibility bounds when the total is whole */
            double feasibility_tolerance =
                mass_tolerance / fmin(step_prob, 1.0 - step_prob);
            if (total_capacity < 1.0 - feasibility_tolerance) {
                return 0;
            }

            double cutoff_target = fmin(1.0, total_capacity);
            cutoff = scps_weighted_cutoff(
                work->candidate, n_candidates, cutoff_target, pivot_stream
            );
        }
        scps_assign_weights(work->candidate, n_candidates, cutoff);

        double u = (prn == NULL) ? unif_rand() : prn[step_id];
        double outcome = (u < step_prob) ? 1.0 : 0.0;
        double displacement = outcome - step_prob;
        double mass_change = displacement;
        prob[step_id] = outcome;
        scps_remove(work, step_id);

        for (int k = 0; k < n_candidates; k++) {
            double weight = work->candidate[k].weight;
            if (weight == 0.0) continue;
            int id = work->candidate[k].id;
            double old_prob = prob[id];
            prob[id] -= displacement * weight;
            scps_settle(work, prob, id, eps);
            mass_change += prob[id] - old_prob;
        }

        if (!scps_correct_mass(
                work, prob, -mass_change, eps, correction_tolerance
            )) {
            return 0;
        }
    }

    /* A lone unresolved probability can only be a rounding residue */
    if (work->pool.len == 1) {
        int id = work->pool.list[0];
        prob[id] = (prob[id] >= 0.5) ? 1.0 : 0.0;
        scps_remove(work, id);
    }
    return 1;
}

SEXP C_scps(SEXP pik_sexp, SEXP spread_sexp, SEXP eps_sexp, SEXP prn_sexp) {
    const int N = length(pik_sexp);
    const int d = spatial_check_spread(spread_sexp, N);

    const double *prn = NULL;
    if (!isNull(prn_sexp)) {
        if (!isReal(prn_sexp) || length(prn_sexp) != N) {
            error("'prn' must be a double vector of length %d", N);
        }
        prn = REAL(prn_sexp);
    }

    const double eps = asReal(eps_sexp);
    double *prob = (double *)R_alloc(N, sizeof(double));
    int *selected = (int *)R_alloc(N, sizeof(int));
    memcpy(prob, REAL(pik_sexp), (size_t)N * sizeof(double));

    ScpsWorkspace work;
    scps_workspace_init(&work, N, prob, REAL(spread_sexp), d);

    if (prn == NULL) GetRNGstate();
    int feasible = scps_run(prob, REAL(spread_sexp), N, d, eps, prn, &work);
    if (prn == NULL) PutRNGstate();
    if (!feasible) error("SCPS maximal weights are numerically infeasible");

    int n_selected = sampling_extract_selected(prob, N, 0.5, selected, N);
    SEXP result = PROTECT(allocVector(INTSXP, n_selected));
    memcpy(INTEGER(result), selected, (size_t)n_selected * sizeof(int));
    UNPROTECT(1);
    return result;
}

SEXP C_scps_batch(SEXP pik_sexp, SEXP spread_sexp, SEXP eps_sexp,
                  SEXP nrep_sexp) {
    const int N = length(pik_sexp);
    const int d = spatial_check_spread(spread_sexp, N);

    const int nrep = INTEGER(nrep_sexp)[0];
    const double eps = asReal(eps_sexp);
    const double *pik = REAL(pik_sexp);
    const double *spread = REAL(spread_sexp);

    double total = 0.0;
    for (int i = 0; i < N; i++) total += pik[i];
    const int n_target = (int)(total + 0.5);

    SEXP result = PROTECT(allocMatrix(INTSXP, n_target, nrep));
    int *out = INTEGER(result);
    double *prob = (double *)R_alloc(N, sizeof(double));
    ScpsWorkspace work;
    scps_workspace_init(&work, N, pik, spread, d);

    int bad[2] = {0, 0};
    GetRNGstate();
    for (int draw = 0; draw < nrep; draw++) {
        if ((draw & 31) == 0) R_CheckUserInterrupt();
        memcpy(prob, pik, (size_t)N * sizeof(double));
        int feasible = scps_run(prob, spread, N, d, eps, NULL, &work);
        if (!feasible) {
            PutRNGstate();
            UNPROTECT(1);
            error("SCPS maximal weights are numerically infeasible in draw %d",
                  draw + 1);
        }

        int *column = out + (R_xlen_t)draw * n_target;
        int n_selected = sampling_extract_selected(
            prob, N, 0.5, column, n_target
        );
        /* The first replicate of the wrong size is reported to R, which
         * raises the classed error, as for the cube */
        if (n_selected != n_target && bad[0] == 0) {
            bad[0] = draw + 1;
            bad[1] = n_selected;
        }
    }
    PutRNGstate();
    if (bad[0] != 0) {
        SEXP b = PROTECT(allocVector(INTSXP, 2));
        INTEGER(b)[0] = bad[0];
        INTEGER(b)[1] = bad[1];
        setAttrib(result, install("bad_size"), b);
        UNPROTECT(1);
    }

    UNPROTECT(1);
    return result;
}
