/*
 * cps_core.h - Shared routines for Conditional Poisson Sampling
 *
 * Poisson-binomial suffix probabilities, conditional selection
 * probabilities, forward probability propagation, and fixed-point
 * calibration.
 *
 * All quantities are kept in the probability domain. The previous
 * implementation stored raw elementary symmetric functions, which grow
 * like binomial coefficients and overflow to Inf near N ~ 1500 for
 * central sample sizes; the resulting non-finite conditionals were
 * clamped to zero, severely biasing selection toward later units.
 */

#ifndef CPS_CORE_H
#define CPS_CORE_H

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* Number of doubles needed for the suffix probability table. */
#define CPS_TABLE_SIZE(N, n) ((size_t)((N) + 1) * (size_t)((n) + 1))

/*
 * f[i*(n+1) + z] = P(exactly z of units i, ..., N-1 are selected)
 * under independent Bernoulli(p_k) with p_k = w_k / (1 + w_k).
 * Rows run i = 0..N (row N is the empty-suffix base case); only
 * z = 0..min(n, N-i) can be nonzero. Every entry lies in [0, 1].
 *
 * The elementary symmetric functions relate to this table through
 * e_z(w_i, ...) = f[i][z] * prod_{k>=i} (1 + w_k), so conditional
 * probability ratios of ESFs can be computed from f directly without
 * ever forming the (overflowing) ESFs themselves.
 */
static inline void cps_compute_f(const double *w, int N, int n, double *f) {
    const int S = n + 1; /* row stride */
    memset(f, 0, CPS_TABLE_SIZE(N, n) * sizeof(double));

    /* size_t: N * S can overflow int */
    f[(size_t)N * S] = 1.0;
    for (int i = N - 1; i >= 0; i--) {
        /* 1 - p as 1 / (1 + w), which keeps its digits for a unit near 1 */
        const double p = w[i] / (1.0 + w[i]);
        const double pc = 1.0 / (1.0 + w[i]);
        const double *fnext = f + (size_t)(i + 1) * S;
        double *fi = f + (size_t)i * S;
        int max_z = N - i;
        if (max_z > n) max_z = n;

        fi[0] = pc * fnext[0];
        for (int z = 1; z <= max_z; z++) {
            fi[z] = pc * fnext[z] + p * fnext[z - 1];
        }
    }
}

/* q(i,z) = P(select i | z+1 still needed from i..N-1) */
static inline double cps_compute_q(const double *w, const double *f,
                                    int N, int n, int i, int z) {
    const int S = n + 1;
    const int r = z + 1; /* selections still needed */

    if (r >= N - i) {
        return 1.0; /* every remaining unit must be selected */
    }

    double denom = f[(size_t)i * S + r];
    if (!(denom > 0.0)) return 0.0;

    double p = w[i] / (1.0 + w[i]);
    double q = p * f[(size_t)(i + 1) * S + (r - 1)] / denom;
    if (q < 0.0) q = 0.0;
    if (q > 1.0) q = 1.0;
    return q;
}

/*
 * First-order inclusion probabilities implied by w, given its suffix
 * table f. pro[z] holds P(z+1 selections still needed on reaching unit
 * i), and pik[i] = sum_z pro[z] * q(i, z).
 *
 * Workspace: pro must hold 2 * n doubles. The first n carry the current
 * row of the forward recurrence, updated in place in ascending z (the new
 * pro[z] reads only the old pro[z] and pro[z + 1]). The last n cache
 * q(i, .), so each conditional is computed once. Entries below
 * z = n - 1 - i are exactly zero, since no more than i units can precede
 * unit i, and are skipped. Each sum keeps the order and terms of the
 * full N x n recurrence, so the result is the same to the last bit.
 */
static inline void cps_compute_pik(const double *w, const double *f,
                                    int N, int n, double *pik, double *pro) {
    double *qrow = pro + n;
    memset(pro, 0, (size_t)n * sizeof(double));
    pro[n - 1] = 1.0;

    for (int i = 0; i < N; i++) {
        int zlo = n - 1 - i;
        if (zlo < 0) zlo = 0;

        double s = 0.0;
        for (int z = zlo; z < n; z++) {
            double q = cps_compute_q(w, f, N, n, i, z);
            qrow[z] = q;
            s += pro[z] * q;
        }
        pik[i] = s;

        if (i + 1 == N) break;
        for (int z = (zlo > 0 ? zlo - 1 : 0); z < n; z++) {
            double v = (z >= zlo) ? pro[z] * (1.0 - qrow[z]) : 0.0;
            if (z + 1 < n) v += pro[z + 1] * qrow[z + 1];
            pro[z] = v;
        }
    }
}

/*
 * Inclusion and exclusion probabilities implied by w, both summed without
 * cancellation, for frames with units too close to 1 for 1 - pik[i] to
 * resolve. The forward pass is that of cps_compute_pik(), with two
 * changes. The complement of a conditional is formed from the table,
 * 1 - q(i, z) = f[i+1][r] / ((1 + w_i) f[i][r]), and not as 1 - q, which
 * keeps the probability of staying in a state exact when q is near 1;
 * cps_compute_pik() forms 1 - q, so after a unit near 1 every later state
 * carries an absolute error near 1e-16, which swamps a tiny pik further
 * on. done is the probability that all n units were drawn before unit i,
 * a sum of positive terms. Then excl[i] = done + sum_z pro[z] (1 - q(i, z))
 * and pik[i] = sum_z pro[z] q(i, z).
 *
 * Workspace: pro must hold 3 * n doubles.
 */
static inline void cps_compute_pik_excl(const double *w, const double *f,
                                         int N, int n, double *pik,
                                         double *excl, double *pro) {
    const int S = n + 1;
    double *qc = pro + n;
    double *qv = pro + 2 * (size_t)n;
    memset(pro, 0, (size_t)n * sizeof(double));
    pro[n - 1] = 1.0;
    double done = 0.0;

    for (int i = 0; i < N; i++) {
        int zlo = n - 1 - i;
        if (zlo < 0) zlo = 0;

        double s = done;
        double sin = 0.0;
        double finish = 0.0;
        for (int z = zlo; z < n; z++) {
            const int r = z + 1;
            double c;
            if (r >= N - i) {
                c = 0.0;
            } else {
                double denom = f[(size_t)i * S + r];
                c = (denom > 0.0)
                    ? f[(size_t)(i + 1) * S + r] / ((1.0 + w[i]) * denom)
                    : 1.0;
                if (c > 1.0) c = 1.0;
            }
            qc[z] = c;
            qv[z] = cps_compute_q(w, f, N, n, i, z);
            s += pro[z] * c;
            sin += pro[z] * qv[z];
            if (z == 0) finish = pro[0] * qv[0];
        }
        excl[i] = s;
        pik[i] = sin;

        if (i + 1 == N) break;
        done += finish;
        for (int z = (zlo > 0 ? zlo - 1 : 0); z < n; z++) {
            double v = (z >= zlo) ? pro[z] * qc[z] : 0.0;
            if (z + 1 < n) v += pro[z + 1] * qv[z + 1];
            pro[z] = v;
        }
    }
}

/* Targets within this of 0 or 1 are calibrated on a relative scale
 * (see cps_calibrate()) */
#define CPS_SMALL 1e-3

/*
 * Outcome of cps_calibrate(), reported back to R when it did not
 * converge. Two units matter and they can differ: the one furthest from
 * its own tolerance, which decides convergence (a unit near 0 or 1 has a
 * relative tolerance), and the one with the largest absolute error,
 * which bounds how far the realized first-order inclusion probabilities
 * are from the target. Indices are in the working vector; absolute
 * errors are the same on the inclusion and the exclusion scale.
 */
typedef struct {
    int converged;
    int iterations;
    int worst_idx;       /* largest error relative to its tolerance */
    double worst_err;    /* its absolute error */
    double worst_tol;    /* its tolerance, absolute */
    int worst_relative;  /* 1 when that tolerance is relative */
    int abs_idx;         /* largest absolute error */
    double abs_err;
    int degenerate;      /* unit whose odds left the range of a double,
                          * or -1; no table is built and nothing may be
                          * drawn or computed from w */
} cps_cal_diag;

/*
 * Score the implied probabilities against the targets. A unit with a
 * target below CPS_SMALL, or above 1 - CPS_SMALL when excl is given
 * (exclusion scale), is scored on the ratio, which a subnormal target
 * cannot underflow: eps * target / CPS_SMALL is 0 for a target near
 * 1e-310. Returns the largest scaled error; below 1 every unit is within
 * its tolerance.
 */
static inline double cps_cal_score(const double *pik_target,
                                   const double *pik_implied,
                                   const double *qtarget, const double *excl,
                                   int N, double eps, cps_cal_diag *d) {
    double worst = -1.0;
    d->worst_idx = -1;
    d->abs_idx = -1;
    d->abs_err = 0.0;
    for (int i = 0; i < N; i++) {
        double diff, scaled, tol;
        int rel = 0;
        if (excl && pik_target[i] > 1.0 - CPS_SMALL) {
            diff = qtarget[i] - excl[i];
            scaled = fabs(1.0 - excl[i] / qtarget[i]) * (CPS_SMALL / eps);
            tol = eps * qtarget[i] / CPS_SMALL;
            rel = 1;
        } else if (pik_target[i] < CPS_SMALL) {
            diff = pik_target[i] - pik_implied[i];
            scaled = fabs(1.0 - pik_implied[i] / pik_target[i]) *
                (CPS_SMALL / eps);
            tol = eps * pik_target[i] / CPS_SMALL;
            rel = 1;
        } else {
            diff = pik_target[i] - pik_implied[i];
            scaled = fabs(diff) / eps;
            tol = eps;
        }
        if (!(scaled <= worst)) {  /* also takes a NaN as the worst */
            worst = scaled;
            d->worst_idx = i;
            d->worst_err = fabs(diff);
            d->worst_tol = tol;
            d->worst_relative = rel;
        }
        if (fabs(diff) > d->abs_err || d->abs_idx < 0) {
            d->abs_err = fabs(diff);
            d->abs_idx = i;
        }
    }
    return worst;
}

/*
 * Calibrate w so CPS achieves pik_target.
 *
 * Outputs:
 *   w[], f[]  - calibrated odds and suffix probability table (set on
 *               exit; f has CPS_TABLE_SIZE(N, n) entries). On
 *               convergence they have passed the check: the odds one
 *               update after the first state that passes, once they pass
 *               as well, else that first state. Earlier versions
 *               returned the later odds without checking them.
 *   *diag     - convergence, iterations and the two units above.
 *
 * The iteration is a fixed-point update: piktilde <- piktilde + diff
 * until every |diff| is below its tolerance, eps. For inclusion
 * probabilities close to 1 the iteration asymptotes at a non-zero defect
 * on the order of (1 - max_pik); diag lets callers emit an informative
 * warning when the target tolerance isn't reached.
 *
 * A unit with a target below CPS_SMALL is calibrated on a relative scale.
 * Its implied probability is close to proportional to its odds, so the
 * update is multiplicative, piktilde <- piktilde * target / implied, and
 * it has no floor; its tolerance is eps * target / CPS_SMALL, a relative
 * error of eps / CPS_SMALL. An absolute tolerance, and the floor of 1e-10
 * the additive update needs, would let a target of 1e-14 end at a
 * realized probability near 5e-11, so 1 / pik weights would be thousands
 * of times too large.
 *
 * A unit with a target above 1 - CPS_SMALL is calibrated the same way
 * on its exclusion probability, from cps_compute_excl(), with its odds
 * formed from that probability. target_c holds the exact 1 - pik_target
 * where the caller has it (the original pik of the complement design,
 * whose working targets 1 - pik round away a tiny pik), or is NULL, and
 * 1 - pik_target is then exact for a target above 1/2. Frames with no
 * target within CPS_SMALL of 0 or 1 follow the additive iteration
 * unchanged.
 */
static inline void cps_calibrate(const double *pik_target,
                                 const double *target_c, int N, int n,
                                 double *w, double *f,
                                 double eps, int max_iter,
                                 cps_cal_diag *diag) {
    diag->converged = 1;
    diag->iterations = 0;
    diag->worst_idx = -1;
    diag->worst_err = 0.0;
    diag->worst_tol = eps;
    diag->worst_relative = 0;
    diag->abs_idx = -1;
    diag->abs_err = 0.0;
    diag->degenerate = -1;

    if (N <= 0 || n <= 0) return;

    /* Equal targets: common odds w = p / (1 - p), in closed form */
    {
        int all_equal = 1;
        double p0 = pik_target[0];
        double tol = 16.0 * DBL_EPSILON * fmax(1.0, fabs(p0));
        for (int i = 1; i < N; i++) {
            if (fabs(pik_target[i] - p0) > tol) {
                all_equal = 0;
                break;
            }
        }
        if (all_equal) {
            double p = p0;
            if (p < 1e-10) p = 1e-10;
            if (p > 1.0 - 1e-10) p = 1.0 - 1e-10;
            double w0 = p / (1.0 - p);
            for (int i = 0; i < N; i++) {
                w[i] = w0;
            }
            cps_compute_f(w, N, n, f);
            diag->iterations = 1;
            return;
        }
    }

    double *pik_implied = (double *) R_alloc(N, sizeof(double));
    int has_high = 0, has_low = 0;
    for (int i = 0; i < N; i++) {
        if (pik_target[i] > 1.0 - CPS_SMALL) has_high = 1;
        if (pik_target[i] < CPS_SMALL) has_low = 1;
    }
    double *qtarget = NULL, *excl = NULL;
    if (has_high) {
        qtarget = (double *) R_alloc(N, sizeof(double));
        excl = (double *) R_alloc(N, sizeof(double));
        for (int i = 0; i < N; i++) {
            qtarget[i] = target_c ? target_c[i] : 1.0 - pik_target[i];
        }
    }

    /* One draw: odds proportional to the targets are exact. The result is
     * still scored, since a target that rounds to 1 cannot be met. */
    if (n == 1) {
        /* Sum of the other odds from prefix and suffix sums, not S - w_i */
        double *suffix = (double *) R_alloc((size_t)N + 1, sizeof(double));
        suffix[N] = 0.0;
        for (int i = N - 1; i >= 0; i--) {
            w[i] = pik_target[i];
            suffix[i] = suffix[i + 1] + w[i];
        }
        cps_compute_f(w, N, n, f);
        double prefix = 0.0;
        for (int i = 0; i < N; i++) {
            const double others = prefix + suffix[i + 1];
            const double S = others + w[i];
            pik_implied[i] = w[i] / S;
            if (excl) excl[i] = others / S;
            prefix += w[i];
        }
        diag->iterations = 1;
        diag->converged =
            cps_cal_score(pik_target, pik_implied, qtarget, excl, N, eps,
                          diag) < 1.0;
        return;
    }

    double *piktilde = (double *) R_alloc(N, sizeof(double));
    double *pro = (double *) R_alloc(3 * (size_t)n, sizeof(double));
    memcpy(piktilde, pik_target, N * sizeof(double));

    /* With units near 0 and near 1 both present, each takes half the step
     * in log space, or the two steps oscillate */
    const int half = has_high && has_low;
    double *w_ok = (double *) R_alloc(N, sizeof(double));
    int certified = 0;
    cps_cal_diag diag_ok = *diag;
    double *qtilde = NULL;
    if (has_high) {
        qtilde = (double *) R_alloc(N, sizeof(double));
        memcpy(qtilde, qtarget, N * sizeof(double));
    }

    for (int iter = 0; iter < max_iter; iter++) {
        R_CheckUserInterrupt();
        for (int i = 0; i < N; i++) {
            if (has_high && pik_target[i] > 1.0 - CPS_SMALL) {
                w[i] = (1.0 - qtilde[i]) / qtilde[i];
                continue;
            }
            double p = piktilde[i];
            if (p < 1e-10 && pik_target[i] >= CPS_SMALL) p = 1e-10;
            if (p > 1.0 - 1e-10) p = 1.0 - 1e-10;
            w[i] = p / (1.0 - p);
        }

        /* Odds outside the range of a double: stop before the table, and R
         * refuses the design */
        for (int i = 0; i < N; i++) {
            if (!(R_FINITE(w[i]) && w[i] > 0.0)) {
                diag->converged = 0;
                diag->degenerate = i;
                return;
            }
        }

        cps_compute_f(w, N, n, f);
        if (has_high) {
            cps_compute_pik_excl(w, f, N, n, pik_implied, excl, pro);
        } else {
            cps_compute_pik(w, f, N, n, pik_implied, pro);
        }

        diag->iterations = iter + 1;
        const int passed = cps_cal_score(pik_target, pik_implied, qtarget,
                                         excl, N, eps, diag) < 1.0;
        if (passed && certified) {
            /* w and f are those just checked */
            return;
        }
        if (passed) {
            /* Keep the checked odds; the next step is returned if it passes too */
            memcpy(w_ok, w, N * sizeof(double));
            certified = 1;
            diag_ok = *diag;
        } else if (certified) {
            /* The extra step failed: return the checked odds */
            memcpy(w, w_ok, N * sizeof(double));
            cps_compute_f(w, N, n, f);
            *diag = diag_ok;
            return;
        }

        for (int i = 0; i < N; i++) {
            if (has_high && pik_target[i] > 1.0 - CPS_SMALL) {
                if (excl[i] > 0.0) {
                    const double r = qtarget[i] / excl[i];
                    qtilde[i] *= half ? sqrt(r) : r;
                } else {
                    qtilde[i] *= 1e10;
                }
                if (qtilde[i] > 0.5) qtilde[i] = 0.5;
            } else if (pik_target[i] < CPS_SMALL) {
                if (pik_implied[i] > 0.0) {
                    const double r = pik_target[i] / pik_implied[i];
                    piktilde[i] *= half ? sqrt(r) : r;
                } else {
                    /* Odds too small to register: raise them */
                    piktilde[i] *= 1e10;
                }
                if (piktilde[i] > 1.0 - 1e-10) piktilde[i] = 1.0 - 1e-10;
            } else {
                piktilde[i] += pik_target[i] - pik_implied[i];
                if (piktilde[i] < 1e-10) piktilde[i] = 1e-10;
                if (piktilde[i] > 1.0 - 1e-10) piktilde[i] = 1.0 - 1e-10;
            }
        }
    }

    if (certified) {
        /* The check of the extra step fell past max_iter */
        memcpy(w, w_ok, N * sizeof(double));
        cps_compute_f(w, N, n, f);
        *diag = diag_ok;
        return;
    }
    /* Not converged: w and f are those of the last check, which diag
     * describes */
    diag->converged = 0;
}

/*
 * Diagnostic of a calibration that did not converge, as a named list
 * for R to warn with (see .cps_check_calibration()), or R_NilValue.
 * Units are 1-based population indices through idx_map, which maps the
 * valid-subset index to the 0-based population index. Units whose
 * targets are within 1e-3 of 0 or 1 are counted, since they are the
 * usual cause. After odds that left the range of a double,
 * degenerate_unit is the unit and the other fields are not meaningful.
 * The caller protects the result.
 */
static inline SEXP cps_diag_sexp(const cps_cal_diag *d, double eps,
                                 const double *pik_valid, int N_valid,
                                 const int *idx_map) {
    if (d->converged) return R_NilValue;
    const double boundary_thresh = 1e-3;
    int near_boundary = 0;
    int first_boundary = NA_INTEGER;
    for (int i = 0; i < N_valid; i++) {
        const double p = pik_valid[i];
        if (p < boundary_thresh || p > 1.0 - boundary_thresh) {
            if (near_boundary == 0) first_boundary = idx_map[i] + 1;
            near_boundary++;
        }
    }
    const char *nm[] = {"iterations", "tolerance", "worst_unit",
                        "worst_pik", "worst_error", "worst_tolerance",
                        "worst_relative", "max_unit", "max_error",
                        "near_boundary", "first_boundary",
                        "degenerate_unit", "degenerate_pik", ""};
    SEXP out = PROTECT(mkNamed(VECSXP, nm));
    const int wi = d->worst_idx, ai = d->abs_idx;
    SET_VECTOR_ELT(out, 0, ScalarInteger(d->iterations));
    SET_VECTOR_ELT(out, 1, ScalarReal(eps));
    SET_VECTOR_ELT(out, 2, ScalarInteger(wi >= 0 ? idx_map[wi] + 1
                                                 : NA_INTEGER));
    SET_VECTOR_ELT(out, 3, ScalarReal(wi >= 0 ? pik_valid[wi] : NA_REAL));
    SET_VECTOR_ELT(out, 4, ScalarReal(d->worst_err));
    SET_VECTOR_ELT(out, 5, ScalarReal(d->worst_tol));
    SET_VECTOR_ELT(out, 6, ScalarLogical(d->worst_relative));
    SET_VECTOR_ELT(out, 7, ScalarInteger(ai >= 0 ? idx_map[ai] + 1
                                                 : NA_INTEGER));
    SET_VECTOR_ELT(out, 8, ScalarReal(d->abs_err));
    SET_VECTOR_ELT(out, 9, ScalarInteger(near_boundary));
    SET_VECTOR_ELT(out, 10, ScalarInteger(first_boundary));
    const int di = d->degenerate;
    SET_VECTOR_ELT(out, 11, ScalarInteger(di >= 0 ? idx_map[di] + 1
                                                  : NA_INTEGER));
    SET_VECTOR_ELT(out, 12, ScalarReal(di >= 0 ? pik_valid[di] : NA_REAL));
    UNPROTECT(1);
    return out;
}


/*
 * Draw one CPS sample.
 * Returns number of selected indices written to sample_idx.
 */
static inline int cps_sample(const double *w, const double *f,
                              int N, int n, int *sample_idx) {
    int remaining = n;
    int count = 0;

    for (int k = 0; k < N && remaining > 0; k++) {
        int units_left = N - k;

        /* As many units left as selections: all are selected */
        if (units_left == remaining) {
            for (int kk = k; kk < N; kk++) {
                sample_idx[count++] = kk;
            }
            remaining = 0;
            break;
        }

        double q = cps_compute_q(w, f, N, n, k, remaining - 1);

        /* Clamp tiny numerical deviations */
        if (!R_FINITE(q)) {
            q = 0.0;
        } else if (q < 0.0) {
            q = 0.0;
        } else if (q > 1.0) {
            q = 1.0;
        }

        if (unif_rand() < q) {
            sample_idx[count++] = k;
            remaining--;
        }
    }

    return count;
}

#endif /* CPS_CORE_H */
