/*
 * Joint Inclusion Probabilities
 *
 * - C_cps_jip: Exact CPS joint probabilities (Aires' formula)
 * - C_sampford_jip: Exact Sampford joint probabilities
 * - C_up_systematic_jip: Exact systematic sampling joint probabilities
 * - C_wr_systematic_jeh: Exact joint expected hits of systematic_mr
 * - C_high_entropy_jip: High entropy approximation (equation 18, Brewer & Donadio 2003)
 */

#include "cps_core.h"
#include "systematic_core.h"
#include <float.h>
#include <R_ext/Utils.h>

/*
 * Group boundaries for weights sorted ascending: a new group starts
 * whenever the gap to the previous weight exceeds a few ulps of it.
 * Units with equal calibrated weights are exchangeable, so every pair
 * drawn from a fixed pair of groups shares one joint probability. The
 * gap is relative: an absolute floor of 64 ulps of 1 put every unit with
 * odds below 1.4e-14 in one group, so the pairs of units at 1e-30 and
 * 1e-24 shared the value of their smallest pair, 1000 times too small.
 *
 * Fills gstart[0..G] (G+1 entries, gstart[G] = len) and returns G.
 */
static int cps_weight_groups(const double *w_sorted, int len, int *gstart) {
    const double tie = 64.0 * DBL_EPSILON;
    int G = 1;
    gstart[0] = 0;
    for (int t = 1; t < len; t++) {
        if (w_sorted[t] - w_sorted[t - 1] > tie * w_sorted[t]) {
            gstart[G++] = t;
        }
    }
    gstart[G] = len;
    return G;
}

/*
 * Transform a working-design pair probability back to the original
 * design and clamp it into its Frechet bounds. When the calibration ran
 * on the complement design (n > N - n), v is the probability that both
 * units are excluded, and pi_ij = pik_i + pik_j - 1 + v.
 *
 * pik_i and pik_j are the marginals the calibrated odds realize (see
 * cps_realized()), not the targets. The identity above holds for those,
 * and the bounds are those of the diagonal the matrix carries.
 */
static double cps_pair_finalize(double v, double pik_i, double pik_j,
                                int use_complement) {
    double pi_ij = use_complement ? (pik_i + pik_j - 1.0 + v) : v;
    double lo = pik_i + pik_j - 1.0;
    if (lo < 0.0) lo = 0.0;
    if (pi_ij < lo) pi_ij = lo;
    if (pi_ij > pik_i) pi_ij = pik_i;
    if (pi_ij > pik_j) pi_ij = pik_j;
    return pi_ij;
}

/*
 * Aires' identity for one pair, with the marginals implied by the odds.
 * The operands are put in one order, the smaller odds first, so a pair
 * gets the same value wherever it is computed. Where the compiler fuses
 * a * b - c * d into a fused multiply-add (arm64, for one), swapping the
 * two units changes the rounding, and the full and sampled-only matrices
 * differed in the twelfth digit.
 */
static double cps_aires(const double *w, const double *marg, int i, int j) {
    if (w[j] < w[i] || (w[j] == w[i] && j < i)) {
        const int t = i;
        i = j;
        j = t;
    }
    return (w[j] * marg[i] - w[i] * marg[j]) / (w[j] - w[i]);
}

/* Odds w_lo <= w_hi closer than the relative gap. */
static int cps_odds_near(double w_lo, double w_hi, double gap) {
    return (w_hi - w_lo) <= gap * w_hi;
}

/* Add one unit with selection probability p to a Poisson-binomial table
 * of the counts 0..m, truncated at m. */
static void cps_pb_add(double *buf, int m, double p) {
    for (int z = m; z >= 1; z--) {
        buf[z] = (1.0 - p) * buf[z] + p * buf[z - 1];
    }
    buf[0] *= (1.0 - p);
}

/*
 * Working-design pi of the units at odds positions a < b, given
 * acc[z] = P(z of the units before a and between a and b) and the suffix
 * table f (stride m + 1) of the positions in odds order.
 */
static double cps_sweep_pair(const double *acc, const double *f, int m,
                             const double *ws, int a, int b, double f_n) {
    const double *suf = f + (size_t)(b + 1) * (m + 1);
    double v = 0.0;
    for (int z = 0; z <= m; z++) v += acc[z] * suf[m - z];
    const double pa = ws[a] / (1.0 + ws[a]);
    const double pb = ws[b] / (1.0 + ws[b]);
    return pa * pb * v / f_n;
}

/* Add one unit to a Poisson-binomial table of the counts 0..m, truncated
 * at m, with its selection probability p and its complement q given
 * separately: for a unit selected almost surely, 1 - p by subtraction
 * keeps no digits of q. */
static void cps_pb_add_pq(double *buf, int m, double p, double q) {
    for (int z = m; z >= 1; z--) {
        buf[z] = q * buf[z] + p * buf[z - 1];
    }
    buf[0] *= q;
}

/*
 * Pairs of the complement design that involve a unit with a small
 * original pik, recomputed in the original domain. cps_pair_finalize()
 * maps back through pi_ij = pik_i + pik_j - 1 + q_ij, which keeps no digits
 * of a pi_ij near 1e-14.
 *
 * Two small units: both in the original sample is both out of the
 * working sample, of size n, so with p = w / (1 + w), q = 1 / (1 + w),
 *
 *   pi_ij = q_i q_j P(n of U without i, j) / P(n of U).
 *
 * Every term is positive. U splits into the small units A = a_0..a_{k-1},
 * selected by the working design almost surely, and the others B. For
 * the pair a_s < a_r, U without both is A before s, A between s and r,
 * A after r, and B. A suffix table G_r(z) = P(z of B and A after r),
 * kept for z in [n - min(k, n), n], and a running table of A before s
 * and between s and r give P(n of U without i, j) as one sum of
 * min(k, n) + 1 products, as cps_working_pairs() does for close odds.
 * The cost is O(k n + kt k min(k, n)) for kt small target units, where
 * a table per pair cost O(k min(k, n)) each. Aires' identity
 * subtracted two terms near 1 for these pairs: 0 for a pair of units at
 * 1e-15, 3 digits at 1e-14 for units of different odds.
 *
 * A small unit with an ordinary one: the original design is CPS with odds
 * 1 / w and size N - n, so Aires' identity there reads
 *
 *   pi_ij = (w_i m_i - w_j m_j) / (w_i - w_j),
 *
 * with w the working odds and m the original marginals the odds imply,
 * m_i = P(i out of the working sample) from cps_compute_pik_excl(),
 * which sums without cancellation. One term dominates, so it keeps its
 * digits. A pair whose odds are closer than the relative gap of
 * cps_working_pairs() keeps its value from there. Both results are
 * clamped into the same Frechet bounds.
 */
static void cps_complement_small_pairs(const double *w, double *f, int N,
                                       int n, const double *pik_valid,
                                       const int *tgt, int nt,
                                       const int *row, int ld, double *out) {
    int any = 0;
    for (int t = 0; t < nt && !any; t++) any = pik_valid[tgt[t]] < CPS_SMALL;
    if (!any) return;

    double *pik_w = (double *) R_alloc(N, sizeof(double));
    double *m = (double *) R_alloc(N, sizeof(double));
    double *pro = (double *) R_alloc(3 * (size_t)n, sizeof(double));
    cps_compute_f(w, N, n, f);
    cps_compute_pik_excl(w, f, N, n, pik_w, m, pro);
    const double gap = cbrt(DBL_EPSILON);

    /* Small units A, in index order, and the target position of each */
    int *small = (int *) R_alloc(N, sizeof(int));
    int *tpos = (int *) R_alloc(N, sizeof(int));
    for (int u = 0; u < N; u++) tpos[u] = -1;
    for (int t = 0; t < nt; t++) tpos[tgt[t]] = t;
    int k = 0;
    for (int u = 0; u < N; u++) {
        if (pik_valid[u] < CPS_SMALL) small[k++] = u;
    }
    const int tmax = (k < n) ? k : n;
    const int W = tmax + 1;            /* window z = n - tmax .. n */

    /* cur = table of B, then of B and A after r, over z = 0..n. G[r]
     * keeps its window before a_r is added. */
    double *cur = (double *) R_alloc((size_t)n + 1, sizeof(double));
    memset(cur, 0, ((size_t)n + 1) * sizeof(double));
    cur[0] = 1.0;
    for (int u = 0; u < N; u++) {
        if (!(pik_valid[u] < CPS_SMALL)) {
            cps_pb_add_pq(cur, n, w[u] / (1.0 + w[u]), 1.0 / (1.0 + w[u]));
        }
    }
    double *G = (double *) R_alloc((size_t)k * W, sizeof(double));
    for (int r = k - 1; r >= 0; r--) {
        memcpy(G + (size_t)r * W, cur + (n - tmax), (size_t)W * sizeof(double));
        const int u = small[r];
        cps_pb_add_pq(cur, n, w[u] / (1.0 + w[u]), 1.0 / (1.0 + w[u]));
    }
    const double P_all = cur[n];       /* P(n of U) */

    /* Pairs of two small target units */
    double *pre = (double *) R_alloc((size_t)W, sizeof(double));
    double *acc = (double *) R_alloc((size_t)W, sizeof(double));
    memset(pre, 0, (size_t)W * sizeof(double));
    pre[0] = 1.0;
    for (int sidx = 0; sidx < k; sidx++) {
        const int i = small[sidx];
        if (tpos[i] >= 0) {
            R_CheckUserInterrupt();
            memcpy(acc, pre, (size_t)W * sizeof(double));
            for (int r = sidx + 1; r < k; r++) {
                const int j = small[r];
                if (tpos[j] >= 0) {
                    /* P(n of U without i, j): acc counts c units of A
                     * before r, G_r the rest, at z = n - c */
                    const double *g = G + (size_t)r * W;
                    double P_ij = 0.0;
                    for (int c = 0; c <= tmax; c++) {
                        P_ij += acc[c] * g[tmax - c];
                    }
                    /* the ratio first, so the product of two tiny q only
                     * underflows when the pair itself does */
                    double v = (1.0 / (1.0 + w[i])) * (P_ij / P_all) *
                               (1.0 / (1.0 + w[j]));
                    /* bounds of the realized marginals m, as the diagonal */
                    if (v > m[i]) v = m[i];
                    if (v > m[j]) v = m[j];
                    if (v < 0.0) v = 0.0;
                    const int ta = tpos[i], tb = tpos[j];
                    out[(size_t)row[tb] * ld + row[ta]] = v;
                    out[(size_t)row[ta] * ld + row[tb]] = v;
                }
                cps_pb_add_pq(acc, tmax, w[j] / (1.0 + w[j]),
                              1.0 / (1.0 + w[j]));
            }
        }
        cps_pb_add_pq(pre, tmax, w[i] / (1.0 + w[i]), 1.0 / (1.0 + w[i]));
    }

    /* Pairs of a small unit with an ordinary one */
    for (int a = 0; a < nt; a++) {
        const int i = tgt[a];
        if ((a & 63) == 0) R_CheckUserInterrupt();
        for (int b = 0; b < nt; b++) {
            const int j = tgt[b];
            if (b == a) continue;
            /* each pair once, from its small unit */
            if (!(pik_valid[i] < CPS_SMALL)) continue;
            if (pik_valid[j] < CPS_SMALL) continue;  /* done above */
            int lo = i, hi = j;
            if (w[hi] < w[lo] || (w[hi] == w[lo] && hi < lo)) {
                lo = j;
                hi = i;
            }
            if (cps_odds_near(w[lo], w[hi], gap)) continue;
            double v = (w[hi] * m[hi] - w[lo] * m[lo]) / (w[hi] - w[lo]);
            double bound_lo = m[i] + m[j] - 1.0;
            if (bound_lo < 0.0) bound_lo = 0.0;
            if (v < bound_lo) v = bound_lo;
            if (v > m[i]) v = m[i];
            if (v > m[j]) v = m[j];
            out[(size_t)row[b] * ld + row[a]] = v;
            out[(size_t)row[a] * ld + row[b]] = v;
        }
    }
}

/*
 * Exact joint probabilities of the working CPS design for a set of target
 * units, written to an ld x ld output through cps_pair_finalize().
 *
 * Pairs whose calibrated odds are well apart use Aires' identity
 *
 *   pi_ij = (w_j pi_i - w_i pi_j) / (w_j - w_i)
 *
 * with the marginals pi implied by the odds. The identity is exact for
 * those, not for the targets, which calibration only meets to its
 * tolerance, and the division by the gap amplified that residue. Its
 * rounding error grows like DBL_EPSILON over the relative gap, so pairs
 * closer than cbrt(DBL_EPSILON) take the subtraction-free form
 *
 *   pi_ij = p_i p_j P(n - 2 of U without i, j) / P(n of U),
 *
 * with p = w / (1 + w). With the units in odds order, U without i and j
 * splits into the units before i, those between i and j, and those after
 * j. A running prefix table covers the first, a suffix table the last,
 * and stepping from i to j adds the middle, so a pair costs O(n) after
 * an O(N n) pass, where a fresh recurrence per pair cost O(N n). Units
 * with tied odds are exchangeable, so one value covers every pair of two
 * tie groups.
 *
 * The numerator of the identity is
 *
 *   w_j pi_i - w_i pi_j = w_i w_j (w_j - w_i) e_{n-2}(U without i, j) / e_n,
 *
 * so it cancels by the absolute gap of the odds, not the relative one.
 * Two units of small pik have small odds and lose about DBL_EPSILON / pik
 * of their pair whatever the ratio of their odds: 2.4e-9 at 1e-6, all
 * digits at 1e-14, and a value 1e84 times too large at 1e-100. Pairs of
 * two units with a working pik below CPS_SMALL also take the second
 * form, as cps_complement_small_pairs() does in the original domain.
 * These units hold the smallest odds, a prefix of the odds order, so a
 * group h is near group g when their odds are close or both start in
 * that prefix, and both conditions fail from some h on.
 *
 * w and marg hold the N valid units in index order. f must hold
 * CPS_TABLE_SIZE(N, n) doubles and is overwritten. f_n = P(n of U).
 * Target t is valid unit tgt[t], written at output index row[t].
 */
static void cps_working_pairs(const double *w, double *f, int N, int n,
                              const double *marg, double f_n,
                              const int *tgt, int nt, const int *row,
                              int ld, double *out,
                              const double *pik_valid, int use_complement) {
    if (nt < 2) return;
    const double gap = cbrt(DBL_EPSILON);

#define CPS_WRITE_PAIR(ta, tb, v) do {                                    \
        const int va_ = tgt[ta], vb_ = tgt[tb];                           \
        const double pi_ = cps_pair_finalize((v), pik_valid[va_],         \
                                             pik_valid[vb_],              \
                                             use_complement);             \
        out[(size_t)row[tb] * ld + row[ta]] = pi_;                        \
        out[(size_t)row[ta] * ld + row[tb]] = pi_;                        \
    } while (0)


    /* Population in odds order, its tie groups, and target positions */
    double *ws = (double *) R_alloc(N, sizeof(double));
    int *ord = (int *) R_alloc(N, sizeof(int));
    memcpy(ws, w, (size_t)N * sizeof(double));
    for (int k = 0; k < N; k++) ord[k] = k;
    rsort_with_index(ws, ord, N);
    int *pos = (int *) R_alloc(N, sizeof(int));
    for (int k = 0; k < N; k++) pos[ord[k]] = k;

    double *tp = (double *) R_alloc(nt, sizeof(double));
    int *tpo = (int *) R_alloc(nt, sizeof(int));
    for (int t = 0; t < nt; t++) {
        tp[t] = (double) pos[tgt[t]];
        tpo[t] = t;
    }
    rsort_with_index(tp, tpo, nt);

    /* Positions 0..ksmall-1 of the odds order: as many units as have a
     * working pik below CPS_SMALL */
    int ksmall = 0;
    for (int k = 0; k < N; k++) {
        const double pw = use_complement ? 1.0 - pik_valid[k] : pik_valid[k];
        if (pw < CPS_SMALL) ksmall++;
    }

    int any_near = 0;
    if (n >= 2) {
        /* targets are in odds order, so two in the prefix are its first two */
        any_near = nt >= 2 && (int) tp[1] < ksmall;
        for (int t = 1; t < nt && !any_near; t++) {
            any_near = cps_odds_near(w[tgt[tpo[t - 1]]], w[tgt[tpo[t]]], gap);
        }
    }

    if (!any_near) {
        for (int a = 0; a < nt; a++) {
            R_CheckUserInterrupt();
            for (int b = a + 1; b < nt; b++) {
                /* No two units are drawn together when n < 2. */
                const double v =
                    (n < 2) ? 0.0 : cps_aires(w, marg, tgt[a], tgt[b]);
                CPS_WRITE_PAIR(a, b, v);
            }
        }
        return;
    }

    int *gstart = (int *) R_alloc(N + 1, sizeof(int));
    const int G = cps_weight_groups(ws, N, gstart);
    int *grp = (int *) R_alloc(N, sizeof(int));
    for (int g = 0; g < G; g++) {
        for (int k = gstart[g]; k < gstart[g + 1]; k++) grp[k] = g;
    }

    /* Suffix table in odds order: f[k * S + z] = P(z of positions k..N-1) */
    const int m = n - 2;
    const int S = m + 1;
    cps_compute_f(ws, N, m, f);

    double *pre = (double *) R_alloc(S, sizeof(double));
    double *acc = (double *) R_alloc(S, sizeof(double));
    double *val = (double *) R_alloc(G, sizeof(double));
    memset(pre, 0, (size_t)S * sizeof(double));
    memset(val, 0, (size_t)G * sizeof(double));
    pre[0] = 1.0;

    int tcur = 0;
    for (int g = 0; g < G; g++) {
        R_CheckUserInterrupt();
        const int gs = gstart[g], ge = gstart[g + 1];
        const int t0 = tcur;
        while (tcur < nt && (int) tp[tcur] < ge) tcur++;
        const int t1 = tcur;

        if (t1 > t0) {
            /* One value per near group pair (g, h) */
            int hmax = g;
            memcpy(acc, pre, (size_t)S * sizeof(double));
            if (ge - gs >= 2) {
                val[0] = cps_sweep_pair(acc, f, m, ws, gs, gs + 1, f_n);
            }
            int cur = gs + 1;
            for (int h = g + 1;
                 h < G && (cps_odds_near(ws[gs], ws[gstart[h]], gap) ||
                           gstart[h] < ksmall);
                 h++) {
                const int hs = gstart[h];
                while (cur < hs) {
                    cps_pb_add(acc, m, ws[cur] / (1.0 + ws[cur]));
                    cur++;
                }
                val[h - g] = cps_sweep_pair(acc, f, m, ws, gs, hs, f_n);
                hmax = h;
            }

            for (int a = t0; a < t1; a++) {
                const int ta = tpo[a];
                for (int b = a + 1; b < nt; b++) {
                    const int tb = tpo[b];
                    const int hb = grp[pos[tgt[tb]]];
                    const double v = (hb <= hmax)
                        ? val[hb - g]
                        : cps_aires(w, marg, tgt[ta], tgt[tb]);
                    CPS_WRITE_PAIR(ta, tb, v);
                }
            }
        }

        for (int k = gs; k < ge; k++) {
            cps_pb_add(pre, m, ws[k] / (1.0 + ws[k]));
        }
    }

#undef CPS_WRITE_PAIR
}

/*
 * First-order inclusion probabilities of the original design that the
 * calibrated odds realize, for the N valid units. The calibration meets
 * the targets to its tolerance (1e-9, relative near 0 and 1) or reports
 * how far it stopped, and the pairs are those of the calibrated law, so
 * the matrix carries these marginals on its diagonal: its rows then sum
 * to n times the diagonal (the pairs to n - 1 times), and the covariance
 * built from it to 0.
 * With the targets on the diagonal the rows missed by the calibration
 * error, 5e-8 on a frame where the calibration warns.
 *
 * In the complement design a unit is in the sample when the working
 * design leaves it out, and that probability comes from
 * cps_compute_pik_excl() as a sum of positive terms, so a tiny pik
 * keeps its digits. f must be the table of w.
 */
static void cps_realized(const double *w, const double *f, int N,
                         int n_work, int use_complement, double *real) {
    double *inc = (double *) R_alloc(N, sizeof(double));
    double *exc = (double *) R_alloc(N, sizeof(double));
    double *pro = (double *) R_alloc(3 * (size_t)n_work, sizeof(double));
    cps_compute_pik_excl(w, f, N, n_work, inc, exc, pro);
    for (int i = 0; i < N; i++) real[i] = use_complement ? exc[i] : inc[i];
}

/*
 * Realized marginals of the designs that need no calibration, over the
 * N_full units (0 for a pik of 0, 1 for a pik of 1). Returns 1 with
 * real_pop and *pair set (the probability of every pair of two valid
 * units), or 0 when the design is calibrated.
 *
 *   no draw among the valid units      0, pairs 0
 *   every valid unit drawn             1, pairs 1
 *   one draw                           pik / sum(pik), pairs 0
 *
 * The last is the law of the one-draw path of cps_calibrate(), which
 * takes odds proportional to the targets.
 */
static int cps_trivial_realized(const double *pik_full, int N_full,
                                double *real_pop, double *pair) {
    int N_valid = 0;
    double s = 0.0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) {
            N_valid++;
            s += pik_full[k];
        }
    }
    const int n_valid = (int)(s + 0.5);
    if (!(n_valid == 0 || n_valid == N_valid || n_valid == 1)) return 0;
    *pair = (n_valid == N_valid && n_valid > 0) ? 1.0 : 0.0;
    for (int k = 0; k < N_full; k++) {
        const double p = pik_full[k];
        if (p >= 1.0) real_pop[k] = 1.0;
        else if (!(p > 0.0)) real_pop[k] = 0.0;
        else if (n_valid == N_valid) real_pop[k] = 1.0;
        else if (n_valid == 0) real_pop[k] = 0.0;
        else real_pop[k] = p / s;
    }
    return 1;
}

/*
 * Write the realized marginals into an n_out x n_out joint matrix whose
 * pairs of valid units are set: the diagonal, and the pairs of a certain
 * unit, which are the other unit's marginal. idx holds 1-based
 * population indices, or is NULL for the full matrix. With trivial set,
 * the pairs of two valid units take the value pair.
 */
static void cps_write_realized(double *out, int n_out, const int *idx,
                               const double *pik_full,
                               const double *real_pop, int trivial,
                               double pair) {
    for (int a = 0; a < n_out; a++) {
        const int ka = idx ? idx[a] - 1 : a;
        const int cert_a = pik_full[ka] >= 1.0;
        const int valid_a = pik_full[ka] > 0.0 && !cert_a;
        out[(size_t)a * n_out + a] = real_pop[ka];
        for (int b = 0; b < a; b++) {
            const int kb = idx ? idx[b] - 1 : b;
            const int cert_b = pik_full[kb] >= 1.0;
            const int valid_b = pik_full[kb] > 0.0 && !cert_b;
            double v;
            if (cert_a) v = real_pop[kb];
            else if (cert_b) v = real_pop[ka];
            else if (trivial && valid_a && valid_b) v = pair;
            else continue;
            out[(size_t)a * n_out + b] = v;
            out[(size_t)b * n_out + a] = v;
        }
    }
}

static SEXP cps_jip_full(SEXP pik_sexp, double *real_pop) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik_full = REAL(pik_sexp);

    double n_sum = 0.0;
    for (int k = 0; k < N_full; k++) {
        n_sum += pik_full[k];
    }
    const int n = (int)(n_sum + 0.5);

    SEXP result = PROTECT(allocMatrix(REALSXP, N_full, N_full));
    double *pikl = REAL(result);
    memset(pikl, 0, (size_t)N_full * N_full * sizeof(double));

    for (int k = 0; k < N_full; k++) {
        pikl[(size_t)k * N_full + k] = pik_full[k];
    }

    if (n < 2) {
        UNPROTECT(1);
        return result;
    }

    /* Certainty units: pi_kj = pik_j for every j */
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] >= 1.0) {
            for (int l = 0; l < N_full; l++) {
                pikl[(size_t)k * N_full + l] = pik_full[l];
                pikl[(size_t)l * N_full + k] = pik_full[l];
            }
            pikl[(size_t)k * N_full + k] = pik_full[k];
        }
    }

    int N_valid = 0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) {
            N_valid++;
        }
    }

    if (N_valid < 2) {
        UNPROTECT(1);
        return result;
    }

    int *valid_idx = (int *) R_alloc(N_valid, sizeof(int));
    double *pik_valid = (double *) R_alloc(N_valid, sizeof(double));

    int j = 0;
    double n_valid_sum = 0.0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) {
            valid_idx[j] = k;
            pik_valid[j] = pik_full[k];
            n_valid_sum += pik_full[k];
            j++;
        }
    }
    const int n_valid = (int)(n_valid_sum + 0.5);

    if (n_valid < 2) {
        UNPROTECT(1);
        return result;
    }

    /* Work in the smaller of the design and its complement, which bounds
     * the table at O(N * min(n, N - n)) */
    const int use_complement = (n_valid > N_valid - n_valid);
    const int n_work = use_complement ? (N_valid - n_valid) : n_valid;

    /* The active units sum to their count within the input tolerance, so
     * the complement design is empty and there is nothing to calibrate. */
    if (n_work == 0) {
        for (int i = 0; i < N_valid; i++) {
            for (int jj = i + 1; jj < N_valid; jj++) {
                const double pi_ij = cps_pair_finalize(
                    0.0, pik_valid[i], pik_valid[jj], use_complement);
                int k = valid_idx[i];
                int l = valid_idx[jj];
                pikl[(size_t)l * N_full + k] = pi_ij;
                pikl[(size_t)k * N_full + l] = pi_ij;
            }
        }
        UNPROTECT(1);
        return result;
    }

    double *pik_work = (double *) R_alloc(N_valid, sizeof(double));
    for (int i = 0; i < N_valid; i++) {
        pik_work[i] = use_complement ? (1.0 - pik_valid[i]) : pik_valid[i];
    }

    double *w = (double *) R_alloc(N_valid, sizeof(double));
    double *f = (double *) R_alloc(CPS_TABLE_SIZE(N_valid, n_work),
                                   sizeof(double));
    cps_cal_diag cal;
    cps_calibrate(pik_work, use_complement ? pik_valid : NULL, N_valid,
                  n_work, w, f, 1e-9, 500, &cal);
    if (!cal.converged) {
        /* R warns from it (.cps_check_calibration()) */
        SEXP dg = PROTECT(cps_diag_sexp(&cal, 1e-9, pik_valid, N_valid,
                                        valid_idx));
        setAttrib(result, install("cps_calibration"), dg);
        UNPROTECT(1);
        if (cal.degenerate >= 0) {
            /* No table: R refuses the design, the matrix is not read */
            UNPROTECT(1);
            return result;
        }
    }

    /* The table and the marginals the calibrated odds imply, which
     * Aires' identity needs (see cps_working_pairs). */
    cps_compute_f(w, N_valid, n_work, f);
    const double f_n = f[n_work]; /* row 0, column n_work */
    double *marg = (double *) R_alloc(N_valid, sizeof(double));
    double *pro = (double *) R_alloc(2 * (size_t)n_work, sizeof(double));
    cps_compute_pik(w, f, N_valid, n_work, marg, pro);
    double *real = (double *) R_alloc(N_valid, sizeof(double));
    cps_realized(w, f, N_valid, n_work, use_complement, real);

    /* Exactly tied odds: CPS reduces to SRS on the valid units */
    double w_min = w[0], w_max = w[0];
    for (int i = 1; i < N_valid; i++) {
        if (w[i] < w_min) w_min = w[i];
        if (w[i] > w_max) w_max = w[i];
    }
    int all_equal = (w_max - w_min) <= 64.0 * DBL_EPSILON * fmax(1.0, w_max);
    if (all_equal) {
        for (int i = 0; i < N_valid; i++) {
            real[i] = (double)n_valid / (double)N_valid;
        }
    }
    for (int i = 0; i < N_valid; i++) real_pop[valid_idx[i]] = real[i];

    if (all_equal) {
        double pi_ij = (double)n_valid * (n_valid - 1) /
                       ((double)N_valid * (N_valid - 1));
        for (int i = 0; i < N_valid; i++) {
            for (int jj = i + 1; jj < N_valid; jj++) {
                int k = valid_idx[i];
                int l = valid_idx[jj];
                pikl[(size_t)l * N_full + k] = pi_ij;
                pikl[(size_t)k * N_full + l] = pi_ij;
            }
        }
        UNPROTECT(1);
        return result;
    }

    int *tgt = (int *) R_alloc(N_valid, sizeof(int));
    for (int i = 0; i < N_valid; i++) tgt[i] = i;
    cps_working_pairs(w, f, N_valid, n_work, marg, f_n, tgt, N_valid,
                      valid_idx, N_full, pikl, real, use_complement);
    if (use_complement) {
        cps_complement_small_pairs(w, f, N_valid, n_work, pik_valid, tgt,
                                   N_valid, valid_idx, N_full, pikl);
    }

    UNPROTECT(1);
    return result;
}

/*
 * CPS JIP submatrix for sampled units only.
 * idx_sexp: 1-based integer vector of sampled population indices.
 * Returns n_s x n_s matrix instead of N x N.
 *
 * Calibration (the dominant cost) still runs on the full valid
 * population, but pair values are only computed for sampled units,
 * using the same group-block structure as the full matrix.
 */
static SEXP cps_jip_sub(SEXP pik_sexp, SEXP idx_sexp, double *real_pop) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik_full = REAL(pik_sexp);
    const int n_s = LENGTH(idx_sexp);
    const int *idx_r = INTEGER(idx_sexp); /* 1-based R indices */

    double n_sum = 0.0;
    for (int k = 0; k < N_full; k++) {
        n_sum += pik_full[k];
    }
    const int n = (int)(n_sum + 0.5);

    /* Allocate n_s x n_s output */
    SEXP result = PROTECT(allocMatrix(REALSXP, n_s, n_s));
    double *pikl = REAL(result);
    memset(pikl, 0, (size_t)n_s * n_s * sizeof(double));

    for (int i = 0; i < n_s; i++) {
        pikl[(size_t)i * n_s + i] = pik_full[idx_r[i] - 1];
    }

    if (n < 2) {
        UNPROTECT(1);
        return result;
    }

    int N_valid = 0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) {
            N_valid++;
        }
    }

    /* Handle certainty units in the output:
     * certainty-any pair => pi_ij = pik[other] */
    for (int i = 0; i < n_s; i++) {
        int ki = idx_r[i] - 1;
        if (pik_full[ki] >= 1.0) {
            for (int j = 0; j < n_s; j++) {
                int kj = idx_r[j] - 1;
                pikl[(size_t)j * n_s + i] = pik_full[kj];
                pikl[(size_t)i * n_s + j] = pik_full[kj];
            }
            pikl[(size_t)i * n_s + i] = pik_full[ki];
        }
    }

    if (N_valid < 2) {
        UNPROTECT(1);
        return result;
    }

    /* Build valid arrays and reverse lookup */
    double *pik_valid = (double *) R_alloc(N_valid, sizeof(double));
    int *pop_to_valid = (int *) R_alloc(N_full, sizeof(int));
    for (int k = 0; k < N_full; k++) pop_to_valid[k] = -1;

    int vi = 0;
    double n_valid_sum = 0.0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) {
            pik_valid[vi] = pik_full[k];
            pop_to_valid[k] = vi;
            n_valid_sum += pik_full[k];
            vi++;
        }
    }
    const int n_valid = (int)(n_valid_sum + 0.5);

    if (n_valid < 2) {
        UNPROTECT(1);
        return result;
    }

    /* Work in the smaller of the design and its complement (see
     * C_cps_jip). */
    const int use_complement = (n_valid > N_valid - n_valid);
    const int n_work = use_complement ? (N_valid - n_valid) : n_valid;

    /* Empty complement design (see C_cps_jip). */
    if (n_work == 0) {
        for (int i = 0; i < n_s; i++) {
            const int vi_i = pop_to_valid[idx_r[i] - 1];
            if (vi_i < 0) continue;
            for (int j = i + 1; j < n_s; j++) {
                const int vi_j = pop_to_valid[idx_r[j] - 1];
                if (vi_j < 0) continue;
                const double pi_ij = cps_pair_finalize(
                    0.0, pik_valid[vi_i], pik_valid[vi_j], use_complement);
                pikl[(size_t)j * n_s + i] = pi_ij;
                pikl[(size_t)i * n_s + j] = pi_ij;
            }
        }
        UNPROTECT(1);
        return result;
    }

    double *pik_work = (double *) R_alloc(N_valid, sizeof(double));
    for (int i = 0; i < N_valid; i++) {
        pik_work[i] = use_complement ? (1.0 - pik_valid[i]) : pik_valid[i];
    }

    double *w = (double *) R_alloc(N_valid, sizeof(double));
    double *f = (double *) R_alloc(CPS_TABLE_SIZE(N_valid, n_work),
                                   sizeof(double));
    cps_cal_diag cal;
    cps_calibrate(pik_work, use_complement ? pik_valid : NULL, N_valid,
                  n_work, w, f, 1e-9, 500, &cal);
    if (!cal.converged) {
        /* Map the valid units back to the population for the diagnostic */
        int *valid_to_pop = (int *) R_alloc(N_valid, sizeof(int));
        for (int k = 0; k < N_full; k++) {
            if (pop_to_valid[k] >= 0) valid_to_pop[pop_to_valid[k]] = k;
        }
        SEXP dg = PROTECT(cps_diag_sexp(&cal, 1e-9, pik_valid, N_valid,
                                        valid_to_pop));
        setAttrib(result, install("cps_calibration"), dg);
        UNPROTECT(1);
        if (cal.degenerate >= 0) {
            /* No table: R refuses the design, the matrix is not read */
            UNPROTECT(1);
            return result;
        }
    }

    /* The table and the marginals the calibrated odds imply (see
     * cps_working_pairs). */
    cps_compute_f(w, N_valid, n_work, f);
    const double f_n = f[n_work]; /* row 0, column n_work */
    double *marg = (double *) R_alloc(N_valid, sizeof(double));
    double *pro = (double *) R_alloc(2 * (size_t)n_work, sizeof(double));
    cps_compute_pik(w, f, N_valid, n_work, marg, pro);
    double *real = (double *) R_alloc(N_valid, sizeof(double));
    cps_realized(w, f, N_valid, n_work, use_complement, real);
    {
        /* Tied odds are SRS on the valid units (tested again below) */
        double lo_w = w[0], hi_w = w[0];
        for (int i = 1; i < N_valid; i++) {
            if (w[i] < lo_w) lo_w = w[i];
            if (w[i] > hi_w) hi_w = w[i];
        }
        if ((hi_w - lo_w) <= 64.0 * DBL_EPSILON * fmax(1.0, hi_w)) {
            for (int i = 0; i < N_valid; i++) {
                real[i] = (double)n_valid / (double)N_valid;
            }
        }
        for (int k = 0; k < N_full; k++) {
            if (pop_to_valid[k] >= 0) real_pop[k] = real[pop_to_valid[k]];
        }
    }

    /* Identify target units: sampled AND valid */
    int n_target = 0;
    for (int i = 0; i < n_s; i++) {
        if (pop_to_valid[idx_r[i] - 1] >= 0) n_target++;
    }

    if (n_target < 2) {
        UNPROTECT(1);
        return result;
    }

    int *tgt_out = (int *) R_alloc(n_target, sizeof(int));
    int *tgt_vi = (int *) R_alloc(n_target, sizeof(int));

    int ti = 0;
    for (int i = 0; i < n_s; i++) {
        int v = pop_to_valid[idx_r[i] - 1];
        if (v >= 0) {
            tgt_out[ti] = i;
            tgt_vi[ti] = v;
            ti++;
        }
    }

    /* Exactly tied odds: CPS reduces to SRS on the valid units */
    double w_min = w[0], w_max = w[0];
    for (int i = 1; i < N_valid; i++) {
        if (w[i] < w_min) w_min = w[i];
        if (w[i] > w_max) w_max = w[i];
    }
    int all_equal = (w_max - w_min) <= 64.0 * DBL_EPSILON * fmax(1.0, w_max);

    if (all_equal) {
        double pi_ij = (double)n_valid * (n_valid - 1) /
                       ((double)N_valid * (N_valid - 1));
        for (int i = 0; i < n_target; i++) {
            for (int jj = i + 1; jj < n_target; jj++) {
                int si = tgt_out[i];
                int sj = tgt_out[jj];
                pikl[(size_t)sj * n_s + si] = pi_ij;
                pikl[(size_t)si * n_s + sj] = pi_ij;
            }
        }
        UNPROTECT(1);
        return result;
    }

    /* Odds come from the full-population calibration, and the exact
     * near-pair form also runs over the full valid population. */
    cps_working_pairs(w, f, N_valid, n_work, marg, f_n, tgt_vi, n_target,
                      tgt_out, n_s, pikl, real, use_complement);
    if (use_complement) {
        cps_complement_small_pairs(w, f, N_valid, n_work, pik_valid, tgt_vi,
                                   n_target, tgt_out, n_s, pikl);
    }

    UNPROTECT(1);
    return result;
}

/* A pair value clamped into the Frechet bounds of its marginals. */
/*
 * The two entry points run the pair computation, then write the
 * realized marginals. A design refused for its odds (attribute
 * "cps_calibration" with a degenerate unit) is returned as it is.
 */
static SEXP cps_jip_entry(SEXP pik_sexp, SEXP idx_sexp) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik_full = REAL(pik_sexp);
    double *real_pop = (double *) R_alloc(N_full > 0 ? N_full : 1,
                                          sizeof(double));
    for (int k = 0; k < N_full; k++) {
        const double p = pik_full[k];
        real_pop[k] = p >= 1.0 ? 1.0 : (p > 0.0 ? NAN : 0.0);
    }
    const int sub = !isNull(idx_sexp);
    SEXP result = PROTECT(sub ? cps_jip_sub(pik_sexp, idx_sexp, real_pop)
                              : cps_jip_full(pik_sexp, real_pop));
    double pair = 0.0;
    int trivial = cps_trivial_realized(pik_full, N_full, real_pop, &pair);
    int known = 1;
    for (int k = 0; k < N_full; k++) {
        if (ISNAN(real_pop[k])) known = 0;
    }
    if (known) {
        cps_write_realized(REAL(result), sub ? LENGTH(idx_sexp) : N_full,
                           sub ? INTEGER(idx_sexp) : NULL, pik_full,
                           real_pop, trivial, pair);
    }
    UNPROTECT(1);
    return result;
}

SEXP C_cps_jip(SEXP pik_sexp) {
    return cps_jip_entry(pik_sexp, R_NilValue);
}

SEXP C_cps_jip_sub(SEXP pik_sexp, SEXP idx_sexp) {
    return cps_jip_entry(pik_sexp, idx_sexp);
}

static double sampford_frechet(double value, double pi, double pj) {
    const double lo = fmax(0.0, pi + pj - 1.0);
    const double hi = fmin(pi, pj);
    return fmin(fmax(value, lo), hi);
}

/* Snap a pair value that rounding left just outside its valid bounds. */
static double sampford_clamp_pair(double value, double pi, double pj) {
    const double lo = fmax(0.0, pi + pj - 1.0);
    const double hi = fmin(pi, pj);
    if (value < lo && value > lo - 2e-12) return lo;
    if (value > hi && value < hi + 2e-12) return hi;
    return value;
}

/*
 * Exact Sampford joint probability for one pair, computed with an
 * elementary-symmetric-polynomial recurrence excluding that pair.
 */
static double sampford_pair_direct(const double *p, const double *bnd,
                                   const long double *q,
                                   int N, int m, int ii, int jj,
                                   long double normalizer, int shift,
                                   const long double *ratio,
                                   long double *e, long double *g) {
    const int d = m - 2;
    memset(e, 0, (size_t)(d + 1) * sizeof(long double));
    memset(g, 0, (size_t)(d + 1) * sizeof(long double));
    e[0] = 1.0L;
    int seen = 0;
    for (int k = 0; k < N; k++) {
        if (k == ii || k == jj) continue;
        int top = seen + 1;
        if (top > d) top = d;
        for (int r = top; r >= 1; r--) {
            g[r] += q[k] * ratio[r] * (g[r - 1] + (long double)p[k] * e[r - 1]);
            e[r] += q[k] * ratio[r] * e[r - 1];
        }
        seen++;
    }
    const long double raw = q[ii] * q[jj] *
        (((long double)p[ii] + p[jj]) * e[d] + g[d]);
    return sampford_clamp_pair((double)ldexpl(raw / normalizer, shift),
                               bnd[ii], bnd[jj]);
}

/*
 * Coefficients of degree r are stored scaled, E_true[r] = E[r] * 2^ex[r],
 * with G[r] sharing ex[r], since G[r] / E[r] is at most m. The
 * coefficients of degree n of a balanced design grow like 2^(N / 2), so
 * unscaled they left the range of a 64-bit long double (arm64) near
 * N = 2000 and of an 80-bit one near N = 34000. ratio[r] = 2^(ex[r - 1] -
 * ex[r]) carries a degree r - 1 value into the units of degree r. Every
 * factor is a power of 2, so the scaled arithmetic rounds exactly as the
 * unscaled one wherever that stays in range, and those results are
 * unchanged.
 */
#define SAMPFORD_BIG 0x1p256L
#define SAMPFORD_SMALL 0x1p-256L

/* Rescale degree r into [1, 2) and update the two ratios it enters;
 * degrees above t are not reached yet. */
static void sampford_renorm(long double *E, long double *G, int *ex,
                            long double *ratio, int r, int t) {
    const int k = ilogbl(E[r]);
    E[r] = ldexpl(E[r], -k);
    G[r] = ldexpl(G[r], -k);
    ex[r] += k;
    ratio[r] = ldexpl(1.0L, ex[r - 1] - ex[r]);
    if (r < t) ratio[r + 1] = ldexpl(1.0L, ex[r] - ex[r + 1]);
}

/*
 * Build the polynomials E and G of all active units up to degree top, where
 * E[r] sums prod(q) and G[r] sums prod(q) * sum(1 - p) over subsets of
 * size r, in the scaled form above. The argument p of these routines holds
 * 1 - p. A sample s of size m has probability prod(q) (m - sum(p)) /
 * normalizer, and m - sum(p) is sum(1 - p) over its units, so every
 * weight is G at degree m: a sum of positive terms. Carrying sum(p) and
 * forming m E - G lost the samples whose units are not all near 1 when
 * m units are, and those units came out with probability exactly 1. ex and ratio have top + 1 entries. A degree
 * is rescaled after a unit when it leaves [2^-256, 2^256], so no
 * coefficient leaves the floating-point range. Returns 0 when one does
 * anyway (a non-finite input).
 */
static int sampford_build_poly(const double *p, const long double *q, int N,
                               int top, long double *E, long double *G,
                               int *ex, long double *ratio) {
    memset(E, 0, (size_t)(top + 1) * sizeof(long double));
    memset(G, 0, (size_t)(top + 1) * sizeof(long double));
    for (int r = 0; r <= top; r++) {
        ex[r] = 0;
        ratio[r] = 1.0L;
    }
    E[0] = 1.0L;
    for (int i = 0; i < N; i++) {
        const int t = (i + 1 < top) ? i + 1 : top;
        if (t == i + 1) {
            /* Degree t is reached for the first time, still 0: it starts
             * in the units of degree t - 1 */
            ex[t] = ex[t - 1];
            ratio[t] = 1.0L;
        }
        for (int r = t; r >= 1; r--) {
            G[r] += q[i] * ratio[r] * (G[r - 1] + (long double)p[i] * E[r - 1]);
            E[r] += q[i] * ratio[r] * E[r - 1];
        }
        for (int r = 1; r <= t; r++) {
            const long double a = fabsl(E[r]);
            if (a > SAMPFORD_BIG || (a > 0.0L && a < SAMPFORD_SMALL)) {
                sampford_renorm(E, G, ex, ratio, r, t);
            }
        }
    }
    for (int r = 0; r <= top; r++) {
        if (!isfinite(E[r]) || !isfinite(G[r])) return 0;
    }
    return 1;
}

/*
 * Remove the factor of one unit from (E, G), returning degrees 0..upto.
 * Deleting forward subtracts q * e[r - 1] from E[r], which cancels once that
 * term dominates E[r], so forward deletion stops there. The remaining degrees
 * come from degree top downward, where the same step does not cancel. A
 * negative top means the polynomials stop short of their full degree, and the
 * function then returns 0 if forward deletion could not reach upto.
 */
static int sampford_deflate(const long double *E, const long double *G,
                            int top, long double qk, long double pk,
                            const long double *ratio,
                            long double *e, long double *g, int upto) {
    e[0] = 1.0L;
    g[0] = 0.0L;
    int c = 0;
    while (c < upto) {
        const int r = c + 1;
        const long double sub = qk * ratio[r] * e[r - 1];
        if (sub > 0.5L * E[r]) break;
        e[r] = E[r] - sub;
        g[r] = G[r] - qk * ratio[r] * (g[r - 1] + pk * e[r - 1]);
        c = r;
    }
    if (c < upto) {
        if (top < 0) return 0;
        long double en = 0.0L, gn = 0.0L;
        for (int r = top; r >= c + 2; r--) {
            /* degree r - 1 from degree r, in the units of degree r - 1 */
            const long double qr = qk * ratio[r];
            const long double ep = (E[r] - en) / qr;
            const long double gp = (G[r] - gn) / qr - pk * ep;
            if (r - 1 <= upto) {
                e[r - 1] = ep;
                g[r - 1] = gp;
            }
            en = ep;
            gn = gp;
        }
    }
    return 1;
}

/*
 * Pair value from (E1, G1), the polynomials that already exclude unit ii.
 * top1 is their full degree, or negative when they stop short of it. Returns
 * NAN when the deletion could not finish or the value is outside its bounds,
 * and the caller then uses a slower route.
 */
static double sampford_pair_fast(const double *p, const double *bnd,
                                 const long double *q,
                                 const long double *E1, const long double *G1,
                                 int top1, int m, int ii, int jj,
                                 long double normalizer, int shift,
                                 const long double *ratio,
                                 long double *e, long double *g) {
    const int d = m - 2;
    if (!sampford_deflate(E1, G1, top1, q[jj], (long double)p[jj], ratio, e,
                          g, d)) {
        return NAN;
    }
    const long double raw = q[ii] * q[jj] *
        (((long double)p[ii] + p[jj]) * e[d] + g[d]);
    const double value = (double)ldexpl(raw / normalizer, shift);
    const double lo = fmax(0.0, bnd[ii] + bnd[jj] - 1.0);
    const double hi = fmin(bnd[ii], bnd[jj]);
    const double tol = 2e-10 * fmax(1.0, hi);
    if (!R_FINITE(value) || value < lo - tol || value > hi + tol) return NAN;
    return sampford_clamp_pair(value, bnd[ii], bnd[jj]);
}

/*
 * Polynomials of all active units but k, degrees 0..upto, by the
 * recurrence over the other units. O(N * upto); the fallback of
 * sampford_deflate().
 */
static void sampford_without_one(const double *p, const long double *q,
                                 int N, int k, int upto,
                                 const long double *ratio,
                                 long double *e, long double *g) {
    memset(e, 0, (size_t)(upto + 1) * sizeof(long double));
    memset(g, 0, (size_t)(upto + 1) * sizeof(long double));
    e[0] = 1.0L;
    int seen = 0;
    for (int i = 0; i < N; i++) {
        if (i == k) continue;
        int top = seen + 1;
        if (top > upto) top = upto;
        for (int r = top; r >= 1; r--) {
            g[r] += q[i] * ratio[r] * (g[r - 1] + (long double)p[i] * e[r - 1]);
            e[r] += q[i] * ratio[r] * e[r - 1];
        }
        seen++;
    }
}

/*
 * First-order probability that the working design of size m selects
 * unit k, from the polynomials (e, g) of the other units. The samples
 * that hold k weigh q_k ((1 - p_k) e[m - 1] + g[m - 1]) and those that
 * leave it out g[m], both sums of positive terms (pk holds 1 - p_k). The second is
 * returned through *out, the first as the value; the caller reads the
 * one its design needs (the complement design selects the units the
 * working design leaves out). Only the degree read must be set: m - 1
 * for the value, m for *out (pass NULL to skip it).
 *
 * When sum(p) is exactly m this is p_k, Sampford's result. The sum
 * tolerance leaves a residue, and the design realizes these values, not
 * p: they sum to m, and the pairs sum to (m - 1) times them.
 */
static double sampford_marginal(const long double *e, const long double *g,
                                long double qk, long double pk, int m,
                                long double normalizer, const int *ex,
                                double *out) {
    if (out) {
        *out = (double)(g[m] / normalizer);
        return NAN;
    }
    const long double raw = qk * (pk * e[m - 1] + g[m - 1]);
    return (double)ldexpl(raw / normalizer, ex[m - 1] - ex[m]);
}

/*
 * A pair of the complement design below this value is recomputed from
 * positive terms. The map pi_ij = pi_i + pi_j - 1 + q_ij carries an
 * absolute error of about 1e-16, so above the threshold it keeps 13
 * digits.
 */
#define SAMPFORD_RARE 1e-3

/*
 * Probability that the working design of size m leaves out both ii and
 * jj, which is the pair's joint inclusion probability in the complement
 * design. The samples that hold neither unit weigh g[m], with (e, g) the
 * polynomials of the other units, as in sampford_marginal(). (E2, G2) exclude ii up to degree m, with top2
 * their full degree or negative when they stop at m. The second unit is
 * removed by deletion when that is stable and by the recurrence over the
 * other units otherwise.
 */
static double sampford_pair_out(const double *p, const long double *q,
                                int N, int m, int ii, int jj,
                                const long double *E2, const long double *G2,
                                int top2, long double normalizer,
                                const long double *ratio,
                                long double *e, long double *g,
                                double approx) {
    if (sampford_deflate(E2, G2, top2, q[jj], (long double)p[jj], ratio, e,
                         g, m)) {
        const double value =
            (double)(g[m] / normalizer);
        /* The deletion subtracts; accept it when it agrees with the
         * complement value to that value's own accuracy */
        if (R_FINITE(value) && value >= 0.0 &&
            fabs(value - approx) <= 1e-13) {
            return value;
        }
    }
    memset(e, 0, (size_t)(m + 1) * sizeof(long double));
    memset(g, 0, (size_t)(m + 1) * sizeof(long double));
    e[0] = 1.0L;
    int seen = 0;
    for (int k = 0; k < N; k++) {
        if (k == ii || k == jj) continue;
        int top = seen + 1;
        if (top > m) top = m;
        for (int r = top; r >= 1; r--) {
            g[r] += q[k] * ratio[r] * (g[r - 1] + (long double)p[k] * e[r - 1]);
            e[r] += q[k] * ratio[r] * e[r - 1];
        }
        seen++;
    }
    const double value = (double)(g[m] / normalizer);
    return (R_FINITE(value) && value >= 0.0) ? value : approx;
}

/*
 * Pairs of active units for the full matrix or a requested submatrix.
 * idx is NULL for the full matrix and otherwise contains 1-based indices.
 * real_pop receives the first-order inclusion probabilities the design
 * realizes, over the N_full units; the caller writes them on the
 * diagonal and in the pairs of certain units (sampford_jip_impl()).
 */
static SEXP sampford_jip_core(SEXP pik_sexp, const int *idx, int n_out,
                              double *real_pop) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik = REAL(pik_sexp);
    if (idx == NULL) n_out = N_full;

    SEXP result = PROTECT(allocMatrix(REALSXP, n_out, n_out));
    double *pikl = REAL(result);
    memset(pikl, 0, (size_t)n_out * n_out * sizeof(double));

    int N = 0;
    double n_active_sum = 0.0;
    for (int k = 0; k < N_full; k++) {
        if (pik[k] > 0.0 && pik[k] < 1.0) {
            N++;
            n_active_sum += pik[k];
        }
    }
    const int n_active = (int) floor(n_active_sum + 0.5);

    int *pop_to_active = (int *) R_alloc(N_full, sizeof(int));
    for (int k = 0; k < N_full; k++) pop_to_active[k] = -1;
    double *p_orig = (double *) R_alloc((N > 0 ? N : 1), sizeof(double));
    int ai = 0;
    for (int k = 0; k < N_full; k++) {
        if (pik[k] > 0.0 && pik[k] < 1.0) {
            pop_to_active[k] = ai;
            p_orig[ai++] = pik[k];
        }
    }

    int *active_pop = (int *) R_alloc((N > 0 ? N : 1), sizeof(int));
    for (int k = 0; k < N_full; k++) {
        if (pop_to_active[k] >= 0) active_pop[pop_to_active[k]] = k;
    }

    if (N < 2 || n_active < 1) {
        /* No draw among the active units, or a single one that is drawn */
        for (int i = 0; i < N; i++) {
            real_pop[active_pop[i]] = n_active < 1 ? 0.0 : 1.0;
        }
        UNPROTECT(1);
        return result;
    }

    int use_complement = (n_active > N - n_active);
    if (use_complement) {
        for (int i = 0; i < N; i++) {
            if (!(1.0 - p_orig[i] < 1.0)) {
                use_complement = 0;
                break;
            }
        }
    }
    const int m = use_complement ? N - n_active : n_active;
    double *p = (double *) R_alloc(N, sizeof(double));
    for (int i = 0; i < N; i++) {
        p[i] = use_complement ? 1.0 - p_orig[i] : p_orig[i];
    }

    int all_equal = 1;
    const double eqtol = 32.0 * DBL_EPSILON * fmax(1.0, fabs(p[0]));
    for (int i = 1; i < N; i++) {
        if (fabs(p[i] - p[0]) > eqtol) {
            all_equal = 0;
            break;
        }
    }

    /* Equal probabilities are drawn as simple random sampling */
    if (all_equal) {
        const double v = (N > 1) ?
            (double)n_active * (n_active - 1) / ((double)N * (N - 1)) : 0.0;
        const double r_eq = (double)n_active / (double)N;
        for (int i = 0; i < N; i++) real_pop[active_pop[i]] = r_eq;
        for (int a = 0; a < n_out; a++) {
            const int ka = idx ? idx[a] - 1 : a;
            const int iact = pop_to_active[ka];
            if (iact < 0) continue;
            for (int b = 0; b < a; b++) {
                const int kb = idx ? idx[b] - 1 : b;
                const int jact = pop_to_active[kb];
                if (jact < 0) continue;
                pikl[(size_t)a * n_out + b] = v;
                pikl[(size_t)b * n_out + a] = v;
            }
        }
        UNPROTECT(1);
        return result;
    }

    if (m < 2) {
        /* m = 0: every active unit is drawn. m = 1: one unit, with
         * probability p / sum(p). */
        /* The sum of the others from the two sides, not s - p_i, which
         * cancels when unit i carries nearly all of s */
        double *suffix = (double *) R_alloc((size_t)N + 1, sizeof(double));
        suffix[N] = 0.0;
        for (int i = N - 1; i >= 0; i--) suffix[i] = suffix[i + 1] + p[i];
        const double s_work = suffix[0];
        double prefix = 0.0;
        for (int i = 0; i < N; i++) {
            double r;
            if (m == 0) r = 1.0;
            else if (use_complement) r = (prefix + suffix[i + 1]) / s_work;
            else r = p[i] / s_work;
            real_pop[active_pop[i]] = r;
            prefix += p[i];
        }
        for (int a = 0; a < n_out; a++) {
            const int ka = idx ? idx[a] - 1 : a;
            const int iact = pop_to_active[ka];
            if (iact < 0) continue;
            for (int b = 0; b < a; b++) {
                const int kb = idx ? idx[b] - 1 : b;
                const int jact = pop_to_active[kb];
                if (jact < 0) continue;
                const double ri = real_pop[active_pop[iact]];
                const double rj = real_pop[active_pop[jact]];
                double v = use_complement ? ri + rj - 1.0 : 0.0;
                v = sampford_frechet(v, ri, rj);
                if (use_complement && m == 1 && v < SAMPFORD_RARE) {
                    /* Both drawn: the unit left out is a third one. The
                     * sum of the others, not ri + rj - 1, which cancels */
                    double others = 0.0;
                    for (int k = 0; k < N; k++) {
                        if (k != iact && k != jact) others += p[k];
                    }
                    v = fmin(others / s_work, fmin(ri, rj));
                }
                pikl[(size_t)a * n_out + b] = v;
                pikl[(size_t)b * n_out + a] = v;
            }
        }
        UNPROTECT(1);
        return result;
    }

    /* Working odds p / (1 - p); in the complement 1 - p is the original
     * pik, taken as given */
    double *odds = (double *) R_alloc(N, sizeof(double));
    /* cw = 1 - p, the weight each unit adds to m - sum(p) of a sample */
    double *cw = (double *) R_alloc(N, sizeof(double));
    for (int i = 0; i < N; i++) {
        cw[i] = use_complement ? p_orig[i] : 1.0 - p[i];
        odds[i] = p[i] / cw[i];
    }
    /* Scale the odds to limit growth in the ESP recurrence. */
    double max_odds = 0.0;
    for (int i = 0; i < N; i++) {
        if (odds[i] > max_odds) max_odds = odds[i];
    }
    long double scaled_sum = 0.0L;
    for (int i = 0; i < N; i++) {
        scaled_sum += (long double)odds[i] / max_odds;
    }
    /* R_allocLD, not R_alloc: R_alloc only guarantees alignment for double,
       but long double requires 16-byte alignment on x86-64. */
    long double *q = R_allocLD((size_t) N);
    for (int i = 0; i < N; i++) {
        q[i] = ((long double)odds[i] / max_odds) *
               (long double)m / scaled_sum;
    }

    /* Degree m suffices while forward deletion is stable; degree N is
     * built once if a pair needs the backward path */
    const int d = m - 2;
    const int can_extend = (double)N <= 0.5 * (double)n_out * n_out * d;
    const size_t poly_len = (size_t)(can_extend ? N : m) + 1;
    long double *E = R_allocLD(poly_len);
    long double *G = R_allocLD(poly_len);
    int *ex = (int *) R_alloc(poly_len, sizeof(int));
    long double *ratio = R_allocLD(poly_len);
    if (!sampford_build_poly(cw, q, N, m, E, G, ex, ratio)) {
        UNPROTECT(1);
        error("Sampford joint probabilities exceed the floating-point range "
              "of this platform");
    }
    /* In the units of degree m; degree d is scaled back by 2^(ex[d] - ex[m]) */
    const long double normalizer = G[m];
    const int shift = ex[d] - ex[m];
    if (!(normalizer > 0.0L) || !isfinite(normalizer)) {
        UNPROTECT(1);
        error("Sampford joint-probability normalizer is non-finite");
    }

    int full = 0;
    long double *e = R_allocLD(poly_len);
    long double *g = R_allocLD(poly_len);
    long double *E1 = R_allocLD(poly_len);
    long double *G1 = R_allocLD(poly_len);
    /* Polynomials without the row's unit up to degree m, for the rare
     * pairs of the complement design */
    long double *E2 = use_complement ? R_allocLD(poly_len) : NULL;
    long double *G2 = use_complement ? R_allocLD(poly_len) : NULL;

    /* Marginals of the units wanted: working (bnd) and original (real_pop) */
    double *bnd = (double *) R_alloc(N, sizeof(double));
    unsigned char *have_m = (unsigned char *) R_alloc(N, sizeof(unsigned char));
    memset(have_m, 0, (size_t)N * sizeof(unsigned char));
    for (int i = 0; i < N; i++) bnd[i] = p[i];
    for (int a = 0; a < n_out; a++) {
        if ((a & 127) == 0) R_CheckUserInterrupt();
        const int ka = idx ? idx[a] - 1 : a;
        const int iact = pop_to_active[ka];
        if (iact < 0 || have_m[iact]) continue;
        double pw = NAN;
        const int by_out = p[iact] > 0.5;
        const int need = by_out ? m : m - 1;
        for (int attempt = 0; attempt < 3 && ISNAN(pw); attempt++) {
            if (attempt == 0) {
                if (!sampford_deflate(E, G, full ? N : -1, q[iact],
                                      (long double)cw[iact], ratio, E1, G1,
                                      need)) continue;
            } else if (attempt == 1) {
                if (full || !can_extend) continue;
                if (!sampford_build_poly(cw, q, N, N, E, G, ex, ratio)) {
                    UNPROTECT(1);
                    error("Sampford joint probabilities exceed the "
                          "floating-point range of this platform");
                }
                full = 1;
                sampford_deflate(E, G, N, q[iact], (long double)cw[iact],
                                 ratio, E1, G1, need);
            } else {
                sampford_without_one(cw, q, N, iact, need, ratio, E1, G1);
            }
            /* The smaller of the chances of being in and out of the
             * working sample is computed, the other is its complement */
            double w_in, w_out;
            if (by_out) {
                sampford_marginal(E1, G1, q[iact], (long double)cw[iact], m,
                                  normalizer, ex, &w_out);
                w_in = 1.0 - w_out;
            } else {
                w_in = sampford_marginal(E1, G1, q[iact],
                                         (long double)cw[iact], m,
                                         normalizer, ex, NULL);
                w_out = 1.0 - w_in;
            }
            if (R_FINITE(w_in) && fabs(w_in - p[iact]) <= 1e-8) {
                pw = fmin(fmax(w_in, 0.0), 1.0);
                real_pop[ka] = fmin(fmax(use_complement ? w_out : w_in, 0.0),
                                    1.0);
            }
        }
        if (ISNAN(pw)) {
            UNPROTECT(1);
            error("Sampford first-order probabilities could not be "
                  "computed for unit %d", ka + 1);
        }
        bnd[iact] = pw;
        have_m[iact] = 1;
    }

    for (int a = 0; a < n_out; a++) {
        if ((a & 127) == 0) R_CheckUserInterrupt();
        const int ka = idx ? idx[a] - 1 : a;
        const int iact = pop_to_active[ka];
        if (iact < 0) continue;
        int have1 = sampford_deflate(E, G, full ? N : -1, q[iact],
                                     (long double)cw[iact], ratio, E1, G1,
                                     full ? N - 1 : d);
        int have2 = 0, top2 = -1;
        for (int b = 0; b < a; b++) {
            const int kb = idx ? idx[b] - 1 : b;
            const int jact = pop_to_active[kb];
            if (jact < 0) continue;
            double work_v = have1 ?
                sampford_pair_fast(cw, bnd, q, E1, G1, full ? N - 1 : -1, m,
                                   iact, jact, normalizer, shift, ratio, e,
                                   g) : NAN;
            if (ISNAN(work_v) && !full && can_extend) {
                if (!sampford_build_poly(cw, q, N, N, E, G, ex, ratio)) {
                    UNPROTECT(1);
                    error("Sampford joint probabilities exceed the "
                          "floating-point range of this platform");
                }
                full = 1;
                have1 = sampford_deflate(E, G, N, q[iact],
                                         (long double)cw[iact], ratio, E1, G1,
                                         N - 1);
                work_v = sampford_pair_fast(cw, bnd, q, E1, G1, N - 1, m,
                                            iact, jact, normalizer, shift,
                                            ratio, e, g);
            }
            if (ISNAN(work_v)) {
                work_v = sampford_pair_direct(cw, bnd, q, N, m, iact, jact,
                                              normalizer, shift, ratio, e, g);
            }
            double v = work_v;
            const double ri = real_pop[ka], rj = real_pop[kb];
            if (use_complement) {
                v = ri + rj - 1.0 + work_v;
            }
            const double lo = fmax(0.0, ri + rj - 1.0);
            const double hi = fmin(ri, rj);
            if (v < lo && v > lo - 2e-10) v = lo;
            if (v > hi && v < hi + 2e-10) v = hi;
            if (use_complement && v < SAMPFORD_RARE) {
                if (!have2) {
                    if (sampford_deflate(E, G, full ? N : -1, q[iact],
                                         (long double)cw[iact], ratio, E2, G2,
                                         full ? N - 1 : m)) {
                        top2 = full ? N - 1 : -1;
                    } else {
                        sampford_without_one(cw, q, N, iact, m, ratio, E2, G2);
                        top2 = -1;
                    }
                    have2 = 1;
                }
                /* No lower Frechet bound here: ri + rj - 1 cancels as
                 * the map does and would raise the pair */
                v = fmin(sampford_pair_out(cw, q, N, m, iact, jact, E2, G2,
                                           top2, normalizer, ratio, e, g, v),
                         hi);
            }
            pikl[(size_t)a * n_out + b] = v;
            pikl[(size_t)b * n_out + a] = v;
        }
    }

    UNPROTECT(1);
    return result;
}

/*
 * Common implementation for the full matrix and a requested submatrix:
 * the pairs of active units from sampford_jip_core(), then the realized
 * marginals on the diagonal and in the pairs of a certain unit, which
 * are the other unit's marginal. A unit with a pik of 0 has zero pairs.
 */
static SEXP sampford_jip_impl(SEXP pik_sexp, const int *idx, int n_out) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik = REAL(pik_sexp);
    if (idx == NULL) n_out = N_full;
    double *real_pop = (double *) R_alloc(N_full > 0 ? N_full : 1,
                                          sizeof(double));
    for (int k = 0; k < N_full; k++) {
        real_pop[k] = pik[k] >= 1.0 ? 1.0 : (pik[k] > 0.0 ? pik[k] : 0.0);
    }
    SEXP result = PROTECT(sampford_jip_core(pik_sexp, idx, n_out, real_pop));
    double *pikl = REAL(result);
    for (int a = 0; a < n_out; a++) {
        const int ka = idx ? idx[a] - 1 : a;
        pikl[(size_t)a * n_out + a] = real_pop[ka];
        for (int b = 0; b < a; b++) {
            const int kb = idx ? idx[b] - 1 : b;
            double v;
            if (pik[ka] <= 0.0 || pik[kb] <= 0.0) v = 0.0;
            else if (pik[ka] >= 1.0) v = real_pop[kb];
            else if (pik[kb] >= 1.0) v = real_pop[ka];
            else continue;
            pikl[(size_t)a * n_out + b] = v;
            pikl[(size_t)b * n_out + a] = v;
        }
    }
    UNPROTECT(1);
    return result;
}

SEXP C_sampford_jip(SEXP pik_sexp) {
    return sampford_jip_impl(pik_sexp, NULL, LENGTH(pik_sexp));
}

SEXP C_sampford_jip_sub(SEXP pik_sexp, SEXP idx_sexp) {
    return sampford_jip_impl(pik_sexp, INTEGER(idx_sexp), LENGTH(idx_sexp));
}

/*
 * Arcs of the without-replacement systematic walk, built by sys_arcs()
 * as C_up_systematic() builds them: the valid pik (0 < pik < 1) scaled
 * by sys_rescale() to sum to the whole number of draws, compensated
 * cumulative sums, and the last arc pinned at that number. start[k] and
 * end[k] are indexed by population unit and are set for walked units,
 * marked by walked[k]. certain[k] marks a valid unit the scaling pushed
 * to 1, which the draw selects with certainty. Returns the number of
 * selections the walk carries.
 */
typedef struct {
    int exact; /* as set by sys_rescale() */
    int last;  /* last walked unit, whose arc end is pinned, or -1 */
    double n;  /* length of the walk */
} sys_walk_info;

static int sys_wor_arcs(const double *pik_full, int N_full, sys_point *start,
                        sys_point *end, int *walked, int *certain,
                        sys_walk_info *info) {
    info->exact = 1;
    double *v = (double *) R_alloc(N_full > 0 ? N_full : 1, sizeof(double));
    double n_valid = 0.0;
    for (int k = 0; k < N_full; k++) {
        certain[k] = 0;
        v[k] = 0.0;
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) {
            v[k] = pik_full[k];
            n_valid += pik_full[k];
        }
    }
    const int n_select = (int)(n_valid + 0.5);
    int n_walk = 0;
    if (n_select > 0) {
        n_walk = sys_rescale(v, N_full, n_select, certain, &info->exact);
        if (n_walk < 0) {
            error("systematic sampling found no units to carry %d selections",
                  n_select);
        }
    }
    info->last = sys_arcs(v, N_full, n_walk, end);
    info->n = (double)n_walk;
    sys_point prev = sys_point_zero();
    for (int k = 0; k < N_full; k++) {
        walked[k] = v[k] > 0.0;
        if (walked[k]) {
            start[k] = prev;
            prev = end[k];
        }
    }
    return n_walk;
}

/*
 * First-order inclusion probabilities the systematic walk realizes, over
 * the N_full units: the length of a walked arc, 1 for a pik of 1 and for
 * a unit the scaling pushed to 1, 0 for a pik of 0. They equal pik when
 * sum(pik) is exactly whole, up to the rounding the last arc absorbs,
 * and differ by about the residue of the sum otherwise, since the walk
 * scales pik to a whole sum.
 */
static void sys_wor_realized(const double *pik_full, int N_full,
                             const sys_point *start, const sys_point *end,
                             const int *walked, const int *certain,
                             double *real) {
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] >= 1.0 || certain[k]) real[k] = 1.0;
        else if (walked[k]) real[k] = sys_arc_length(&start[k], &end[k]);
        else real[k] = 0.0;
    }
}

/*
 * Joint probability of two walked units k and l from the arcs of
 * sys_wor_arcs(): the overlap of the two arcs, clamped into the Frechet
 * bounds of the realized marginals, which the overlap can leave by
 * rounding. An overlap within the rounding of the mass between the two
 * arcs is 0 (see sys_zero_tol()). The end of the last arc is pinned at
 * the walk length and not at the sum of the stored values, so a pair
 * with the last unit compares that exact point with an end that carries
 * the rounding of everything before it, and its mass is the whole walk.
 *
 * The lower Frechet bound is held to the same allowance. Two arcs that
 * cover the circle in the intended design, as 1/3 and 2/3 do, have
 * realized marginals summing to 1, and the last arc carries the
 * rounding of the whole sum, so the bound came out as 2.2e-16 and
 * raised the 0 of a pair never drawn together: 145 of 4000 random
 * frames a / D, such as rep(c(1, 2, 1), length.out = 11) / 3.
 */
static double sys_wor_pair(const double *real, const sys_point *start,
                           const sys_point *end, int k, int l,
                           const sys_walk_info *info) {
    const int first = k < l ? k : l, last = k < l ? l : k;
    const double span = last == info->last
        ? info->n
        : sys_arc_length(&start[first], &end[last]);
    const double tol = sys_zero_tol(info->exact, span);
    double v = sys_circ_overlap(&start[k], &end[k], &start[l], &end[l], tol);
    double lo = real[k] + real[l] - 1.0;
    if (lo <= tol) lo = 0.0;
    const double hi = fmin(real[k], real[l]);
    if (v < lo) v = lo;
    if (v > hi) v = hi;
    return v;
}

/*
 * Exact systematic PPS joint probabilities.
 *
 * Unit k occupies the circular projection of its arc on the walk (see
 * sys_wor_arcs()). The unit is selected when the random start falls in
 * its projection. Two units are jointly selected exactly when the start
 * falls in both projections, so pi_ij is their overlap length, an O(1)
 * computation per pair. A unit selected with certainty, or never, is
 * independent of the others, and its pairs are products of marginals.
 *
 * The diagonal holds the marginals the walk realizes (see
 * sys_wor_realized()), so each row sums to n times its diagonal entry,
 * and its pairs to n - 1 times. idx holds 1-based population indices of the units wanted, or
 * is NULL for all of them. O(N + n_out^2) time, O(N) extra memory.
 */
static SEXP sys_wor_jip_impl(SEXP pik_sexp, const int *idx, int n_out) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik_full = REAL(pik_sexp);
    if (idx == NULL) n_out = N_full;

    SEXP result = PROTECT(allocMatrix(REALSXP, n_out, n_out));
    double *pikl = REAL(result);

    const size_t len = N_full > 0 ? (size_t)N_full : 1;
    sys_point *start = (sys_point *) R_alloc(len, sizeof(sys_point));
    sys_point *end = (sys_point *) R_alloc(len, sizeof(sys_point));
    int *walked = (int *) R_alloc(len, sizeof(int));
    int *certain = (int *) R_alloc(len, sizeof(int));
    double *real = (double *) R_alloc(len, sizeof(double));
    sys_walk_info info;
    sys_wor_arcs(pik_full, N_full, start, end, walked, certain, &info);
    sys_wor_realized(pik_full, N_full, start, end, walked, certain, real);

    for (int a = 0; a < n_out; a++) {
        if ((a & 255) == 0) R_CheckUserInterrupt();
        const int k = idx ? idx[a] - 1 : a;
        pikl[(size_t)a * n_out + a] = real[k];
        const int arc_k = walked[k] && !certain[k];
        for (int b = a + 1; b < n_out; b++) {
            const int l = idx ? idx[b] - 1 : b;
            const double v = (arc_k && walked[l] && !certain[l])
                ? sys_wor_pair(real, start, end, k, l, &info)
                : real[k] * real[l];
            pikl[(size_t)b * n_out + a] = v;
            pikl[(size_t)a * n_out + b] = v;
        }
    }

    UNPROTECT(1);
    return result;
}

SEXP C_up_systematic_jip(SEXP pik_sexp) {
    return sys_wor_jip_impl(pik_sexp, NULL, 0);
}

/* The submatrix of the units idx_sexp (1-based), in that order */
SEXP C_up_systematic_jip_sub(SEXP pik_sexp, SEXP idx_sexp) {
    return sys_wor_jip_impl(pik_sexp, INTEGER(idx_sexp), LENGTH(idx_sexp));
}

/*
 * Exact joint expected hits of systematic PPS with minimum replacement.
 *
 * With hits_k = m_k + I_k, where I is the walk over the scaled
 * fractional parts, E(I_i) is the length g_i of unit i's arc and
 * E(I_i I_j) the overlap pi_ij of the two arcs. Then
 *
 *   E(hits_i hits_j) = m_i m_j + m_i g_j + m_j g_i + pi_ij   (i != j)
 *   E(hits_i^2)      = m_i^2 + 2 m_i g_i + g_i.
 *
 * The expanded form matters. Writing e_i e_j + pi_ij - g_i g_j instead
 * subtracts two equal products when m_i = m_j = 0 and leaves residues of
 * order 1e-18 where the answer is exactly 0, which hides structural
 * zeros from sampling_cov(weighted = TRUE).
 *
 * The split, the scaling and the arc ends come from systematic_core.h,
 * as in the draw, so both agree on every m_k and every arc. idx (1-based,
 * length n_out) selects the sampled units, or is NULL for all N.
 * O(N + n_out^2) time.
 */
static SEXP wr_systematic_jeh_impl(SEXP e_sexp, SEXP n_sexp,
                                   const int *idx, int n_out) {
    const int N = LENGTH(e_sexp);
    const double *e = REAL(e_sexp);
    const int n = asInteger(n_sexp);

    int *m = (int *) R_alloc(N, sizeof(int));
    double *f = (double *) R_alloc(N, sizeof(double));
    sys_point *lo = (sys_point *) R_alloc(N > 0 ? N : 1, sizeof(sys_point));
    sys_point *hi = (sys_point *) R_alloc(N > 0 ? N : 1, sizeof(sys_point));
    double *g = (double *) R_alloc(N > 0 ? N : 1, sizeof(double));

    /* Expected hits of the active units, summed up to each one: the mass
     * that sets the zero allowance (see sys_zero_tol()) */
    double *cum = (double *) R_alloc(N > 0 ? N : 1, sizeof(double));
    int n_exp;
    const double k_exact = (n > 0 && frexp((double)n, &n_exp) == 0.5)
        ? SYS_ZERO_ULPS_EXACT : 2.0;
    int exact;
    const int n_frac = sys_split_hits(e, N, n, m, f, &exact);
    if (n_frac < 0)
        error("systematic_mr: expected hits do not add up to %d", n);

    /* Arc of every active unit, built as the walk builds it, and its
     * length g, the chance of the extra hit */
    const int last_active = n_frac > 0 ? sys_arcs(f, N, n_frac, hi) : -1;
    sys_point prev = sys_point_zero();
    double run = 0.0;
    for (int k = 0; k < N; k++) {
        g[k] = 0.0;
        cum[k] = run;
        if (f[k] > 0.0) {
            lo[k] = prev;
            prev = hi[k];
            g[k] = sys_arc_length(&lo[k], &hi[k]);
            run += e[k];
            cum[k] = run;
        }
    }

    SEXP result = PROTECT(allocMatrix(REALSXP, n_out, n_out));
    double *out = REAL(result);

    for (int a = 0; a < n_out; a++) {
        R_CheckUserInterrupt();
        const int i = idx ? idx[a] - 1 : a;
        const double mi = (double) m[i];
        const double gi = g[i];

        out[(size_t) a * n_out + a] = mi * mi + 2.0 * mi * gi + gi;

        for (int b = a + 1; b < n_out; b++) {
            const int j = idx ? idx[b] - 1 : b;
            const double mj = (double) m[j];
            const double gj = g[j];
            double pij = 0.0;
            if (gi > 0.0 && gj > 0.0) {
                const int first = i < j ? i : j, last = i < j ? j : i;
                const int pinned = last == last_active;
                const double span = pinned
                    ? run
                    : cum[last] - cum[first] + e[first];
                double tol;
                if (exact) {
                    tol = k_exact * DBL_EPSILON * span;
                } else {
                    const double walk = pinned
                        ? (double)n_frac
                        : sys_arc_length(&lo[first], &hi[last]);
                    tol = sys_zero_tol(0, span) +
                        2.0 * DBL_EPSILON * (run / (double)n_frac) * walk;
                }
                pij = sys_circ_overlap(&lo[i], &hi[i], &lo[j], &hi[j], tol);
            }
            const double v = mi * mj + mi * gj + mj * gi + pij;
            out[(size_t) b * n_out + a] = v;
            out[(size_t) a * n_out + b] = v;
        }
    }

    /* Expected hits the draw realizes, for sampling_cov() to center on */
    SEXP realized = PROTECT(allocVector(REALSXP, n_out));
    for (int a = 0; a < n_out; a++) {
        const int i = idx ? idx[a] - 1 : a;
        REAL(realized)[a] = (double) m[i] + g[i];
    }
    setAttrib(result, install("realized"), realized);

    UNPROTECT(2);
    return result;
}

SEXP C_wr_systematic_jeh(SEXP e_sexp, SEXP n_sexp) {
    return wr_systematic_jeh_impl(e_sexp, n_sexp, NULL, LENGTH(e_sexp));
}

SEXP C_wr_systematic_jeh_sub(SEXP e_sexp, SEXP n_sexp, SEXP idx_sexp) {
    return wr_systematic_jeh_impl(e_sexp, n_sexp, INTEGER(idx_sexp),
                                  LENGTH(idx_sexp));
}

SEXP C_high_entropy_jip(SEXP pik_sexp, SEXP eps_sexp) {
    const int N_full = LENGTH(pik_sexp);
    const double *pik_full = REAL(pik_sexp);
    const double eps = REAL(eps_sexp)[0];

    SEXP result = PROTECT(allocMatrix(REALSXP, N_full, N_full));
    double *pikl = REAL(result);
    memset(pikl, 0, (size_t)N_full * N_full * sizeof(double));

    /* Diagonal = first-order inclusion probabilities */
    for (int k = 0; k < N_full; k++) {
        pikl[(size_t)k * N_full + k] = pik_full[k];
    }

    /* With one draw left to the units below 1, none of them is certain */
    double n_open = 0.0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > 0.0 && pik_full[k] < 1.0) n_open += pik_full[k];
    }
    const double hi = (n_open <= 1.0 + eps) ? 1.0 : 1.0 - eps;

    /* Certainty units: pi_ij is the smaller probability of the pair, so
     * two near-certainty units do not depend on the processing order. */
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] >= hi) {
            for (int l = 0; l < N_full; l++) {
                const double v = fmin(pik_full[k], pik_full[l]);
                pikl[(size_t)k * N_full + l] = v;
                pikl[(size_t)l * N_full + k] = v;
            }
        }
    }

    /* Count valid (non-certainty, non-zero) units */
    int N_valid = 0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > eps && pik_full[k] < hi) {
            N_valid++;
        }
    }

    if (N_valid < 2) {
        UNPROTECT(1);
        return result;
    }

    /* Extract valid subset */
    int *valid_idx = (int *) R_alloc(N_valid, sizeof(int));
    double *pik_valid = (double *) R_alloc(N_valid, sizeof(double));

    int j = 0;
    double n = 0.0;
    double sum_pik2 = 0.0;
    for (int k = 0; k < N_full; k++) {
        if (pik_full[k] > eps && pik_full[k] < hi) {
            valid_idx[j] = k;
            pik_valid[j] = pik_full[k];
            n += pik_full[k];
            sum_pik2 += pik_full[k] * pik_full[k];
            j++;
        }
    }

    if (n <= 1.0 + eps) {
        /* No high-entropy pair: the valid pairs keep 0, raised to the
         * Frechet lower bound, which is at most eps here */
        for (int i = 0; i < N_valid; i++) {
            for (int jj = i + 1; jj < N_valid; jj++) {
                const double lo = pik_valid[i] + pik_valid[jj] - 1.0;
                if (lo > 0.0) {
                    const int k = valid_idx[i];
                    const int l = valid_idx[jj];
                    pikl[(size_t)l * N_full + k] = lo;
                    pikl[(size_t)k * N_full + l] = lo;
                }
            }
        }
        UNPROTECT(1);
        return result;
    }

    /* Compute high-entropy coefficients on valid subset */
    double *c = (double *) R_alloc(N_valid, sizeof(double));
    const double nm1 = n - 1.0;
    const double coef1 = (2.0 * n - 1.0) / nm1;
    const double coef2 = sum_pik2 / nm1;

    for (int k = 0; k < N_valid; k++) {
        double denom = n - coef1 * pik_valid[k] + coef2;
        if (fabs(denom) < 1e-15) denom = 1e-15;
        c[k] = nm1 / denom;
    }

    /* Joint probabilities of valid pairs, clamped into the Frechet bounds */
    for (int i = 0; i < N_valid; i++) {
        R_CheckUserInterrupt();
        for (int jj = i + 1; jj < N_valid; jj++) {
            double pi_ij = pik_valid[i] * pik_valid[jj] *
                           (c[i] + c[jj]) / 2.0;

            if (pi_ij < 0.0) pi_ij = 0.0;
            if (pi_ij > pik_valid[i]) pi_ij = pik_valid[i];
            if (pi_ij > pik_valid[jj]) pi_ij = pik_valid[jj];
            /* Raise to the Frechet lower bound pi_i + pi_j - 1 */
            const double lo = pik_valid[i] + pik_valid[jj] - 1.0;
            if (pi_ij < lo) pi_ij = lo;

            int k = valid_idx[i];
            int l = valid_idx[jj];
            pikl[(size_t)l * N_full + k] = pi_ij;
            pikl[(size_t)k * N_full + l] = pi_ij;
        }
    }

    UNPROTECT(1);
    return result;
}
