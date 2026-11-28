/*
 * Shared steps of the systematic PPS walk.
 *
 * Used by the without-replacement draw (C_up_systematic) and its joint
 * probabilities (C_up_systematic_jip*), the minimum-replacement draw
 * (C_up_wr_systematic and its batch twin) and its joint expected hits
 * (C_wr_systematic_jeh*), and the split of Chromy's design. Keeping the
 * arithmetic in one place makes each draw and its moments agree on
 * every unit's whole part and every arc, and makes the two systematic
 * draws select the same units when every expected hit is below 1.
 */

#ifndef SONDAGE_SYSTEMATIC_CORE_H
#define SONDAGE_SYSTEMATIC_CORE_H

#include <float.h>
#include <limits.h>
#include <math.h>

/*
 * An expected hit within this relative distance of a whole number of at
 * least 1 is treated as that number. It keeps an exact whole number
 * whole after the n * prob round trip, where it can come back a few ulps
 * low. Values near 0 are left alone, since 0 * prob is exactly 0.
 */
#define SYS_SNAP_REL (64.0 * DBL_EPSILON)

/*
 * Error-free sum (Knuth's TwoSum): *s + *e equals a + b exactly. It
 * holds in IEEE double arithmetic without extended precision, which is
 * what R's toolchains use; it has no product for FMA contraction to
 * change.
 */
static inline void sys_two_sum(double a, double b, double *s, double *e) {
    const double t = a + b;
    const double bb = t - a;
    *e = (a - (t - bb)) + (b - bb);
    *s = t;
}

/*
 * Sum of the positive entries of v with compensated summation, accurate
 * to about one rounding whatever N. A plain running sum drifts by up to
 * N rounding errors, and the scale n_sel / sum carried that drift into
 * every arc: 766 ulps at N = 10,000 with pik = 0.7.
 */
static inline double sys_sum_positive(const double *v, int N) {
    double s = 0.0, c = 0.0;
    for (int k = 0; k < N; k++) {
        if (v[k] > 0.0) {
            double e;
            sys_two_sum(s, v[k], &s, &e);
            c += e;
        }
    }
    return s + c;
}

/*
 * Scale the positive entries of v, all below 1, so that they sum to
 * n_sel. An entry that reaches 1 after scaling is certain. It is set to
 * 0, bump[k] is incremented, n_sel drops by one, and the remaining
 * entries are scaled again. Without such an entry, each value is the
 * input times n_sel / sum. When the input already sums to n_sel, the
 * scale is exactly 1 and v is unchanged.
 *
 * Returns the final n_sel (0 when nothing is left to draw), or -1 when
 * n_sel > 0 and no positive entry remains. *exact (when not NULL) is
 * set to 1 when the scale was exactly 1, so that v holds the caller's
 * values untouched, and to 0 otherwise.
 */
static inline int sys_rescale(double *v, int N, int n_sel, int *bump,
                              int *exact) {
    if (exact) *exact = 1;
    while (n_sel > 0) {
        const double s = sys_sum_positive(v, N);
        if (!(s > 0.0)) return -1;

        const double scale = (double)n_sel / s;
        if (exact && scale != 1.0) *exact = 0;
        int promoted = 0;
        for (int k = 0; k < N; k++) {
            if (v[k] > 0.0) {
                v[k] *= scale;
                if (v[k] >= 1.0) {
                    v[k] = 0.0;
                    bump[k]++;
                    promoted++;
                }
            }
        }
        if (promoted == 0) return n_sel;
        n_sel -= promoted;
    }
    for (int k = 0; k < N; k++) v[k] = 0.0;
    return 0;
}

/*
 * A point of the walk, whole + hi + lo, with whole an integer and
 * hi + lo its fractional part in [0, 1) as a normalized double-double
 * (|lo| at most half an ulp of hi). hi can be 1.0 with lo < 0 for a
 * fraction a few ulps below 1.
 */
typedef struct {
    double whole;
    double hi;
    double lo;
} sys_point;

/* Split the double-double hi + lo (>= 0) into a sys_point */
static inline sys_point sys_point_make(double hi, double lo) {
    sys_point p;
    p.whole = floor(hi);
    sys_two_sum(hi - p.whole, lo, &p.hi, &p.lo);
    if (p.hi < 0.0) {
        /* hi was whole and lo < 0: the point lies just below hi */
        double e;
        p.whole -= 1.0;
        sys_two_sum(1.0, p.hi, &p.hi, &e);
        p.lo += e;
    }
    return p;
}

/* Fractional part of p below u, for u in (0, 1) */
static inline int sys_frac_below(const sys_point *p, double u) {
    return p->hi < u || (p->hi == u && p->lo < 0.0);
}

/* floor(p - u) for u in (0, 1) */
static inline double sys_floor_minus(const sys_point *p, double u) {
    return p->whole - (sys_frac_below(p, u) ? 1.0 : 0.0);
}

/*
 * End of every arc of the walk over the positive entries of v (scaled
 * to sum to n_sel by sys_rescale). The running sum is a double-double,
 * so each end is the exact cumulative sum to about 1e-30, whatever N; a
 * double running sum drifted by 567 ulps of n_sel at N = 10,000. The
 * last active unit ends at exactly n_sel, and no end passes n_sel, so
 * rounding can neither drop nor add a selection at the end of the walk.
 * end[k] is left unset for a unit with v[k] = 0. Returns the index of
 * the last active unit, or -1.
 */
static inline int sys_arcs(const double *v, int N, int n_sel,
                           sys_point *end) {
    int last = -1;
    for (int k = N - 1; k >= 0; k--) {
        if (v[k] > 0.0) {
            last = k;
            break;
        }
    }
    const double cap = (double)n_sel;
    double hi = 0.0, lo = 0.0;
    for (int k = 0; k < N; k++) {
        if (!(v[k] > 0.0)) continue;
        if (k == last) {
            hi = cap;
            lo = 0.0;
        } else {
            double s, e;
            sys_two_sum(hi, v[k], &s, &e);
            sys_two_sum(s, lo + e, &hi, &lo);
            if (hi > cap || (hi == cap && lo > 0.0)) {
                hi = cap;
                lo = 0.0;
            }
        }
        end[k] = sys_point_make(hi, lo);
    }
    return last;
}

/* The point 0, where the first arc starts */
static inline sys_point sys_point_zero(void) {
    sys_point p = {0.0, 0.0, 0.0};
    return p;
}

/*
 * One systematic walk over the arcs of sys_arcs() from the start u in
 * (0, 1). Unit k is selected when its arc [a, b) contains a point
 * u + j, which is the crossing test floor(b - u) > floor(a - u), made
 * exactly on the double-double ends. Sets sel[k] to 0 or 1 and returns
 * the number of units selected.
 */
static inline int sys_walk(const double *v, const sys_point *end, int N,
                           double u, int *sel) {
    int count = 0;
    double prev = -1.0;  /* floor(0 - u) */
    for (int k = 0; k < N; k++) {
        sel[k] = 0;
        if (!(v[k] > 0.0)) continue;
        const double cur = sys_floor_minus(&end[k], u);
        if (cur > prev) {
            sel[k] = 1;
            count++;
        }
        prev = cur;
    }
    return count;
}

/*
 * Length b - a of the stretch from point a to point b >= a. The high
 * parts are subtracted without error and the whole parts added to that
 * difference without error, with the rounding of both steps and the low
 * parts added last. Adding the whole parts first lost half of an arc of
 * 2^-53 that crosses an integer, where they give 1 and the high parts
 * give a value next to -1.
 */
static inline double sys_arc_length(const sys_point *a, const sys_point *b) {
    double d, e1, s, e2;
    sys_two_sum(b->hi, -a->hi, &d, &e1);
    sys_two_sum(b->whole - a->whole, d, &s, &e2);
    return s + ((e1 + e2) + (b->lo - a->lo));
}

/*
 * A piece of the unit circle, [lo, hi) with each end a double-double
 * fraction in [0, 1].
 */
typedef struct {
    double lo_hi, lo_lo, hi_hi, hi_lo;
} sys_piece;

/* The arc [a, b), of length below 1, as at most two pieces of [0, 1] */
static inline int sys_arc_pieces(const sys_point *a, const sys_point *b,
                                 sys_piece *out) {
    if (b->whole == a->whole) {
        sys_piece q = {a->hi, a->lo, b->hi, b->lo};
        out[0] = q;
        return 1;
    }
    sys_piece q = {a->hi, a->lo, 1.0, 0.0};
    out[0] = q;
    if (b->hi == 0.0 && b->lo == 0.0) return 1;
    sys_piece r = {0.0, 0.0, b->hi, b->lo};
    out[1] = r;
    return 2;
}

/* x < y for double-doubles (xh, xl) and (yh, yl) */
static inline int sys_dd_less(double xh, double xl, double yh, double yl) {
    return xh < yh || (xh == yh && xl < yl);
}

/*
 * An overlap piece of two arcs is taken as 0 when it is shorter than
 * the rounding of the stored values between them. The stored doubles do
 * not encode the design the caller means (0.2 or 1 / 3 have no exact
 * double), so two arcs that abut in that design overlap or leave a gap
 * in exact arithmetic on the doubles: on rep(20 / 60, 60), 570 of the
 * 1200 pairs never drawn together.
 *
 * Each stored value is within half an ulp of the value meant, so the
 * two ends compared differ from the ends meant by at most half an ulp
 * of the mass between them. span is that mass, taken from the start of
 * the earlier arc to the end of the later one, or the whole walk for a
 * pair with the last arc, whose end is pinned. When sys_rescale() left
 * the values untouched (scale exactly 1) the bound is
 * 0.5 * DBL_EPSILON * span, and the largest residue measured at a zero
 * of the design meant was 0.43. A scale other than 1 adds its own
 * rounding and that of each product; the largest residue measured was
 * 1.5 and the allowance is 4.
 *
 * The allowance was 4 ulps of the whole walk length before, which
 * erased a true overlap of 2^-51 on five units, and one of 4.7e-10
 * between the first units of a frame of two million.
 */
#define SYS_ZERO_ULPS_EXACT 0.5
#define SYS_ZERO_ULPS 4.0

/* Overlap taken as 0 for two arcs with the mass span between them */
static inline double sys_zero_tol(int exact, double span) {
    return (exact ? SYS_ZERO_ULPS_EXACT : SYS_ZERO_ULPS) * DBL_EPSILON * span;
}

/*
 * Total overlap length of the arcs [a1, b1) and [a2, b2) on the unit
 * circle, each of length below 1. Pieces shorter than tol are dropped.
 */
static inline double sys_circ_overlap(const sys_point *a1,
                                      const sys_point *b1,
                                      const sys_point *a2,
                                      const sys_point *b2, double tol) {
    sys_piece p[2], q[2];
    const int np = sys_arc_pieces(a1, b1, p);
    const int nq = sys_arc_pieces(a2, b2, q);
    double tot = 0.0;
    for (int i = 0; i < np; i++) {
        for (int j = 0; j < nq; j++) {
            double lh = p[i].lo_hi, ll = p[i].lo_lo;
            if (sys_dd_less(lh, ll, q[j].lo_hi, q[j].lo_lo)) {
                lh = q[j].lo_hi;
                ll = q[j].lo_lo;
            }
            double hh = p[i].hi_hi, hl = p[i].hi_lo;
            if (sys_dd_less(q[j].hi_hi, q[j].hi_lo, hh, hl)) {
                hh = q[j].hi_hi;
                hl = q[j].hi_lo;
            }
            if (!sys_dd_less(lh, ll, hh, hl)) continue;
            const double d = (hh - lh) + (hl - ll);
            if (d > tol) tot += d;
        }
    }
    return tot;
}

/*
 * Split expected hits e (summing to n within the input tolerance) into
 * whole parts m and fractional parts f, then scale f with sys_rescale so
 * that it sums to n_frac = n - sum(m). A fractional part that rescaling
 * pushes to 1 moves into m.
 *
 * Returns n_frac (0 when the draw is deterministic), or -1 when the
 * whole parts exceed n or no fractional mass is left to carry n_frac.
 * *exact (when not NULL) is as in sys_rescale().
 */
static inline int sys_split_hits(const double *e, int N, int n, int *m,
                                 double *f, int *exact) {
    if (exact) *exact = 1;
    double sum_m = 0.0;
    for (int k = 0; k < N; k++) {
        double x = e[k];
        const double r = nearbyint(x);
        if (r >= 1.0 && fabs(x - r) <= SYS_SNAP_REL * x) x = r;
        /* The R callers refuse such inputs, so this guards direct calls:
         * the cast below is undefined above INT_MAX and for NaN. */
        if (!(x >= 0.0 && x <= (double)INT_MAX)) return -1;
        const double whole = floor(x);
        m[k] = (int)whole;
        f[k] = x - whole;
        sum_m += whole;
    }
    if (sum_m > (double)n) return -1;

    const int n_frac = n - (int)sum_m;
    if (n_frac == 0) {
        for (int k = 0; k < N; k++) f[k] = 0.0;
        return 0;
    }
    return sys_rescale(f, N, n_frac, m, exact);
}

#endif /* SONDAGE_SYSTEMATIC_CORE_H */
