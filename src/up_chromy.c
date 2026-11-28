#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <string.h>

#include "systematic_core.h"

/*
 * Chromy's sequential PPS with minimum replacement.
 *
 * Every unit receives the whole part of its expected hits with certainty,
 * and Chromy's sequential procedure selects among the fractional parts of
 * the active units (fractional part > 0), taken in circular order from a
 * start drawn with probability r_start / sum(r). The split into whole and
 * fractional parts is that of systematic_mr (sys_split_hits): exact
 * floors, a whole number kept whole only within 64 ulp, and fractional
 * parts scaled to sum to n_frac. No fractional part is dropped.
 */
typedef struct {
    int N, n_frac, K;
    int *floor_hits;  /* whole part of each unit's expected hits */
    double *frac;     /* fractional part, 0 for a unit that is not active */
    int *active;      /* units with a positive fractional part, in order */
    double *W;        /* W[i] = sum of frac over active positions < i, and
                       * W[K + i] = W[K] + W[i] for the wrap */
} chromy_design;

static void chromy_setup(const double *x, int N, int n, chromy_design *d) {
    double sum_x = 0.0;
    for (int k = 0; k < N; k++) sum_x += x[k];
    double *e = (double *)R_alloc(N > 0 ? N : 1, sizeof(double));
    for (int k = 0; k < N; k++) e[k] = (double)n * x[k] / sum_x;

    d->N = N;
    d->floor_hits = (int *)R_alloc(N > 0 ? N : 1, sizeof(int));
    d->frac = (double *)R_alloc(N > 0 ? N : 1, sizeof(double));
    d->n_frac = sys_split_hits(e, N, n, d->floor_hits, d->frac, NULL);
    if (d->n_frac < 0) {
        error("Chromy sampling cannot split the expected hits into whole "
              "and fractional parts summing to n = %d", n);
    }
    d->active = (int *)R_alloc(N > 0 ? N : 1, sizeof(int));
    d->K = 0;
    for (int k = 0; k < N; k++) {
        if (d->frac[k] > 0.0) d->active[d->K++] = k;
    }
    const int K = d->K;
    d->W = (double *)R_alloc(2 * (size_t)K + 1, sizeof(double));
    d->W[0] = 0.0;
    for (int a = 0; a < K; a++) d->W[a + 1] = d->W[a] + d->frac[d->active[a]];
    for (int a = 1; a <= K; a++) d->W[K + a] = d->W[K] + d->W[a];
}

/*
 * V after t + 1 units of the order that starts at active position s.
 * The walk ends at exactly n_frac, and rounding never takes it past
 * n_frac, as sys_arcs does for the systematic walk. The draw and the
 * joint expected hits read V here, so they agree on every crossing.
 */
static inline double chromy_V(const chromy_design *d, int s, int t) {
    if (t == d->K - 1) return (double)d->n_frac;
    const double V = d->W[s + t + 1] - d->W[s];
    return (V < (double)d->n_frac) ? V : (double)d->n_frac;
}

static inline double chromy_F(const chromy_design *d, int s, int t) {
    if (t < 0) return 0.0;
    const double V = chromy_V(d, s, t);
    return V - floor(V);
}

/*
 * Chromy's procedure (Chauvet's Algorithm 1) along the order that starts
 * at active position s. T counts the hits so far and V_I = floor(V). A
 * unit that crosses no integer is hit with chance (F - F_prev) /
 * (1 - F_prev) when T = V_I(prev), and never otherwise. A unit that
 * crosses one is hit for certain when T = V_I(prev), and with chance
 * F / F_prev otherwise.
 */
static int chromy_walk(const chromy_design *d, int s, int *out) {
    int T = 0, VI_prev = 0, selected = 0;
    double F_prev = 0.0;
    for (int t = 0; t < d->K; t++) {
        const double V = chromy_V(d, s, t);
        const int VI = (int)floor(V);
        const double F = V - (double)VI;
        double prob;
        if (VI == VI_prev) {
            prob = (T == VI_prev) ? (F - F_prev) / (1.0 - F_prev) : 0.0;
        } else {
            prob = (T == VI_prev) ? 1.0 : ((F_prev > 0.0) ? F / F_prev : 0.0);
        }
        if (unif_rand() < prob) {
            out[selected++] = d->active[(s + t) % d->K];
            T++;
        }
        VI_prev = VI;
        F_prev = F;
    }
    return selected;
}

/* Active position of the start, with probability frac / sum(frac) */
static int chromy_start(const chromy_design *d) {
    const double u = unif_rand() * d->W[d->K];
    for (int a = 0; a < d->K; a++) {
        if (u <= d->W[a + 1]) return a;
    }
    return d->K - 1;
}

/* One draw: whole parts, then the walk. Returns the number of hits. */
static int chromy_draw(const chromy_design *d, int *sel) {
    int nsel = 0;
    for (int k = 0; k < d->N; k++) {
        for (int j = 0; j < d->floor_hits[k]; j++) sel[nsel++] = k;
    }
    if (d->n_frac > 0 && d->K > 0) {
        nsel += chromy_walk(d, chromy_start(d), sel + nsel);
    }
    return nsel;
}

SEXP C_up_chromy(SEXP r_x, SEXP r_n) {
    const int n = asInteger(r_n);
    chromy_design d;
    chromy_setup(REAL(r_x), LENGTH(r_x), n, &d);
    int *sel = (int *)R_alloc(n > 0 ? n + 1 : 1, sizeof(int));

    GetRNGstate();
    const int nsel = chromy_draw(&d, sel);
    PutRNGstate();
    if (nsel != n) error("Chromy draw produced size %d, expected %d", nsel, n);

    SEXP result = PROTECT(allocVector(INTSXP, nsel));
    int *out = INTEGER(result);
    for (int i = 0; i < nsel; i++) out[i] = sel[i] + 1;
    R_isort(out, nsel);
    UNPROTECT(1);
    return result;
}

/* Batch draws reuse the decomposition and workspace. */
SEXP C_up_chromy_batch(SEXP r_x, SEXP r_n, SEXP r_nrep) {
    const int N = LENGTH(r_x);
    const int n = asInteger(r_n);
    const int nrep = asInteger(r_nrep);
    chromy_design d;
    chromy_setup(REAL(r_x), N, n, &d);
    int *sel = (int *)R_alloc(n > 0 ? n + 1 : 1, sizeof(int));

    SEXP samples = PROTECT(allocMatrix(INTSXP, n, nrep));
    SEXP hits = PROTECT(allocMatrix(INTSXP, N, nrep));
    memset(INTEGER(hits), 0, (size_t)N * nrep * sizeof(int));

    GetRNGstate();
    for (int draw = 0; draw < nrep; draw++) {
        if ((draw & 127) == 0) R_CheckUserInterrupt();
        const int nsel = chromy_draw(&d, sel);
        if (nsel != n) {
            PutRNGstate();
            UNPROTECT(2);
            error("Chromy batch draw %d produced size %d, expected %d",
                  draw + 1, nsel, n);
        }
        int *sample_col = INTEGER(samples) + (R_xlen_t)draw * n;
        int *hits_col = INTEGER(hits) + (R_xlen_t)draw * N;
        for (int i = 0; i < n; i++) {
            sample_col[i] = sel[i] + 1;
            hits_col[sel[i]]++;
        }
        R_isort(sample_col, n);
    }
    PutRNGstate();

    SEXP result = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(result, 0, samples);
    SET_VECTOR_ELT(result, 1, hits);
    UNPROTECT(3);
    return result;
}

/*
 * Exact joint expected hits of the randomized Chromy draw above.
 *
 * Unit k receives floor_hits[k] hits deterministically and I_k in {0, 1}
 * from Chromy's sequential procedure on the fractional parts r of the
 * active units, taken in circular order from a start drawn with
 * probability r_start / sum(r) (chromy_draw). So, for k != l,
 *   E(K_k K_l) = f_k f_l + f_k r_l + r_k f_l + E(I_k I_l)
 * and E(K_k^2) = f_k^2 + 2 f_k r_k + r_k.
 *
 * For one start, s_t = T_t - floor(V_t) is in {0, 1} and is a two-state
 * Markov chain (Chauvet's Proposition 1): chromy_walk's hit chance
 * depends on T only through s_{t-1}. Its conditional mean is
 * affine, E(s_t | s_{t-1}) = x_t + lam_t s_{t-1}, so with m_t = E(s_t),
 * v_t = m_t (1 - m_t) and Lam(a, b) the product of lam over a < t <= b,
 * Cov(s_a, s_b) = Lam(a, b) v_a for a <= b. A hit is
 * I_t = d_t + s_t - s_{t-1}, with d_t the integer crossed at t, hence
 * for k < l in processing order
 *   Cov(I_k, I_l) = (v_k - lam_k v_{k-1}) Lam(k, l - 1) (lam_l - 1).
 * E(I_k I_l) = r_k r_l + Cov(I_k, I_l), averaged over starts. This is
 * the randomized pi_kl of Chauvet (2021), eq. (5.3) of its preprint
 * (arXiv:1912.10896), computed without the case analysis of its
 * Theorem 3.
 *
 * The accumulation costs O(n_frac + m^2) per start, after an O(K n_frac)
 * pass shared by all starts, instead of O(K + m^2). Along one order,
 * m_t = E(s_t) = F_t, the fractional part of V_t, since E(T_t) = V_t.
 * Without a crossing, lam_t = (1 - F_t) / (1 - F_{t-1}); at a crossing
 * (d_t = 1), lam_t = F_t / F_{t-1}, or 0 when F_{t-1} = 0, as in
 * chromy_walk. A product of lam over (a, b] therefore telescopes to
 *   (1 - F_b) / (1 - F_a) * prod over crossings t in (a, b] of kappa_t,
 * with kappa_t = lam_t (1 - F_{t-1}) / (1 - F_t), Chauvet's c_l. Only the
 * n_frac crossings and the target units need to be visited.
 */
static double chromy_lam(double F, double F_prev, int cross) {
    if (cross) return (F_prev > 0.0) ? F / F_prev : 0.0;
    return 1.0 - (F - F_prev) / (1.0 - F_prev);
}

static void chromy_fast_accumulate(
    const chromy_design *d, const int *out_of_active, int n_out, double *res,
    int *cross, int *upos, int *tpos, int *tord, int *tout,
    double *lamT, double *AT, double *BT, double *gap
) {
    const int K = d->K;
    const double *frac_pik = d->frac, *W = d->W;
    const int *active = d->active;
    const double sum_frac = W[K];
    int m = 0;
    for (int a = 0; a < K; a++) {
        if (out_of_active[a] >= 0) tpos[m++] = a;
    }
    if (m < 2) return;
    double r_min = 1.0;
    for (int i = 0; i < m; i++) {
        const double r = frac_pik[active[tpos[i]]];
        if (r < r_min) r_min = r;
    }

    int J = 0;
    for (int s = 0; s < K; s++) {
        R_CheckUserInterrupt();
        /* Chance of the start as chromy_start() draws it */
        const double w = (W[s + 1] - W[s]) / sum_frac;
        if (!(w > 0.0)) continue;

        /* Crossings: the first t with V_t >= j. One pointer per j covers all
         * starts in O(K J). */
        if (s == 0) {
            J = d->n_frac;
            if (J > K) J = K;
            for (int j = 0; j < J; j++) upos[j] = 0;
        }
        int nc = 0;
        for (int j = 1; j <= J; j++) {
            int u = upos[j - 1];
            if (u < s) u = s;
            while (u < s + K - 1 && chromy_V(d, s, u - s) < (double)j) u++;
            upos[j - 1] = u;
            const int t = u - s;
            if (nc == 0 || cross[nc - 1] != t) cross[nc++] = t;
        }

        /* Targets in processing order, with lam, A and B at each */
        int r0 = 0;
        while (r0 < m && tpos[r0] < s) r0++;
        int c = 0;
        for (int i = 0; i < m; i++) {
            const int t = (tpos[(r0 + i) % m] - s + K) % K;
            tord[i] = t;
            tout[i] = out_of_active[tpos[(r0 + i) % m]];
            const double F = chromy_F(d, s, t), Fp = chromy_F(d, s, t - 1);
            while (c < nc && cross[c] < t) c++;
            const int is_cross = (c < nc && cross[c] == t);
            const double l = (t == 0) ? 0.0 : chromy_lam(F, Fp, is_cross);
            lamT[i] = l;
            AT[i] = F * (1.0 - F) - l * Fp * (1.0 - Fp);
            BT[i] = l - 1.0;
        }

        /* Product of lam strictly between consecutive targets */
        c = 0;
        for (int i = 0; i + 1 < m; i++) {
            const int a = tord[i], b = tord[i + 1] - 1;
            if (b <= a) {
                gap[i] = 1.0;
                continue;
            }
            const double Fa = chromy_F(d, s, a), Fb = chromy_F(d, s, b);
            double g = (1.0 - Fb) / (1.0 - Fa);
            while (c < nc && cross[c] <= a) c++;
            while (c < nc && cross[c] <= b && g != 0.0) {
                const int t = cross[c];
                const double F = chromy_F(d, s, t), Fp = chromy_F(d, s, t - 1);
                g *= chromy_lam(F, Fp, 1) * (1.0 - Fp) / (1.0 - F);
                c++;
            }
            gap[i] = g;
        }

        /* Column oi, down its rows. A row stops once its remaining terms are
         * below the rounding of its entries. */
        for (int i = 0; i + 1 < m; i++) {
            const int oi = out_of_active[(tord[i] + s) % K];
            double *col = res + (size_t)oi * n_out;
            const double wa = w * AT[i];
            const double cut = 1e-16 * frac_pik[active[(tord[i] + s) % K]] *
                               r_min / (double)K;
            double L = gap[i];
            for (int j = i + 1; j < m; j++) {
                if (fabs(wa * L) < cut) break;
                col[tout[j]] += wa * L * BT[j];
                L *= lamT[j] * gap[j];
            }
        }
    }
}

SEXP C_chromy_joint_exact(SEXP r_x, SEXP r_n, SEXP r_idx) {
    const int N = LENGTH(r_x);
    const double *x = REAL(r_x);
    const int n = asInteger(r_n);
    const int full = isNull(r_idx);
    const int n_out = full ? N : LENGTH(r_idx);
    const int *idx = full ? NULL : INTEGER(r_idx);

    chromy_design d;
    chromy_setup(x, N, n, &d);
    const int K = d.K, n_frac = d.n_frac;
    const int *floor_hits = d.floor_hits, *active = d.active;

    /* Output index of each unit, and the fractional part the draw uses */
    int *pop_to_out = (int *)R_alloc(N, sizeof(int));
    double *r = (double *)R_alloc(N, sizeof(double));
    for (int k = 0; k < N; k++) {
        pop_to_out[k] = full ? k : -1;
        r[k] = 0.0;
    }
    if (!full) {
        for (int i = 0; i < n_out; i++) pop_to_out[idx[i] - 1] = i;
    }
    int *out_of_active = (int *)R_alloc(K > 0 ? K : 1, sizeof(int));
    for (int a = 0; a < K; a++) {
        out_of_active[a] = pop_to_out[active[a]];
    }
    /* Chance of the extra hit the walk realizes: V_t - V_{t-1} at step t,
     * averaged over starts, with V read from the running sums W */
    if (n_frac > 0) {
        const double *W = d.W;
        for (int a = 0; a < K; a++) {
            if (out_of_active[a] < 0) continue;
            if ((a & 63) == 0) R_CheckUserInterrupt();
            const double base = W[a + 1] - W[a];
            double dev = 0.0;
            /* A unit that adds nothing to W can still be hit at the pinned end */
            for (int s = 0; s < K; s++) {
                const double w = W[s + 1] - W[s];
                if (!(w > 0.0)) continue;
                const int t = (a - s + K) % K;
                const double hit = chromy_V(&d, s, t) -
                    (t > 0 ? chromy_V(&d, s, t - 1) : 0.0);
                dev += w * (hit - base);
            }
            const double ra = base + dev / W[K];
            r[active[a]] = ra > 0.0 ? (ra < 1.0 ? ra : 1.0) : 0.0;
        }
    }

    SEXP result = PROTECT(allocMatrix(REALSXP, n_out, n_out));
    double *res = REAL(result);
    memset(res, 0, (size_t)n_out * n_out * sizeof(double));

    /* With one fractional place, no two active units are hit together, so
     * the covariances cancel r_k r_l exactly; they are not accumulated */
    if (n_frac >= 2 && K >= 2) {
        const int Kw = K;
        chromy_fast_accumulate(
            &d, out_of_active, n_out, res,
            (int *)R_alloc(Kw, sizeof(int)),
            (int *)R_alloc(Kw, sizeof(int)),
            (int *)R_alloc(Kw, sizeof(int)),
            (int *)R_alloc(Kw, sizeof(int)),
            (int *)R_alloc(Kw, sizeof(int)),
            (double *)R_alloc(Kw, sizeof(double)),
            (double *)R_alloc(Kw, sizeof(double)),
            (double *)R_alloc(Kw, sizeof(double)),
            (double *)R_alloc(Kw, sizeof(double))
        );
    }

    /* Output unit of each output position */
    int *unit = (int *)R_alloc(n_out > 0 ? n_out : 1, sizeof(int));
    for (int i = 0; i < n_out; i++) unit[i] = full ? i : idx[i] - 1;

    for (int i = 0; i < n_out; i++) {
        const int ki = unit[i];
        const double fi = (double)floor_hits[ki], ri = r[ki];
        res[i + (size_t)i * n_out] = fi * fi + 2.0 * fi * ri + ri;
        for (int j = i + 1; j < n_out; j++) {
            const int kj = unit[j];
            const double fj = (double)floor_hits[kj], rj = r[kj];
            /* The covariance landed in one of the two cells */
            const double cov = res[i + (size_t)j * n_out] +
                               res[j + (size_t)i * n_out];
            double joint = 0.0;
            if (ri > 0.0 && rj > 0.0 && n_frac >= 2) {
                joint = ri * rj + cov;
                /* Rounding guard: E(I_k I_l) lies in [0, min(r_k, r_l)] */
                if (joint < 0.0) joint = 0.0;
                if (joint > ri) joint = ri;
                if (joint > rj) joint = rj;
            }
            const double v = fi * fj + fi * rj + ri * fj + joint;
            res[i + (size_t)j * n_out] = v;
            res[j + (size_t)i * n_out] = v;
        }
    }

    /* Expected hits the draw realizes, for sampling_cov() to center on */
    SEXP realized = PROTECT(allocVector(REALSXP, n_out));
    for (int i = 0; i < n_out; i++) {
        REAL(realized)[i] = (double)floor_hits[unit[i]] + r[unit[i]];
    }
    setAttrib(result, install("realized"), realized);

    UNPROTECT(2);
    return result;
}
