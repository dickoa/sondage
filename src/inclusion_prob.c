#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>

/*
 * Sum of x by compensated (Neumaier) summation, accurate to about one
 * rounding whatever the length. R's sum() accumulates in long double,
 * which is a 64-bit double on some platforms (arm64), where a plain
 * running sum of 100,000 values of 0.7 misses 70,000 by 1.3e-7.
 */
static inline void sum_add(double *s, double *c, double v) {
    const double t = *s + v;
    *c += (fabs(*s) >= fabs(v)) ? (*s - t) + v : (v - t) + *s;
    *s = t;
}

SEXP C_sum_compensated(SEXP x) {
    const double *v = REAL(x);
    const R_xlen_t n = XLENGTH(x);
    double s = 0.0, c = 0.0;
    for (R_xlen_t i = 0; i < n; i++) sum_add(&s, &c, v[i]);
    return ScalarReal(R_FINITE(s) ? s + c : s);
}

/* A chance this close below 1 is 1 up to the rounding of the scaling */
#define PIK_SNAP (64.0 * DBL_EPSILON)

SEXP C_inclusion_prob(SEXP a, SEXP n) {
    const int len = length(a);
    const double n_val = asReal(n);
    const double *a_ptr = REAL(a);

    if (len == 0) {
        SEXP res = PROTECT(allocVector(REALSXP, 0));
        UNPROTECT(1);
        return res;
    }
    if (ISNA(n_val) || ISNAN(n_val)) {
        error("n must not be NA or NaN");
    }
    if (n_val < 0) {
        error("n must be non-negative");
    }

    SEXP pik = PROTECT(allocVector(REALSXP, len));
    double *pik_ptr = REAL(pik);

    /* x is finite (checked in R). Sizes are divided by their maximum, so
     * the result does not depend on the scale of x. n may be fractional. */
    double max_a = 0.0;
    for (int i = 0; i < len; i++) {
        if (a_ptr[i] > max_a) max_a = a_ptr[i];
    }

    double sum_a = 0.0, comp = 0.0;
    int n_pos = 0;
    for (int i = 0; i < len; i++) {
        double val = a_ptr[i];
        if (val <= 0.0) {
            pik_ptr[i] = 0.0;
        } else {
            pik_ptr[i] = val / max_a;
            sum_add(&sum_a, &comp, pik_ptr[i]);
            n_pos++;
        }
    }
    sum_a += comp;

    if (n_val > (double)n_pos) {
        UNPROTECT(1);
        error("'n' (%.15g) exceeds the number of units with positive size (%d)",
              n_val, n_pos);
    }
    if (n_pos == 0) {
        /* n == 0 here, and every pik is already 0 */
        UNPROTECT(1);
        return pik;
    }

    const double scale = n_val / sum_a;
    int n_capped = 0;
    double sum_uncapped = 0.0;
    /* Uncapped values are a / base times a common factor */
    double base = max_a;
    double max_u = 0.0;

    comp = 0.0;
    for (int i = 0; i < len; i++) {
        double pi = pik_ptr[i] * scale;
        if (pi >= 1.0 - PIK_SNAP) {
            pik_ptr[i] = 1.0;
            n_capped++;
        } else {
            pik_ptr[i] = pi;
            sum_add(&sum_uncapped, &comp, pi);
            if (a_ptr[i] > max_u) max_u = a_ptr[i];
        }
    }
    sum_uncapped += comp;

    /* Uncapped: positive size and pik below 1 */
    while (n_capped > 0 && max_u > 0.0) {
        R_CheckUserInterrupt();
        double remaining_n = n_val - (double)n_capped;

        if (max_u < 1e-200 * base) {
            /* Sizes span 1e200 or more and the base units are all certain:
             * recompute from the raw sizes against the largest uncapped one */
            base = max_u;
            sum_uncapped = 0.0;
            comp = 0.0;
            for (int i = 0; i < len; i++) {
                if (a_ptr[i] > 0.0 && pik_ptr[i] < 1.0) {
                    pik_ptr[i] = a_ptr[i] / base / 2.0;
                    sum_add(&sum_uncapped, &comp, pik_ptr[i]);
                }
            }
            sum_uncapped += comp;
        } else if (sum_uncapped == 0.0) {
            break;
        }
        double rescale = remaining_n / sum_uncapped;

        int new_capped = 0;
        double new_sum_uncapped = 0.0;
        double new_max_u = 0.0;
        comp = 0.0;

        for (int i = 0; i < len; i++) {
            if (a_ptr[i] > 0.0 && pik_ptr[i] < 1.0) {
                double pi = pik_ptr[i] * rescale;
                if (pi >= 1.0 - PIK_SNAP) {
                    pik_ptr[i] = 1.0;
                    new_capped++;
                } else {
                    pik_ptr[i] = pi;
                    sum_add(&new_sum_uncapped, &comp, pi);
                    if (a_ptr[i] > new_max_u) new_max_u = a_ptr[i];
                }
            }
        }

        if (new_capped == 0) {
            break;
        }

        n_capped += new_capped;
        sum_uncapped = new_sum_uncapped + comp;
        max_u = new_max_u;
    }

    /* Not expected to fire; !(<=) so that a NaN total fails */
    double total = 0.0;
    for (int i = 0; i < len; i++) total += pik_ptr[i];
    if (!(fabs(total - n_val) <= 64.0 * DBL_EPSILON * (double)len * n_val)) {
        UNPROTECT(1);
        error("inclusion probabilities sum to %.17g, not n = %.17g "
              "(numerical failure)", total, n_val);
    }

    UNPROTECT(1);
    return pik;
}
