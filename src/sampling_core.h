#ifndef SONDAGE_SAMPLING_CORE_H
#define SONDAGE_SAMPLING_CORE_H

#include <R.h>
#include <Rinternals.h>

/* The sample size of a batch, which R passes as one validated integer. */
static inline int sampling_batch_size(SEXP n) {
    if (TYPEOF(n) != INTSXP || XLENGTH(n) != 1 ||
        INTEGER(n)[0] == NA_INTEGER || INTEGER(n)[0] < 0) {
        error("'n' must be one non-negative integer");
    }
    return INTEGER(n)[0];
}

/* Count all probabilities above threshold, but never write beyond capacity. */
static int sampling_extract_selected(const double *prob, int N,
                                     double threshold, int *out,
                                     int capacity) {
    int selected = 0;
    for (int i = 0; i < N; i++) {
        if (prob[i] > threshold) {
            if (selected < capacity) out[selected] = i + 1;
            selected++;
        }
    }
    return selected;
}

#endif
