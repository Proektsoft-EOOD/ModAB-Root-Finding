#ifndef MODAB_MPFR_PROBLEMS_H
#define MODAB_MPFR_PROBLEMS_H

#include "modab_mpfr.h"

typedef struct {
    const char *name;
    modab_mpfr_func f;
    double a, b; /* the bracket, as the doubles of ModAB_test.py */
} problem;

extern const problem problems[];
extern const int nproblems;

/* Frees the temporaries shared by the test functions. */
void problems_free(void);

#endif
