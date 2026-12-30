#ifndef ROUTH_H
#define ROUTH_H

#include <stdio.h>

#define ROUTH_MAX_DEG 32
#define ROUTH_MAX_COLS ((ROUTH_MAX_DEG / 2) + 2)

typedef struct {
    int degree;
    int rows;
    int cols;
    int normalized;
    double char_poly[ROUTH_MAX_DEG + 1]; /* ordem crescente c0 + c1*s + ... + cn*s^n */
    double table[ROUTH_MAX_DEG + 1][ROUTH_MAX_COLS];
    int sign_changes;
    int is_stable;
    int is_marginal;
    int epsilon_used;
    int epsilon_row;
    int aux_used;
    int aux_row;
    int aux_degree;
    double aux_poly[ROUTH_MAX_DEG + 1];
    int has_origin_pole;
    int has_k_crit;
    double k_crit;
} RouthResult;

int routh_compute(
    const double *num, int num_deg,
    const double *den, int den_deg,
    double k_op,
    double k_min, double k_max,
    RouthResult *out
);

void routh_write_json(FILE *fp, const RouthResult *res);

#endif /* ROUTH_H */