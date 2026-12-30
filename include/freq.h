#ifndef FREQ_H
#define FREQ_H

#include <stdio.h>

#define FREQ_MAX_POINTS 600

typedef struct {
    int count;
    double w[FREQ_MAX_POINTS];
    double re[FREQ_MAX_POINTS];
    double im[FREQ_MAX_POINTS];
    double mag[FREQ_MAX_POINTS];
    double mag_db[FREQ_MAX_POINTS];
    double phase_deg[FREQ_MAX_POINTS];

    /* Margens de robustez */
    int has_gm;
    double gm_linear;
    double gm_db;
    double w_pc; /* frequencia de cruzamento de fase (-180 deg) */

    int has_pm;
    double pm_deg;
    double w_gc; /* frequencia de cruzamento de ganho (0 dB) */

    /* Criterio de Nyquist: Z = N + P */
    int open_loop_rhp_poles; /* P */
    int origin_poles;        /* Tipo do sistema (q) */
    int encirclements_cw;    /* N (voltas horarias em torno de -1 + j0) */
    int closed_loop_rhp_poles; /* Z = N + P */
} FreqResult;

int freq_compute(
    const double *num, int num_deg,
    const double *den, int den_deg,
    double k_op,
    FreqResult *out
);

void freq_write_json(FILE *fp, const FreqResult *res);

#endif /* FREQ_H */