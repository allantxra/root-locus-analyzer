#ifndef RLOCUS_H
#define RLOCUS_H

#include "poly.h"
#include <complex.h>

// Representa as raizes da malha fechada para um valor especifico de ganho K
typedef struct {
    double K;
    double complex *roots; // Array de tamanho num_poles
} LocusStep;

// Estrutura completa com todos os resultados da analise do Lugar das Raizes
typedef struct {
    int num_poles;
    int num_zeros;
    double complex *open_loop_poles;
    double complex *open_loop_zeros;

    int num_asymptotes;
    double centroid;
    double *asymptote_angles_deg;

    int num_steps;
    LocusStep *steps;
} RootLocusResult;

// Calcula o Lugar das Raizes completo para G(s)H(s) = N(s) / D(s)
RootLocusResult* rlocus_compute(const Polynomial *N,
                                const Polynomial *D,
                                double k_min,
                                double k_max,
                                int num_steps);

// Libera toda a memoria alocada na estrutura de resultados
void rlocus_free(RootLocusResult *res);

#endif