#include "rlocus.h"
#include "solver.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

RootLocusResult* rlocus_compute(const Polynomial *N,
                                const Polynomial *D,
                                double k_min,
                                double k_max,
                                int num_steps) {
    if (N == NULL || D == NULL || D->degree <= 0 || num_steps < 2 || k_max < k_min) {
        return NULL;
    }

    RootLocusResult *res = (RootLocusResult*) calloc(1, sizeof(RootLocusResult));
    if (res == NULL) {
        return NULL;
    }

    res->num_poles = D->degree;
    res->num_zeros = N->degree;
    res->num_steps = num_steps;

    // 1. Calcula polos de malha aberta: raizes de D(s) = 0
    res->open_loop_poles = (double complex*) malloc(res->num_poles * sizeof(double complex));
    if (res->open_loop_poles == NULL) {
        rlocus_free(res);
        return NULL;
    }
    if (solver_find_roots(D, res->open_loop_poles, NULL) != 0) {
        rlocus_free(res);
        return NULL;
    }

    // 2. Calcula zeros de malha aberta: raizes de N(s) = 0 (se grau >= 1)
    if (res->num_zeros > 0) {
        res->open_loop_zeros = (double complex*) malloc(res->num_zeros * sizeof(double complex));
        if (res->open_loop_zeros == NULL) {
            rlocus_free(res);
            return NULL;
        }
        if (solver_find_roots(N, res->open_loop_zeros, NULL) != 0) {
            rlocus_free(res);
            return NULL;
        }
    }

    // 3. Calcula assintotas (quando n > m)
    int excess = res->num_poles - res->num_zeros;
    if (excess > 0) {
        res->num_asymptotes = excess;
        res->asymptote_angles_deg = (double*) malloc(excess * sizeof(double));
        if (res->asymptote_angles_deg == NULL) {
            rlocus_free(res);
            return NULL;
        }

        double sum_poles = 0.0;
        for (int i = 0; i < res->num_poles; i++) {
            sum_poles += creal(res->open_loop_poles[i]);
        }

        double sum_zeros = 0.0;
        for (int i = 0; i < res->num_zeros; i++) {
            sum_zeros += creal(res->open_loop_zeros[i]);
        }

        res->centroid = (sum_poles - sum_zeros) / (double)excess;

        for (int k = 0; k < excess; k++) {
            res->asymptote_angles_deg[k] = ((2.0 * (double)k + 1.0) * 180.0) / (double)excess;
        }
    }

    // 4. Varredura de ganho K para tracar os ramos
    res->steps = (LocusStep*) calloc(num_steps, sizeof(LocusStep));
    if (res->steps == NULL) {
        rlocus_free(res);
        return NULL;
    }

    double dk = (k_max - k_min) / (double)(num_steps - 1);

    for (int s = 0; s < num_steps; s++) {
        double K = k_min + (double)s * dk;
        res->steps[s].K = K;
        res->steps[s].roots = (double complex*) malloc(res->num_poles * sizeof(double complex));
        if (res->steps[s].roots == NULL) {
            rlocus_free(res);
            return NULL;
        }

        // Se K == 0 e o sistema e estritamente proprio, as raizes sao os proprios polos
        if (fabs(K) < 1e-15 && res->num_poles >= res->num_zeros) {
            memcpy(res->steps[s].roots, res->open_loop_poles,
                   res->num_poles * sizeof(double complex));
            continue;
        }

        Polynomial *char_poly = poly_add_scaled(D, N, K);
        if (char_poly == NULL) {
            rlocus_free(res);
            return NULL;
        }

        const double complex *guess = (s > 0) ? res->steps[s - 1].roots : NULL;
        int status = solver_find_roots(char_poly, res->steps[s].roots, guess);
        poly_free(char_poly);

        if (status != 0) {
            rlocus_free(res);
            return NULL;
        }
    }

    return res;
}

void rlocus_free(RootLocusResult *res) {
    if (res == NULL) {
        return;
    }

    free(res->open_loop_poles);
    free(res->open_loop_zeros);
    free(res->asymptote_angles_deg);

    if (res->steps != NULL) {
        for (int i = 0; i < res->num_steps; i++) {
            free(res->steps[i].roots);
        }
        free(res->steps);
    }

    free(res);
}