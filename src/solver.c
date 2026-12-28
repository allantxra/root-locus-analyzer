#include "solver.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define MAX_ITER 500
#define ROOT_TOL 1e-12

int solver_find_roots(const Polynomial *p,
                      double complex *roots_out,
                      const double complex *initial_guess) {
    if (p == NULL || roots_out == NULL || p->degree <= 0) {
        return -1;
    }

    int n = p->degree;
    double an = p->coeffs[n];
    if (fabs(an) < 1e-15) {
        return -1;
    }

    // Caso trivial de 1o grau: a1*s + a0 = 0
    if (n == 1) {
        roots_out[0] = (-p->coeffs[0] / an) + 0.0 * I;
        return 0;
    }

    // 1. Inicializacao dos chutes iniciais
    if (initial_guess != NULL) {
        memcpy(roots_out, initial_guess, n * sizeof(double complex));

        // Perturbacao anti-colisao para pontos de breakaway (raizes coincidentes)
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (cabs(roots_out[i] - roots_out[j]) < 1e-7) {
                    double angle = (double)(i + 1) * 1.1;
                    roots_out[i] += 1e-4 * (cos(angle) + I * sin(angle));
                }
            }
        }
    } else {
        // Distribuicao assimetrica em circunferencia (evita simetrias nos eixos)
        double radius = 1.0 + pow(fabs(p->coeffs[0] / an), 1.0 / (double)n);
        for (int i = 0; i < n; i++) {
            double angle = (2.0 * PI * (double)i) / (double)n + 0.13579;
            roots_out[i] = radius * (cos(angle) + I * sin(angle));
        }
    }

    // 2. Iteracoes de Durand-Kerner (atualizacao estilo Gauss-Seidel)
    for (int iter = 0; iter < MAX_ITER; iter++) {
        double max_step = 0.0;

        for (int i = 0; i < n; i++) {
            double complex denom = 1.0 + 0.0 * I;
            for (int j = 0; j < n; j++) {
                if (i != j) {
                    denom *= (roots_out[i] - roots_out[j]);
                }
            }

            if (cabs(denom) < 1e-15) {
                roots_out[i] += 1e-6 + 1e-6 * I;
                continue;
            }

            // Avalia o polinomio monico P(z)/a_n
            double complex pz = poly_eval(p, roots_out[i]) / an;
            double complex delta = pz / denom;
            roots_out[i] -= delta;

            double step = cabs(delta);
            if (step > max_step) {
                max_step = step;
            }
        }

        if (max_step < ROOT_TOL) {
            break;
        }
    }

    return 0;
}