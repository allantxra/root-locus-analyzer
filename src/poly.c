#include "poly.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define EPSILON 1e-12

Polynomial* poly_create(int degree, const double *coeffs) {
    if (degree < 0 || coeffs == NULL) {
        return NULL;
    }

    // Remove zeros à esquerda (termos de maior grau nulos)
    while (degree > 0 && fabs(coeffs[degree]) < EPSILON) {
        degree--;
    }

    Polynomial *p = (Polynomial*) malloc(sizeof(Polynomial));
    if (p == NULL) {
        return NULL;
    }

    p->degree = degree;
    p->coeffs = (double*) malloc((degree + 1) * sizeof(double));
    if (p->coeffs == NULL) {
        free(p);
        return NULL;
    }

    memcpy(p->coeffs, coeffs, (degree + 1) * sizeof(double));
    return p;
}

Polynomial* poly_clone(const Polynomial *p) {
    if (p == NULL) {
        return NULL;
    }
    return poly_create(p->degree, p->coeffs);
}

void poly_free(Polynomial *p) {
    if (p != NULL) {
        free(p->coeffs);
        free(p);
    }
}

Polynomial* poly_add_scaled(const Polynomial *D, const Polynomial *N, double K) {
    if (D == NULL || N == NULL) {
        return NULL;
    }

    int max_deg = (D->degree > N->degree) ? D->degree : N->degree;
    double *sum_coeffs = (double*) calloc(max_deg + 1, sizeof(double));
    if (sum_coeffs == NULL) {
        return NULL;
    }

    for (int i = 0; i <= D->degree; i++) {
        sum_coeffs[i] += D->coeffs[i];
    }
    for (int i = 0; i <= N->degree; i++) {
        sum_coeffs[i] += K * N->coeffs[i];
    }

    Polynomial *result = poly_create(max_deg, sum_coeffs);
    free(sum_coeffs);
    return result;
}

Polynomial* poly_derivative(const Polynomial *p) {
    if (p == NULL) {
        return NULL;
    }

    if (p->degree == 0) {
        double zero = 0.0;
        return poly_create(0, &zero);
    }

    int new_deg = p->degree - 1;
    double *d_coeffs = (double*) malloc((new_deg + 1) * sizeof(double));
    if (d_coeffs == NULL) {
        return NULL;
    }

    for (int i = 1; i <= p->degree; i++) {
        d_coeffs[i - 1] = i * p->coeffs[i];
    }

    Polynomial *deriv = poly_create(new_deg, d_coeffs);
    free(d_coeffs);
    return deriv;
}

double complex poly_eval(const Polynomial *p, double complex s) {
    if (p == NULL) {
        return 0.0 + 0.0 * I;
    }

    // Método de Horner: avalia P(s) com estabilidade numérica e O(n) operações
    double complex result = p->coeffs[p->degree];
    for (int i = p->degree - 1; i >= 0; i--) {
        result = result * s + p->coeffs[i];
    }
    return result;
}