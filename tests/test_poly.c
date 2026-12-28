#include "poly.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-9

int approx_equal(double a, double b) {
    return fabs(a - b) < TOL;
}

int main(void) {
    printf("=== Iniciando Testes Unitarios: Camada 1 (Polinomios) ===\n");

    // 1. Teste de normalizacao de grau: 0*s^3 + 1*s^2 + 3*s + 2 -> grau 2
    double raw_coeffs[] = {2.0, 3.0, 1.0, 0.0};
    Polynomial *p_norm = poly_create(3, raw_coeffs);
    assert(p_norm != NULL);
    assert(p_norm->degree == 2);
    assert(approx_equal(p_norm->coeffs[2], 1.0));
    poly_free(p_norm);
    printf("[OK] Normalizacao de grau\n");

    // 2. Teste da equacao caracteristica: D(s) + K * N(s)
    // D(s) = s^3 + 3s^2 + 2s + 0  -> {0, 2, 3, 1}
    // N(s) = s + 3                -> {3, 1}
    double d_coeffs[] = {0.0, 2.0, 3.0, 1.0};
    double n_coeffs[] = {3.0, 1.0};
    Polynomial *D = poly_create(3, d_coeffs);
    Polynomial *N = poly_create(1, n_coeffs);

    double K = 5.0;
    Polynomial *P = poly_add_scaled(D, N, K); // Esperado: s^3 + 3s^2 + 7s + 15
    assert(P != NULL);
    assert(P->degree == 3);
    assert(approx_equal(P->coeffs[0], 15.0));
    assert(approx_equal(P->coeffs[1], 7.0));
    assert(approx_equal(P->coeffs[2], 3.0));
    assert(approx_equal(P->coeffs[3], 1.0));
    printf("[OK] Equacao caracteristica D(s) + K*N(s)\n");

    // 3. Teste de derivada: P'(s) = 3s^2 + 6s + 7
    Polynomial *dP = poly_derivative(P);
    assert(dP != NULL);
    assert(dP->degree == 2);
    assert(approx_equal(dP->coeffs[0], 7.0));
    assert(approx_equal(dP->coeffs[1], 6.0));
    assert(approx_equal(dP->coeffs[2], 3.0));
    printf("[OK] Derivada polinomial P'(s)\n");

    // 4. Teste de avaliacao complexa (Horner) em s = -1 + 2j
    // (-1+2j)^3 + 3(-1+2j)^2 + 7(-1+2j) + 15
    // = (11 - 2j) + 3(-3 - 4j) + (-7 + 14j) + 15 = 10 + 0j
    double complex s = -1.0 + 2.0 * I;
    double complex val = poly_eval(P, s);
    assert(approx_equal(creal(val), 10.0));
    assert(approx_equal(cimag(val), 0.0));
    printf("[OK] Avaliacao no plano complexo via Horner (P(-1+2j) = %.2f + %.2fj)\n",
           creal(val), cimag(val));

    // Limpeza de memoria
    poly_free(D);
    poly_free(N);
    poly_free(P);
    poly_free(dP);

    printf("=== Todos os testes da Camada 1 passaram com sucesso! ===\n");
    return 0;
}