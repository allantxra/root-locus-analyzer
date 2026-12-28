#ifndef SOLVER_H
#define SOLVER_H

#include "poly.h"
#include <complex.h>

// Encontra todas as raizes complexas de P(s) = 0 pelo metodo de Durand-Kerner.
// - p: polinomio de grau n >= 1
// - roots_out: array pre-alocado de tamanho p->degree para armazenar as raizes
// - initial_guess: array opcional de tamanho p->degree (use NULL para chute automatico)
// Retorna 0 em caso de sucesso ou -1 se houver entrada invalida.
int solver_find_roots(const Polynomial *p,
                      double complex *roots_out,
                      const double complex *initial_guess);

#endif