#ifndef POLY_H
#define POLY_H

#include <complex.h>
#include <stddef.h>

typedef struct {
    int degree;
    double *coeffs;
} Polynomial;

Polynomial* poly_create(int degree, const double *coeffs);
Polynomial* poly_clone(const Polynomial *p);
void poly_free(Polynomial *p);

Polynomial* poly_add_scaled(const Polynomial *D, const Polynomial *N, double K);
Polynomial* poly_derivative(const Polynomial *p);
double complex poly_eval(const Polynomial *p, double complex s);

#endif