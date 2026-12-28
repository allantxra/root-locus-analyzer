#ifndef TIMEDOMAIN_H
#define TIMEDOMAIN_H

#include "poly.h"

typedef enum {
    REGIME_STABLE = 0,
    REGIME_MARGINAL = 1,
    REGIME_UNSTABLE = 2
} StabilityRegime;

typedef struct {
    double K;
    StabilityRegime regime;

    // Vetores da curva y(t)
    int num_points;
    double *t;
    double *y;

    // Metricas de desempenho temporal (validas quando regime == REGIME_STABLE)
    double steady_state;       // Valor final y_inf
    double steady_state_error; // Erro estacionario (1.0 - y_inf)
    double peak_value;         // Valor de pico y_max
    double peak_time;          // Tempo de pico t_p (s)
    double overshoot_pct;      // Maximo sobressinal Mp (%)
    double rise_time;          // Tempo de subida tr (10% a 90%, em s)
    double settling_time;      // Tempo de acomodacao ts (criterio de 2%, em s)
} StepResponseResult;

// Simula a resposta ao degrau unitario da malha fechada T(s) = K*N(s) / (D(s) + K*N(s)).
// - t_max: tempo total de simulacao em segundos (use <= 0.0 para calculo automatico)
// - num_points: quantidade de amostras na curva de saida (ex: 400)
StepResponseResult* timedomain_simulate_step(const Polynomial *N,
                                             const Polynomial *D,
                                             double K,
                                             double t_max,
                                             int num_points);

// Libera toda a memoria alocada na estrutura StepResponseResult
void timedomain_free(StepResponseResult *res);

#endif