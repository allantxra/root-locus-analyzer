#include "timedomain.h"
#include "solver.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

#define PI 3.14159265358979323846
#define DIVERGENCE_LIMIT 1e6

// Calcula dxdt = A*x + B*u na Forma Canonica Controlavel
static void state_derivative(int n, const double *a_bar, const double *x, double u, double *dxdt) {
    for (int i = 0; i < n - 1; i++) {
        dxdt[i] = x[i + 1];
    }
    double last = u;
    for (int i = 0; i < n; i++) {
        last -= a_bar[i] * x[i];
    }
    dxdt[n - 1] = last;
}

// Calcula y = C*x + D*u
static double state_output(int n, const double *b_tilde, double d_ss, const double *x, double u) {
    double y = d_ss * u;
    for (int i = 0; i < n; i++) {
        y += b_tilde[i] * x[i];
    }
    return y;
}

// Executa um passo de integracao Runge-Kutta de 4a Ordem (RK4)
static void rk4_step(int n, const double *a_bar, double *x, double u, double dt,
                     double *k1, double *k2, double *k3, double *k4, double *x_tmp) {
    state_derivative(n, a_bar, x, u, k1);

    for (int i = 0; i < n; i++) {
        x_tmp[i] = x[i] + 0.5 * dt * k1[i];
    }
    state_derivative(n, a_bar, x_tmp, u, k2);

    for (int i = 0; i < n; i++) {
        x_tmp[i] = x[i] + 0.5 * dt * k2[i];
    }
    state_derivative(n, a_bar, x_tmp, u, k3);

    for (int i = 0; i < n; i++) {
        x_tmp[i] = x[i] + dt * k3[i];
    }
    state_derivative(n, a_bar, x_tmp, u, k4);

    for (int i = 0; i < n; i++) {
        x[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
}

static void compute_metrics(StepResponseResult *res, double exact_dc_gain, int has_dc_gain) {
    int count = res->num_points;
    if (count < 2) {
        return;
    }

    // Busca pico global na janela simulada
    double max_val = res->y[0];
    double max_t = res->t[0];
    for (int i = 1; i < count; i++) {
        if (res->y[i] > max_val) {
            max_val = res->y[i];
            max_t = res->t[i];
        }
    }
    res->peak_value = max_val;
    res->peak_time = max_t;

    if (res->regime != REGIME_STABLE) {
        res->steady_state = 0.0;
        res->steady_state_error = 0.0;
        res->overshoot_pct = 0.0;
        res->rise_time = 0.0;
        res->settling_time = 0.0;
        return;
    }

    double y_inf = has_dc_gain ? exact_dc_gain : res->y[count - 1];
    res->steady_state = y_inf;
    res->steady_state_error = 1.0 - y_inf;

    // Maximo sobressinal Mp (%)
    if (fabs(y_inf) > 1e-9 && max_val > y_inf) {
        res->overshoot_pct = ((max_val - y_inf) / fabs(y_inf)) * 100.0;
    } else {
        res->overshoot_pct = 0.0;
    }

    // Tempo de subida (10% a 90% de y_inf)
    if (y_inf > 1e-9) {
        double y10 = 0.1 * y_inf;
        double y90 = 0.9 * y_inf;
        double t10 = -1.0;
        double t90 = -1.0;

        for (int i = 0; i < count; i++) {
            if (t10 < 0.0 && res->y[i] >= y10) {
                t10 = res->t[i];
            }
            if (t90 < 0.0 && res->y[i] >= y90) {
                t90 = res->t[i];
                break;
            }
        }
        res->rise_time = (t10 >= 0.0 && t90 >= t10) ? (t90 - t10) : 0.0;
    }

    // Tempo de acomodacao (criterio de 2% em torno de y_inf)
    double band = 0.02 * fabs(y_inf);
    if (band < 1e-9) {
        band = 0.02;
    }

    res->settling_time = res->t[count - 1];
    for (int i = count - 1; i >= 0; i--) {
        if (fabs(res->y[i] - y_inf) > band) {
            int settle_idx = (i + 1 < count) ? (i + 1) : i;
            res->settling_time = res->t[settle_idx];
            break;
        }
        if (i == 0) {
            res->settling_time = 0.0;
        }
    }
}

StepResponseResult* timedomain_simulate_step(const Polynomial *N,
                                             const Polynomial *D,
                                             double K,
                                             double t_max,
                                             int num_points) {
    if (N == NULL || D == NULL || D->degree <= 0 || num_points < 10) {
        return NULL;
    }

    // Apenas funcoes proprias (grau do numerador <= grau do denominador)
    if (N->degree > D->degree) {
        return NULL;
    }

    Polynomial *P_cl = poly_add_scaled(D, N, K);
    if (P_cl == NULL || P_cl->degree <= 0) {
        poly_free(P_cl);
        return NULL;
    }

    int n = P_cl->degree;
    double an = P_cl->coeffs[n];
    if (fabs(an) < 1e-15) {
        poly_free(P_cl);
        return NULL;
    }

    // Analisa polos de malha fechada para determinar estabilidade e escala de tempo
    double complex *cl_poles = (double complex*) malloc(n * sizeof(double complex));
    if (cl_poles == NULL) {
        poly_free(P_cl);
        return NULL;
    }
    if (solver_find_roots(P_cl, cl_poles, NULL) != 0) {
        free(cl_poles);
        poly_free(P_cl);
        return NULL;
    }

    StabilityRegime regime = REGIME_STABLE;
    double min_sigma = 1e9;
    double max_omega = 0.0;
    double max_pole_mag = 1.0;

    for (int i = 0; i < n; i++) {
        double re = creal(cl_poles[i]);
        double im = fabs(cimag(cl_poles[i]));
        double mag = cabs(cl_poles[i]);

        if (mag > max_pole_mag) {
            max_pole_mag = mag;
        }
        if (im > max_omega) {
            max_omega = im;
        }

        if (re > 1e-5) {
            regime = REGIME_UNSTABLE;
        } else if (re >= -1e-5 && regime != REGIME_UNSTABLE) {
            regime = REGIME_MARGINAL;
        }

        if (re < -1e-5 && fabs(re) < min_sigma) {
            min_sigma = fabs(re);
        }
    }
    free(cl_poles);

    // Define janela automatica de tempo caso t_max <= 0
    if (t_max <= 0.0) {
        if (regime == REGIME_STABLE && min_sigma < 1e8) {
            t_max = 6.5 / min_sigma;
        } else if (max_omega > 1e-3) {
            t_max = (10.0 * PI) / max_omega;
        } else {
            t_max = 10.0;
        }
        if (t_max < 1.0) t_max = 1.0;
        if (t_max > 150.0) t_max = 150.0;
    }

    // Monta vetores normalizados da Forma Canonica Controlavel
    double *a_bar = (double*) calloc(n, sizeof(double));
    double *b_bar = (double*) calloc(n + 1, sizeof(double));
    double *b_tilde = (double*) calloc(n, sizeof(double));
    if (a_bar == NULL || b_bar == NULL || b_tilde == NULL) {
        free(a_bar);
        free(b_bar);
        free(b_tilde);
        poly_free(P_cl);
        return NULL;
    }

    for (int i = 0; i < n; i++) {
        a_bar[i] = P_cl->coeffs[i] / an;
    }
    for (int i = 0; i <= N->degree && i <= n; i++) {
        b_bar[i] = (K * N->coeffs[i]) / an;
    }

    double d_ss = b_bar[n];
    for (int i = 0; i < n; i++) {
        b_tilde[i] = b_bar[i] - d_ss * a_bar[i];
    }

    int has_dc_gain = (fabs(a_bar[0]) > 1e-12);
    double exact_dc_gain = has_dc_gain ? (b_bar[0] / a_bar[0]) : 0.0;
    poly_free(P_cl);

    // Aloca estrutura de resultado e buffers de integracao
    StepResponseResult *res = (StepResponseResult*) calloc(1, sizeof(StepResponseResult));
    double *x = (double*) calloc(n, sizeof(double));
    double *k1 = (double*) malloc(n * sizeof(double));
    double *k2 = (double*) malloc(n * sizeof(double));
    double *k3 = (double*) malloc(n * sizeof(double));
    double *k4 = (double*) malloc(n * sizeof(double));
    double *x_tmp = (double*) malloc(n * sizeof(double));

    if (!res || !x || !k1 || !k2 || !k3 || !k4 || !x_tmp) {
        free(a_bar); free(b_bar); free(b_tilde);
        free(x); free(k1); free(k2); free(k3); free(k4); free(x_tmp);
        timedomain_free(res);
        return NULL;
    }

    res->K = K;
    res->regime = regime;
    res->t = (double*) malloc(num_points * sizeof(double));
    res->y = (double*) malloc(num_points * sizeof(double));
    if (!res->t || !res->y) {
        free(a_bar); free(b_bar); free(b_tilde);
        free(x); free(k1); free(k2); free(k3); free(k4); free(x_tmp);
        timedomain_free(res);
        return NULL;
    }

    double dt_sample = t_max / (double)(num_points - 1);
    double max_safe_dt = 0.04 / max_pole_mag;
    int substeps = (int)ceil(dt_sample / max_safe_dt);
    if (substeps < 1) substeps = 1;
    if (substeps > 200) substeps = 200;
    double dt_rk4 = dt_sample / (double)substeps;

    const double u_step = 1.0;
    int actual_points = 0;

    for (int i = 0; i < num_points; i++) {
        double current_t = (double)i * dt_sample;
        double current_y = state_output(n, b_tilde, d_ss, x, u_step);

        if (!isfinite(current_y) || fabs(current_y) > DIVERGENCE_LIMIT) {
            res->regime = REGIME_UNSTABLE;
            break;
        }

        res->t[i] = current_t;
        res->y[i] = current_y;
        actual_points++;

        if (i < num_points - 1) {
            for (int step = 0; step < substeps; step++) {
                rk4_step(n, a_bar, x, u_step, dt_rk4, k1, k2, k3, k4, x_tmp);
            }
        }
    }

    res->num_points = actual_points;
    compute_metrics(res, exact_dc_gain, has_dc_gain);

    free(a_bar);
    free(b_bar);
    free(b_tilde);
    free(x);
    free(k1);
    free(k2);
    free(k3);
    free(k4);
    free(x_tmp);

    return res;
}

void timedomain_free(StepResponseResult *res) {
    if (res == NULL) {
        return;
    }
    free(res->t);
    free(res->y);
    free(res);
}