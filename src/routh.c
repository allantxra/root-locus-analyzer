#include "routh.h"
#include <math.h>
#include <string.h>

#define ROUTH_EPS 1e-6
#define ROUTH_TOL 1e-11

static int build_table_only(const double *poly, int deg, RouthResult *res) {
    int r, j;
    memset(res, 0, sizeof(*res));
    res->degree = deg;
    res->rows = deg + 1;
    res->cols = (deg / 2) + 1;

    for (r = 0; r <= deg; ++r) {
        res->char_poly[r] = poly[r];
    }

    /* Normaliza se o coeficiente lider for negativo (nao altera raizes) */
    if (res->char_poly[deg] < 0.0) {
        res->normalized = 1;
        for (r = 0; r <= deg; ++r) {
            res->char_poly[r] = -res->char_poly[r];
        }
    }

    if (fabs(res->char_poly[0]) <= ROUTH_TOL) {
        res->has_origin_pole = 1;
    }

    /* Linha 0 (s^n) e Linha 1 (s^(n-1)) */
    for (j = 0; j < res->cols; ++j) {
        int idx0 = deg - 2 * j;
        int idx1 = deg - 1 - 2 * j;
        res->table[0][j] = (idx0 >= 0) ? res->char_poly[idx0] : 0.0;
        res->table[1][j] = (idx1 >= 0) ? res->char_poly[idx1] : 0.0;
    }

    for (r = 2; r < res->rows; ++r) {
        double max_abs = 0.0;
        for (j = 0; j < res->cols; ++j) {
            double v = fabs(res->table[r - 1][j]);
            if (v > max_abs) max_abs = v;
        }

        /* Caso Especial 2: Linha inteira zerada -> Polinomio Auxiliar A(s) */
        if (max_abs <= ROUTH_TOL) {
            int aux_deg = deg - (r - 2);
            res->aux_used = 1;
            res->aux_row = r - 1;
            res->aux_degree = aux_deg;

            for (j = 0; j <= aux_deg; ++j) {
                res->aux_poly[j] = 0.0;
            }
            for (j = 0; j < res->cols; ++j) {
                int p_deg = aux_deg - 2 * j;
                if (p_deg >= 0) {
                    res->aux_poly[p_deg] = res->table[r - 2][j];
                    res->table[r - 1][j] = (p_deg > 0) ? (res->table[r - 2][j] * (double)p_deg) : 0.0;
                }
            }
            if (fabs(res->table[r - 1][0]) <= ROUTH_TOL) {
                res->table[r - 1][0] = ROUTH_EPS;
            }
        }
        /* Caso Especial 1: Zero isolado na primeira coluna -> Perturbacao epsilon */
        else if (fabs(res->table[r - 1][0]) <= ROUTH_TOL) {
            res->epsilon_used = 1;
            res->epsilon_row = r - 1;
            res->table[r - 1][0] = ROUTH_EPS;
        }

        double pivot = res->table[r - 1][0];
        for (j = 0; j < res->cols - 1; ++j) {
            double a = res->table[r - 2][0];
            double b = res->table[r - 2][j + 1];
            double c = pivot;
            double d = res->table[r - 1][j + 1];
            res->table[r][j] = (c * b - a * d) / c;
        }
        res->table[r][res->cols - 1] = 0.0;
    }

    /* Contagem de trocas de sinal na primeira coluna */
    int prev_sign = 0;
    int changes = 0;
    for (r = 0; r < res->rows; ++r) {
        double v = res->table[r][0];
        if (fabs(v) <= ROUTH_TOL) continue;
        int sgn = (v > 0.0) ? 1 : -1;
        if (prev_sign != 0 && sgn != prev_sign) {
            changes++;
        }
        prev_sign = sgn;
    }

    res->sign_changes = changes;
    if (changes > 0) {
        res->is_stable = 0;
        res->is_marginal = 0;
    } else if (res->aux_used || res->has_origin_pole) {
        res->is_stable = 0;
        res->is_marginal = 1;
    } else {
        res->is_stable = 1;
        res->is_marginal = 0;
    }

    return 0;
}

static void build_cl_poly(
    const double *num, int num_deg,
    const double *den, int den_deg,
    double k, double *poly, int *out_deg
) {
    int deg = (den_deg > num_deg) ? den_deg : num_deg;
    int i;
    for (i = 0; i <= deg; ++i) {
        double dn = (i <= den_deg) ? den[i] : 0.0;
        double nm = (i <= num_deg) ? num[i] : 0.0;
        poly[i] = dn + k * nm;
    }
    while (deg > 1 && fabs(poly[deg]) <= ROUTH_TOL) {
        deg--;
    }
    *out_deg = deg;
}

int routh_compute(
    const double *num, int num_deg,
    const double *den, int den_deg,
    double k_op,
    double k_min, double k_max,
    RouthResult *out
) {
    double poly[ROUTH_MAX_DEG + 1];
    int deg = 0;

    if (!num || !den || !out) return -1;
    if (num_deg > ROUTH_MAX_DEG || den_deg > ROUTH_MAX_DEG) return -1;

    build_cl_poly(num, num_deg, den, den_deg, k_op, poly, &deg);
    build_table_only(poly, deg, out);

    /* Estima ganho critico K_crit por varredura + bissecao na faixa [k_min, k_max] */
    if (k_max > k_min) {
        int samples = 200;
        double step = (k_max - k_min) / (double)samples;
        RouthResult tmp;
        double tpoly[ROUTH_MAX_DEG + 1];
        int tdeg = 0;

        build_cl_poly(num, num_deg, den, den_deg, k_min, tpoly, &tdeg);
        build_table_only(tpoly, tdeg, &tmp);
        int prev_ok = (tmp.sign_changes == 0 && !tmp.has_origin_pole);

        for (int s = 1; s <= samples; ++s) {
            double k_cur = k_min + step * (double)s;
            build_cl_poly(num, num_deg, den, den_deg, k_cur, tpoly, &tdeg);
            build_table_only(tpoly, tdeg, &tmp);
            int cur_ok = (tmp.sign_changes == 0 && !tmp.has_origin_pole);

            if (cur_ok != prev_ok) {
                double lo = k_cur - step;
                double hi = k_cur;
                for (int it = 0; it < 32; ++it) {
                    double mid = 0.5 * (lo + hi);
                    build_cl_poly(num, num_deg, den, den_deg, mid, tpoly, &tdeg);
                    build_table_only(tpoly, tdeg, &tmp);
                    int mid_ok = (tmp.sign_changes == 0 && !tmp.has_origin_pole);
                    if (mid_ok == prev_ok) lo = mid;
                    else hi = mid;
                }
                out->has_k_crit = 1;
                out->k_crit = 0.5 * (lo + hi);
                break;
            }
            prev_ok = cur_ok;
        }
    }

    return 0;
}

static void print_safe_double(FILE *fp, double v) {
    if (isfinite(v)) fprintf(fp, "%.10g", v);
    else fprintf(fp, "0.0");
}

void routh_write_json(FILE *fp, const RouthResult *res) {
    int r, j;
    fprintf(fp, "{\n");
    fprintf(fp, "      \"degree\": %d,\n", res->degree);
    fprintf(fp, "      \"rows\": %d,\n", res->rows);
    fprintf(fp, "      \"cols\": %d,\n", res->cols);
    fprintf(fp, "      \"normalized\": %s,\n", res->normalized ? "true" : "false");
    fprintf(fp, "      \"sign_changes\": %d,\n", res->sign_changes);
    fprintf(fp, "      \"is_stable\": %s,\n", res->is_stable ? "true" : "false");
    fprintf(fp, "      \"is_marginal\": %s,\n", res->is_marginal ? "true" : "false");
    fprintf(fp, "      \"epsilon_used\": %s,\n", res->epsilon_used ? "true" : "false");
    fprintf(fp, "      \"epsilon_row\": %d,\n", res->epsilon_row);
    fprintf(fp, "      \"aux_used\": %s,\n", res->aux_used ? "true" : "false");
    fprintf(fp, "      \"aux_row\": %d,\n", res->aux_row);
    fprintf(fp, "      \"aux_degree\": %d,\n", res->aux_degree);
    fprintf(fp, "      \"has_origin_pole\": %s,\n", res->has_origin_pole ? "true" : "false");
    fprintf(fp, "      \"has_k_crit\": %s,\n", res->has_k_crit ? "true" : "false");
    fprintf(fp, "      \"k_crit\": ");
    print_safe_double(fp, res->k_crit);
    fprintf(fp, ",\n");

    fprintf(fp, "      \"char_poly\": [");
    for (r = 0; r <= res->degree; ++r) {
        if (r > 0) fprintf(fp, ", ");
        print_safe_double(fp, res->char_poly[r]);
    }
    fprintf(fp, "],\n");

    fprintf(fp, "      \"aux_poly\": [");
    for (r = 0; r <= res->aux_degree; ++r) {
        if (r > 0) fprintf(fp, ", ");
        print_safe_double(fp, res->aux_poly[r]);
    }
    fprintf(fp, "],\n");

    fprintf(fp, "      \"table\": [\n");
    for (r = 0; r < res->rows; ++r) {
        fprintf(fp, "        [");
        for (j = 0; j < res->cols; ++j) {
            if (j > 0) fprintf(fp, ", ");
            print_safe_double(fp, res->table[r][j]);
        }
        fprintf(fp, "]%s\n", (r + 1 < res->rows) ? "," : "");
    }
    fprintf(fp, "      ]\n");
    fprintf(fp, "    }");
}