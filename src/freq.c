#include "freq.h"
#include <complex.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void eval_poly_jw(const double *c, int deg, double w, double *out_re, double *out_im) {
    double re = c[deg];
    double im = 0.0;
    for (int i = deg - 1; i >= 0; --i) {
        double next_re = -im * w + c[i];
        double next_im = re * w;
        re = next_re;
        im = next_im;
    }
    *out_re = re;
    *out_im = im;
}

static double wrap_deg_180(double deg) {
    while (deg > 180.0) deg -= 360.0;
    while (deg <= -180.0) deg += 360.0;
    return deg;
}

/* Encontra raizes de D(s) via metodo de Aberth-Ehrlich em C99 para contar polos P no SPD */
static int find_poly_roots_c99(const double *c, int deg, double complex *roots_out) {
    while (deg > 0 && fabs(c[deg]) <= 1e-13) {
        deg--;
    }
    if (deg <= 0) return 0;

    int zero_count = 0;
    while (zero_count < deg && fabs(c[zero_count]) <= 1e-13) {
        roots_out[zero_count] = 0.0 + 0.0 * I;
        zero_count++;
    }

    int m = deg - zero_count;
    if (m <= 0) return zero_count;

    const double *p = c + zero_count;
    double lead = p[m];

    double radius = 1.0;
    for (int k = 0; k < m; ++k) {
        double ratio = fabs(p[k] / lead);
        if (ratio > 0.0) {
            double cand = 1.0 + pow(ratio, 1.0 / (double)(m - k));
            if (cand > radius) radius = cand;
        }
    }

    double complex z[32];
    if (m > 32) m = 32;

    for (int k = 0; k < m; ++k) {
        double ang = (2.0 * M_PI * (double)k) / (double)m + 0.37;
        z[k] = radius * (cos(ang) + I * sin(ang));
    }

    for (int iter = 0; iter < 200; ++iter) {
        double max_step = 0.0;
        for (int k = 0; k < m; ++k) {
            double complex zk = z[k];
            double complex pv = p[m];
            double complex dpv = 0.0 + 0.0 * I;
            for (int j = m - 1; j >= 0; --j) {
                dpv = dpv * zk + pv;
                pv = pv * zk + p[j];
            }
            if (cabs(pv) < 1e-13 || cabs(dpv) < 1e-15) continue;

            double complex newton = pv / dpv;
            double complex sum_inv = 0.0 + 0.0 * I;
            for (int j = 0; j < m; ++j) {
                if (j == k) continue;
                double complex diff = zk - z[j];
                if (cabs(diff) > 1e-15) {
                    sum_inv += 1.0 / diff;
                }
            }
            double complex denom = 1.0 - newton * sum_inv;
            double complex step = (cabs(denom) > 1e-15) ? (newton / denom) : newton;
            z[k] -= step;
            double s_abs = cabs(step);
            if (s_abs > max_step) max_step = s_abs;
        }
        if (max_step < 1e-12) break;
    }

    for (int k = 0; k < m; ++k) {
        roots_out[zero_count + k] = z[k];
    }
    return zero_count + m;
}

int freq_compute(
    const double *num, int num_deg,
    const double *den, int den_deg,
    double k_op,
    FreqResult *out
) {
    if (!num || !den || !out || den_deg < 1) return -1;
    memset(out, 0, sizeof(*out));

    double complex roots[32];
    int n_roots = find_poly_roots_c99(den, den_deg, roots);
    for (int i = 0; i < n_roots; ++i) {
        if (creal(roots[i]) > 1e-6) {
            out->open_loop_rhp_poles++;
        }
    }

    int q = 0;
    while (q <= den_deg && fabs(den[q]) <= 1e-12) {
        q++;
    }
    out->origin_poles = q;

    double w_min = (q > 0) ? 1e-3 : 1e-2;
    double w_max = 1e3;

    for (int i = 0; i < n_roots; ++i) {
        double mag_r = cabs(roots[i]);
        if (mag_r > 1e-4) {
            if (0.01 * mag_r < w_min) w_min = 0.01 * mag_r;
            if (100.0 * mag_r > w_max) w_max = 100.0 * mag_r;
        }
    }
    if (w_min < 1e-4) w_min = 1e-4;
    if (w_max > 1e5) w_max = 1e5;

    int n_pts = FREQ_MAX_POINTS;
    out->count = n_pts;
    double log_min = log10(w_min);
    double log_max = log10(w_max);

    double k_eff = 0.0;
    if (q <= den_deg && fabs(den[q]) > 1e-12) {
        k_eff = k_op * (num[0] / den[q]);
    }
    double theta_prev = 0.0;
    double delta_theta_pos = 0.0;
    if (q > 0) {
        double base_arg = (k_eff >= 0.0) ? 0.0 : -M_PI;
        theta_prev = base_arg - (double)q * (0.5 * M_PI);
    }

    double prev_phase = 0.0;
    double best_gm_dist = 1e30;
    double best_pm_dist = 1e30;

    for (int idx = 0; idx < n_pts; ++idx) {
        double frac = (double)idx / (double)(n_pts - 1);
        double w = pow(10.0, log_min + frac * (log_max - log_min));
        out->w[idx] = w;

        double n_re, n_im, d_re, d_im;
        eval_poly_jw(num, num_deg, w, &n_re, &n_im);
        eval_poly_jw(den, den_deg, w, &d_re, &d_im);

        double denom_sq = d_re * d_re + d_im * d_im;
        if (denom_sq < 1e-30) denom_sq = 1e-30;

        double l_re = k_op * (n_re * d_re + n_im * d_im) / denom_sq;
        double l_im = k_op * (n_im * d_re - n_re * d_im) / denom_sq;

        double mag = hypot(l_re, l_im);
        out->re[idx] = l_re;
        out->im[idx] = l_im;
        out->mag[idx] = mag;
        out->mag_db[idx] = 20.0 * log10((mag > 1e-15) ? mag : 1e-15);

        double raw_deg = atan2(l_im, l_re) * (180.0 / M_PI);
        if (idx == 0) {
            out->phase_deg[idx] = raw_deg;
        } else {
            double diff = raw_deg - prev_phase;
            while (diff > 180.0) diff -= 360.0;
            while (diff < -180.0) diff += 360.0;
            out->phase_deg[idx] = out->phase_deg[idx - 1] + diff;
        }
        prev_phase = raw_deg;

        double w_re = 1.0 + l_re;
        double w_im = l_im;
        double theta_cur = atan2(w_im, w_re);
        if (idx == 0 && q == 0) {
            theta_prev = theta_cur;
        } else {
            double dth = theta_cur - theta_prev;
            while (dth > M_PI) dth -= 2.0 * M_PI;
            while (dth < -M_PI) dth += 2.0 * M_PI;
            delta_theta_pos += dth;
            theta_prev = theta_cur;
        }

        if (idx > 0) {
            double m0 = out->mag[idx - 1] - 1.0;
            double m1 = mag - 1.0;
            if ((m0 <= 0.0 && m1 >= 0.0) || (m0 >= 0.0 && m1 <= 0.0)) {
                double alpha = (fabs(m1 - m0) > 1e-15) ? (-m0 / (m1 - m0)) : 0.0;
                double w_cross = out->w[idx - 1] + alpha * (w - out->w[idx - 1]);
                double ph_cross = out->phase_deg[idx - 1] + alpha * (out->phase_deg[idx] - out->phase_deg[idx - 1]);
                double pm = wrap_deg_180(180.0 + ph_cross);
                if (fabs(pm) < best_pm_dist) {
                    best_pm_dist = fabs(pm);
                    out->has_pm = 1;
                    out->w_gc = w_cross;
                    out->pm_deg = pm;
                }
            }

            double im0 = out->im[idx - 1];
            double im1 = l_im;
            if ((im0 <= 0.0 && im1 >= 0.0) || (im0 >= 0.0 && im1 <= 0.0)) {
                double alpha = (fabs(im1 - im0) > 1e-15) ? (-im0 / (im1 - im0)) : 0.0;
                double re_cross = out->re[idx - 1] + alpha * (l_re - out->re[idx - 1]);
                double w_cross = out->w[idx - 1] + alpha * (w - out->w[idx - 1]);
                if (re_cross < -1e-9) {
                    double dist_to_crit = fabs(re_cross + 1.0);
                    if (dist_to_crit < best_gm_dist) {
                        best_gm_dist = dist_to_crit;
                        out->has_gm = 1;
                        out->w_pc = w_cross;
                        out->gm_linear = 1.0 / fabs(re_cross);
                        out->gm_db = -20.0 * log10(fabs(re_cross));
                    }
                }
            }
        }
    }

    double inf_re = (num_deg == den_deg) ? (1.0 + k_op * (num[num_deg] / den[den_deg])) : 1.0;
    double theta_inf = atan2(0.0, inf_re);
    double dth_inf = theta_inf - theta_prev;
    while (dth_inf > M_PI) dth_inf -= 2.0 * M_PI;
    while (dth_inf < -M_PI) dth_inf += 2.0 * M_PI;
    delta_theta_pos += dth_inf;

    double n_est = 0.5 * (double)q - (delta_theta_pos / M_PI);
    out->encirclements_cw = (int)llround(n_est);
    out->closed_loop_rhp_poles = out->encirclements_cw + out->open_loop_rhp_poles;

    return 0;
}

static void print_clamped(FILE *fp, double v, double limit) {
    if (!isfinite(v)) {
        fprintf(fp, "0.0");
        return;
    }
    if (v > limit) v = limit;
    if (v < -limit) v = -limit;
    fprintf(fp, "%.8g", v);
}

void freq_write_json(FILE *fp, const FreqResult *res) {
    int i;
    fprintf(fp, "{\n");
    fprintf(fp, "      \"open_loop_rhp_poles\": %d,\n", res->open_loop_rhp_poles);
    fprintf(fp, "      \"origin_poles\": %d,\n", res->origin_poles);
    fprintf(fp, "      \"encirclements_cw\": %d,\n", res->encirclements_cw);
    fprintf(fp, "      \"closed_loop_rhp_poles\": %d,\n", res->closed_loop_rhp_poles);
    fprintf(fp, "      \"has_gm\": %s,\n", res->has_gm ? "true" : "false");
    fprintf(fp, "      \"gm_linear\": "); print_clamped(fp, res->gm_linear, 1e6); fprintf(fp, ",\n");
    fprintf(fp, "      \"gm_db\": "); print_clamped(fp, res->gm_db, 200.0); fprintf(fp, ",\n");
    fprintf(fp, "      \"w_pc\": "); print_clamped(fp, res->w_pc, 1e6); fprintf(fp, ",\n");
    fprintf(fp, "      \"has_pm\": %s,\n", res->has_pm ? "true" : "false");
    fprintf(fp, "      \"pm_deg\": "); print_clamped(fp, res->pm_deg, 360.0); fprintf(fp, ",\n");
    fprintf(fp, "      \"w_gc\": "); print_clamped(fp, res->w_gc, 1e6); fprintf(fp, ",\n");

    fprintf(fp, "      \"w\": [");
    for (i = 0; i < res->count; ++i) {
        if (i > 0) fprintf(fp, ", ");
        print_clamped(fp, res->w[i], 1e7);
    }
    fprintf(fp, "],\n");

    fprintf(fp, "      \"re\": [");
    for (i = 0; i < res->count; ++i) {
        if (i > 0) fprintf(fp, ", ");
        print_clamped(fp, res->re[i], 1e4);
    }
    fprintf(fp, "],\n");

    fprintf(fp, "      \"im\": [");
    for (i = 0; i < res->count; ++i) {
        if (i > 0) fprintf(fp, ", ");
        print_clamped(fp, res->im[i], 1e4);
    }
    fprintf(fp, "],\n");

    fprintf(fp, "      \"mag_db\": [");
    for (i = 0; i < res->count; ++i) {
        if (i > 0) fprintf(fp, ", ");
        print_clamped(fp, res->mag_db[i], 200.0);
    }
    fprintf(fp, "],\n");

    fprintf(fp, "      \"phase_deg\": [");
    for (i = 0; i < res->count; ++i) {
        if (i > 0) fprintf(fp, ", ");
        print_clamped(fp, res->phase_deg[i], 1e4);
    }
    fprintf(fp, "]\n");
    fprintf(fp, "    }");
}