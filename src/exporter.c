#include "exporter.h"
#include <stdio.h>
#include <math.h>

static double clean_zero(double val) {
    return (fabs(val) < 1e-14) ? 0.0 : val;
}

static const char* regime_to_str(StabilityRegime regime) {
    switch (regime) {
        case REGIME_STABLE:   return "stable";
        case REGIME_MARGINAL: return "marginal";
        case REGIME_UNSTABLE: return "unstable";
        default:              return "unknown";
    }
}

static void write_complex_array(FILE *fp, const double complex *arr, int count, int indent) {
    fprintf(fp, "[\n");
    for (int i = 0; i < count; i++) {
        double re = clean_zero(creal(arr[i]));
        double im = clean_zero(cimag(arr[i]));
        fprintf(fp, "%*s{\"re\": %.8f, \"im\": %.8f}%s\n",
                indent + 2, "", re, im, (i < count - 1) ? "," : "");
    }
    fprintf(fp, "%*s]", indent, "");
}

static void write_double_array(FILE *fp, const double *arr, int count) {
    fprintf(fp, "[");
    for (int i = 0; i < count; i++) {
        fprintf(fp, "%.6f%s", clean_zero(arr[i]), (i < count - 1) ? ", " : "");
    }
    fprintf(fp, "]");
}

int exporter_save_json(const RootLocusResult *rlocus_res,
                       const StepResponseResult *step_res,
                       const RouthResult *routh_res,
                       const FreqResult *freq_res,
                       const char *filepath) {
    int has_stability = (routh_res != NULL && freq_res != NULL);

    if ((rlocus_res == NULL && step_res == NULL && !has_stability) || filepath == NULL) {
        return -1;
    }

    FILE *fp = fopen(filepath, "w");
    if (fp == NULL) {
        return -1;
    }

    fprintf(fp, "{\n");

    if (rlocus_res != NULL) {
        int has_after_rlocus = (step_res != NULL) || has_stability;

        fprintf(fp, "  \"open_loop\": {\n");
        fprintf(fp, "    \"poles\": ");
        write_complex_array(fp, rlocus_res->open_loop_poles, rlocus_res->num_poles, 4);
        fprintf(fp, ",\n");

        fprintf(fp, "    \"zeros\": ");
        if (rlocus_res->num_zeros > 0 && rlocus_res->open_loop_zeros != NULL) {
            write_complex_array(fp, rlocus_res->open_loop_zeros, rlocus_res->num_zeros, 4);
        } else {
            fprintf(fp, "[]");
        }
        fprintf(fp, "\n  },\n");

        fprintf(fp, "  \"asymptotes\": {\n");
        fprintf(fp, "    \"centroid\": %.8f,\n", clean_zero(rlocus_res->centroid));
        fprintf(fp, "    \"angles_deg\": [");
        for (int i = 0; i < rlocus_res->num_asymptotes; i++) {
            fprintf(fp, "%.4f%s",
                    clean_zero(rlocus_res->asymptote_angles_deg[i]),
                    (i < rlocus_res->num_asymptotes - 1) ? ", " : "");
        }
        fprintf(fp, "]\n  },\n");

        fprintf(fp, "  \"loci\": [\n");
        for (int s = 0; s < rlocus_res->num_steps; s++) {
            fprintf(fp, "    {\n");
            fprintf(fp, "      \"K\": %.8f,\n", clean_zero(rlocus_res->steps[s].K));
            fprintf(fp, "      \"roots\": ");
            write_complex_array(fp, rlocus_res->steps[s].roots, rlocus_res->num_poles, 6);
            fprintf(fp, "\n    }%s\n", (s < rlocus_res->num_steps - 1) ? "," : "");
        }
        fprintf(fp, "  ]%s\n", has_after_rlocus ? "," : "");
    }

    if (step_res != NULL) {
        fprintf(fp, "  \"step_response\": {\n");
        fprintf(fp, "    \"K\": %.8f,\n", clean_zero(step_res->K));
        fprintf(fp, "    \"regime\": \"%s\",\n", regime_to_str(step_res->regime));
        fprintf(fp, "    \"metrics\": {\n");
        fprintf(fp, "      \"steady_state\": %.6f,\n", clean_zero(step_res->steady_state));
        fprintf(fp, "      \"steady_state_error\": %.6f,\n", clean_zero(step_res->steady_state_error));
        fprintf(fp, "      \"peak_value\": %.6f,\n", clean_zero(step_res->peak_value));
        fprintf(fp, "      \"peak_time\": %.6f,\n", clean_zero(step_res->peak_time));
        fprintf(fp, "      \"overshoot_pct\": %.4f,\n", clean_zero(step_res->overshoot_pct));
        fprintf(fp, "      \"rise_time\": %.6f,\n", clean_zero(step_res->rise_time));
        fprintf(fp, "      \"settling_time\": %.6f\n", clean_zero(step_res->settling_time));
        fprintf(fp, "    },\n");

        fprintf(fp, "    \"t\": ");
        write_double_array(fp, step_res->t, step_res->num_points);
        fprintf(fp, ",\n");

        fprintf(fp, "    \"y\": ");
        write_double_array(fp, step_res->y, step_res->num_points);
        fprintf(fp, "\n  }%s\n", has_stability ? "," : "");
    }

    if (has_stability) {
        fprintf(fp, "  \"stability\": {\n    \"routh\": ");
        routh_write_json(fp, routh_res);
        fprintf(fp, ",\n    \"freq\": ");
        freq_write_json(fp, freq_res);
        fprintf(fp, "\n  }\n");
    }

    fprintf(fp, "}\n");
    fclose(fp);
    return 0;
}