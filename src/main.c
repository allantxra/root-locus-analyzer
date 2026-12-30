#include "poly.h"
#include "rlocus.h"
#include "timedomain.h"
#include "routh.h"
#include "freq.h"
#include "exporter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static Polynomial* parse_poly_csv(const char *csv) {
    if (csv == NULL || *csv == '\0') {
        return NULL;
    }

    int count = 1;
    for (const char *p = csv; *p != '\0'; p++) {
        if (*p == ',') {
            count++;
        }
    }

    char *copy = (char*) malloc(strlen(csv) + 1);
    double *coeffs = (double*) malloc(count * sizeof(double));
    if (copy == NULL || coeffs == NULL) {
        free(copy);
        free(coeffs);
        return NULL;
    }
    strcpy(copy, csv);

    int idx = 0;
    char *token = strtok(copy, ",");
    while (token != NULL && idx < count) {
        char *endptr = NULL;
        coeffs[idx] = strtod(token, &endptr);
        if (endptr == token) {
            free(copy);
            free(coeffs);
            return NULL;
        }
        idx++;
        token = strtok(NULL, ",");
    }

    Polynomial *poly = poly_create(idx - 1, coeffs);
    free(copy);
    free(coeffs);
    return poly;
}

static void print_usage(const char *prog_name) {
    printf("Uso: %s [opcoes]\n", prog_name);
    printf("Opcoes:\n");
    printf("  --num <csv>     Coeficientes do numerador N(s)   (padrao: \"1\")\n");
    printf("  --den <csv>     Coeficientes do denominador D(s) (padrao: \"0,8,6,1\")\n");
    printf("  --kmin <valor>  Ganho inicial K_min              (padrao: 0.0)\n");
    printf("  --kmax <valor>  Ganho final K_max                (padrao: 60.0)\n");
    printf("  --steps <int>   Numero de passos de K            (padrao: 500)\n");
    printf("  --kstep <valor> Ganho K para resposta ao degrau  (padrao: 10.0)\n");
    printf("  --tmax <valor>  Tempo final simulacao (0 = auto) (padrao: 0.0)\n");
    printf("  --step-only     Calcula apenas a resposta temporal (modo rapido)\n");
    printf("  --out <arquivo> Caminho do JSON de saida         (padrao: \"output.json\")\n");
}

int main(int argc, char *argv[]) {
    const char *num_str = "1";
    const char *den_str = "0,8,6,1";
    double k_min = 0.0;
    double k_max = 60.0;
    int steps = 500;
    double k_step = 10.0;
    double t_max = 0.0;
    int step_only = 0;
    const char *out_path = "output.json";

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            print_usage(argv[0]);
            return 0;
        } else if (strcmp(argv[i], "--num") == 0 && i + 1 < argc) {
            num_str = argv[++i];
        } else if (strcmp(argv[i], "--den") == 0 && i + 1 < argc) {
            den_str = argv[++i];
        } else if (strcmp(argv[i], "--kmin") == 0 && i + 1 < argc) {
            k_min = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--kmax") == 0 && i + 1 < argc) {
            k_max = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--steps") == 0 && i + 1 < argc) {
            steps = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--kstep") == 0 && i + 1 < argc) {
            k_step = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--tmax") == 0 && i + 1 < argc) {
            t_max = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--step-only") == 0) {
            step_only = 1;
        } else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) {
            out_path = argv[++i];
        } else {
            fprintf(stderr, "Argumento invalido ou incompleto: %s\n", argv[i]);
            print_usage(argv[0]);
            return 1;
        }
    }

    Polynomial *N = parse_poly_csv(num_str);
    Polynomial *D = parse_poly_csv(den_str);
    if (N == NULL || D == NULL) {
        fprintf(stderr, "Erro: polinomios invalidos.\n");
        poly_free(N);
        poly_free(D);
        return 1;
    }

    RootLocusResult *rlocus_res = NULL;
    if (!step_only) {
        rlocus_res = rlocus_compute(N, D, k_min, k_max, steps);
        if (rlocus_res == NULL) {
            fprintf(stderr, "Erro ao calcular o Lugar das Raizes.\n");
            poly_free(N);
            poly_free(D);
            return 1;
        }
    }

    // Simula resposta ao degrau (retorna NULL se o sistema for improprio, m > n)
    StepResponseResult *step_res = timedomain_simulate_step(N, D, k_step, t_max, 450);
    if (step_only && step_res == NULL) {
        fprintf(stderr, "Nao foi possivel simular a resposta temporal (verifique se grau(N) <= grau(D)).\n");
        poly_free(N);
        poly_free(D);
        return 1;
    }

    // Calcula tabela de Routh-Hurwitz e resposta em frequencia de Nyquist para K_step
    RouthResult routh_res;
    FreqResult freq_res;
    routh_compute(N->coeffs, N->degree, D->coeffs, D->degree, k_step, k_min, k_max, &routh_res);
    freq_compute(N->coeffs, N->degree, D->coeffs, D->degree, k_step, &freq_res);

    if (exporter_save_json(rlocus_res, step_res, &routh_res, &freq_res, out_path) != 0) {
        fprintf(stderr, "Erro ao salvar arquivo JSON em '%s'.\n", out_path);
        timedomain_free(step_res);
        rlocus_free(rlocus_res);
        poly_free(N);
        poly_free(D);
        return 1;
    }

    if (!step_only) {
        printf("Calculo completo concluido | Polos: %d | Zeros: %d | K_step: %.3f\n",
               rlocus_res->num_poles, rlocus_res->num_zeros, k_step);
    }

    timedomain_free(step_res);
    rlocus_free(rlocus_res);
    poly_free(N);
    poly_free(D);
    return 0;
}