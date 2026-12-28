#ifndef EXPORTER_H
#define EXPORTER_H

#include "rlocus.h"
#include "timedomain.h"

// Serializa os resultados do Lugar das Raizes e/ou da Resposta ao Degrau para JSON.
// Qualquer um dos dois ponteiros de resultado pode ser NULL, desde que ao menos um seja valido.
int exporter_save_json(const RootLocusResult *rlocus_res,
                       const StepResponseResult *step_res,
                       const char *filepath);

#endif