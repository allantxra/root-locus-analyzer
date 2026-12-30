#ifndef EXPORTER_H
#define EXPORTER_H

#include "rlocus.h"
#include "timedomain.h"
#include "routh.h"      // <--- Novo 1: importa o tipo RouthResult
#include "freq.h"       // <--- Novo 2: importa o tipo FreqResult

// Serializa os resultados do Lugar das Raizes, Resposta ao Degrau e Estabilidade para JSON.
// Os ponteiros de resultado podem ser NULL conforme o modo de execucao.
int exporter_save_json(const RootLocusResult *rlocus_res,
                       const StepResponseResult *step_res,
                       const RouthResult *routh_res,   // <--- Novo 3: recebe Routh
                       const FreqResult *freq_res,     // <--- Novo 4: recebe Nyquist/Freq
                       const char *filepath);

#endif