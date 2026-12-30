# Root Locus & Control Systems Analyzer

Ferramenta desktop de arquitetura híbrida (**C99 + Python**) para análise de sistemas lineares invariantes no tempo (LTI), traçado do Lugar das Raízes (*Root Locus*), sintonia de controladores PID e compensadores, modelagem física caixa-branca, simulação temporal da resposta ao degrau e análise de estabilidade via **Routh-Hurwitz** e **Nyquist**.

## Arquitetura do Projeto

O sistema separa o processamento numérico de alta precisão da camada de visualização interativa:

- **Motor Numérico (`C99`):** Implementado sem dependências externas além da biblioteca matemática padrão (`-lm`), responsável pela álgebra polinomial, extração simultânea de raízes complexas via **Durand-Kerner** com *warm start*, cálculo de assíntotas, conversão para **Espaço de Estados** (Forma Canônica Controlável), integração numérica **Runge-Kutta de 4ª Ordem (RK4)**, montagem da tabela de **Routh-Hurwitz** e varredura em frequência para o diagrama polar de **Nyquist**.
- **Interface Gráfica (`Python / Tkinter / Matplotlib`):** Fornece um *parser* algébrico recursivo com suporte a expressões fatoradas (ex.: `s(s + 2)(s + 4)`), sintonia interativa de controlador PID real ou compensador polinomial $C(s)$, fronteiras geométricas de projeto ($M_p\%$ e $t_s$), dedução física passo a passo com animação sincronizada ao RK4, visualização cruzada de estabilidade e zoom/pan interativo nos gráficos.
- **Comunicação:** Serialização estruturada em JSON via linha de comando (`CLI`), incluindo modo rápido (`--step-only`) para atualização em tempo real da resposta temporal e dos critérios de estabilidade ao variar o ganho $K_{\text{op}}$.

## Estrutura de Diretórios

```text
├── include/
│   ├── exporter.h      # Contrato de serialização JSON
│   ├── freq.h          # Resposta em frequência, Nyquist e margens de estabilidade
│   ├── poly.h          # Estruturas e operações algébricas de polinômios
│   ├── rlocus.h        # Cálculo de polos, zeros, assíntotas e varredura de ganho K
│   ├── routh.h         # Critério algébrico de Routh-Hurwitz e casos especiais
│   ├── solver.h        # Resolvedor de raízes complexas (Durand-Kerner)
│   └── timedomain.h    # Estruturas da resposta ao degrau e métricas de desempenho
├── src/
│   ├── exporter.c      # Exportador JSON para lugar das raízes, degrau e estabilidade
│   ├── freq.c          # Cálculo de L(jω), envolvimentos de Nyquist, MG e MF
│   ├── main.c          # Ponto de entrada CLI do motor numérico
│   ├── poly.c          # Implementação de soma escalada, derivada e avaliação complexa
│   ├── rlocus.c        # Varredura de ramos com rastreamento de continuidade
│   ├── routh.c         # Arranjo de Routh, tratamento por ε, polinômio auxiliar e K_crit
│   ├── solver.c        # Iterações de Durand-Kerner com perturbação anti-colisão
│   └── timedomain.c    # Representação em espaço de estados, RK4 e extração de métricas
├── tests/
│   └── test_poly.c     # Testes unitários da camada polinomial
├── ui/
│   ├── app_gui.py      # Interface desktop completa (Tkinter + Matplotlib)
│   └── plot_rlocus.py  # Visualizador CLI leve do lugar das raízes
├── Makefile
└── README.md
```

## Funcionalidades

- **Lugar das Raízes Interativo:** Identificação de polos e zeros de malha aberta, centroide e ângulos das assíntotas, destaque da região instável ($\text{Re}(s) > 0$) e rastreamento dos polos de malha fechada conforme o ganho $K_{\text{op}}$ varia.
- **Simulação Temporal ao Degrau Unitário:** Resposta $y(t)$ para sistemas próprios ($m \le n$) de ordem arbitrária, detectando automaticamente regimes **Estável**, **Marginalmente Estável** e **Instável**.
- **Extração Automática de Métricas:** Cálculo de valor em regime permanente ($y_\infty$), erro estacionário ($e_{ss}$), máximo sobressinal ($M_p\%$), tempo de pico ($t_p$), tempo de subida ($t_r$, 10%–90%) e tempo de acomodação ($t_s$, critério de 2%).
- **Projeto de Controladores:** Sintonia em tempo real de **PID Real** ($K_p, K_i, K_d$ com filtro derivativo $N$ e exibição dos zeros) ou compensadores polinomiais $C(s)$ em série (Avanço de Fase, Atraso de Fase, PI, PD e PID), além das regiões de restrição de $M_p$ e $t_s$ no plano-$s$.
- **Construtor Físico & Animação:** Dedução simbólica passo a passo a partir das Leis de Kirchhoff e Newton para **Circuito RLC Série**, **Filtro RC 2 Estágios**, **Conversor Boost CC-CC** (pequenos sinais, com zero no semiplano direito) e **Sistema Massa-Mola-Amortecedor**, com esquemático animado sincronizado ao integrador RK4.
- **Estabilidade Cruzada (Routh-Hurwitz & Nyquist):** Tabela completa de Routh-Hurwitz com tratamento automático de zero isolado ($\varepsilon \to 0^+$), linha inteira nula (Polinômio Auxiliar $A(s)$) e estimativa de $K_{\text{crit}}$, integrada ao diagrama polar de Nyquist ($Z = N + P$) com cálculo de **Margem de Ganho (MG)** e **Margem de Fase (MF)**.
- **Navegação Interativa nos Gráficos:** Zoom centrado no cursor via *scroll*, arraste (*pan*) com o mouse, duplo clique para restaurar o enquadramento e leitura contínua das coordenadas ($\sigma, j\omega, \omega_n, \zeta, t, y(t)$ e polar).

## Pré-requisitos

- **Compilador C:** GCC (MinGW-W64 no Windows ou GCC padrão no Linux/macOS) com suporte a `C99`.
- **Python 3.10+** com `tkinter` e `matplotlib`:
  ```bash
  pip install matplotlib
  ```

## Compilação e Execução

### Usando o Makefile
```bash
# Windows (MinGW)
mingw32-make run

# Linux / macOS
make run
```

### Compilação Manual
```bash
gcc -Wall -Wextra -std=c99 -O2 -Iinclude src/poly.c src/solver.c src/rlocus.c src/timedomain.c src/routh.c src/freq.c src/exporter.c src/main.c -o rlocus_engine.exe -lm
python ui/app_gui.py
```

## Uso Direto via Linha de Comando (Motor C)

O binário `rlocus_engine` pode ser invocado diretamente para gerar dados em JSON (os coeficientes polinomiais seguem a ordem crescente de potência $c_0 + c_1 s + c_2 s^2 + \dots$):

```bash
./rlocus_engine --num "1" --den "0,8,6,1" --kmin 0 --kmax 60 --steps 500 --kstep 15 --out output.json
```

| Parâmetro | Descrição | Padrão |
| :--- | :--- | :--- |
| `--num <csv>` | Coeficientes do numerador $N(s)$ em ordem crescente | `"1"` |
| `--den <csv>` | Coeficientes do denominador $D(s)$ em ordem crescente | `"0,8,6,1"` |
| `--kmin <val>` | Ganho inicial da varredura | `0.0` |
| `--kmax <val>` | Ganho final da varredura | `60.0` |
| `--steps <int>` | Quantidade de passos de ganho $K$ | `500` |
| `--kstep <val>` | Ganho $K$ utilizado na simulação da resposta ao degrau e estabilidade | `10.0` |
| `--tmax <val>` | Tempo total de simulação em segundos (`0` = automático) | `0.0` |
| `--step-only` | Executa apenas a simulação temporal e análise de estabilidade no ganho `--kstep` | Desativado |
| `--out <arq>` | Caminho do arquivo JSON de saída | `"output.json"` |

## Autor

Desenvolvido por **Allan Câmara Teixeira** — Engenharia de Controle e Automação (UTFPR).