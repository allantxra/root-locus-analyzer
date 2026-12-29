import json
import math
import re
import subprocess
import sys
import tempfile
import time
import tkinter as tk
from pathlib import Path
from tkinter import messagebox, ttk

import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk


PRESETS = {
    "Planta 3ª Ordem: 1 / s(s + 2)(s + 4)": ("1", "s(s + 2)(s + 4)", 0.0, 60.0, 10.0),
    "Estabilizada por Zero: (s + 3) / s(s + 1)(s + 2)": ("s + 3", "s(s + 1)(s + 2)", 0.0, 40.0, 8.0),
    "Sistema Subamortecido: 1 / (s^2 + 2s + 5)": ("1", "s^2 + 2s + 5", 0.0, 30.0, 5.0),
    "Duplo Integrador + Atraso: (s + 1) / s^2(s + 4)": ("s + 1", "s^2(s + 4)", 0.0, 50.0, 12.0),
    "Fase Não-Mínima: (-s + 2) / (s + 1)(s + 2)": ("-s + 2", "(s + 1)(s + 2)", 0.0, 10.0, 1.0),
}

COMPENSATOR_PRESETS = {
    "Personalizado": ("s + 2", "s + 10"),
    "Avanço de Fase (Lead): (s + 2) / (s + 10)": ("s + 2", "s + 10"),
    "Atraso de Fase (Lag): (s + 0.2) / (s + 0.02)": ("s + 0.2", "s + 0.02"),
    "PI: (s + 1) / s": ("s + 1", "s"),
    "PD: (s + 4) / 1": ("s + 4", "1"),
    "PID com Filtro: (s + 1)(s + 3) / s(s + 20)": ("(s + 1)(s + 3)", "s(s + 20)"),
}

PHYSICAL_MODELS = {
    "Circuito RLC Série (Saída vC)": {
        "kind": "rlc",
        "params": [
            ("R", "Resistência R (Ω)", "4.0"),
            ("L", "Indutância L (mH)", "500.0"),
            ("C", "Capacitância C (µF)", "1000.0"),
        ],
        "kmin": 0.0,
        "kmax": 25.0,
        "kop": 1.0,
    },
    "Filtro RC 2 Estágios em Cascata (vC2)": {
        "kind": "rc2",
        "params": [
            ("R1", "Resistor R1 (kΩ)", "10.0"),
            ("C1", "Capacitor C1 (µF)", "100.0"),
            ("R2", "Resistor R2 (kΩ)", "10.0"),
            ("C2", "Capacitor C2 (µF)", "100.0"),
        ],
        "kmin": 0.0,
        "kmax": 30.0,
        "kop": 1.0,
    },
    "Conversor Boost CC-CC (Pequenos Sinais vo/d)": {
        "kind": "boost",
        "params": [
            ("Vin", "Tensão Entrada Vin (V)", "12.0"),
            ("D", "Razão Cíclica D (0.1 a 0.8)", "0.5"),
            ("L", "Indutância L (µH)", "470.0"),
            ("C", "Capacitância C (µF)", "220.0"),
            ("R", "Carga R (Ω)", "24.0"),
        ],
        "kmin": 0.0,
        "kmax": 0.25,
        "kop": 0.03,
    },
    "Sistema Massa-Mola-Amortecedor (x/F)": {
        "kind": "msd",
        "params": [
            ("m", "Massa m (kg)", "2.0"),
            ("b", "Amortecimento b (N·s/m)", "3.0"),
            ("k", "Constante Mola k (N/m)", "8.0"),
        ],
        "kmin": 0.0,
        "kmax": 40.0,
        "kop": 4.0,
    },
}

THEMES = {
    "light": {
        "bg": "#f0f2f5",
        "panel": "#ffffff",
        "input_bg": "#ffffff",
        "fg": "#1a1d21",
        "muted": "#5f6368",
        "accent": "#1565c0",
        "border": "#cfd4da",
        "text_bg": "#f8f9fa",
        "plot_bg": "#ffffff",
        "fig_bg": "#f0f2f5",
        "grid": "#cccccc",
        "unstable_fill": "#ffcccc",
        "wire": "#263238",
        "component": "#1565c0",
        "charge": "#00acc1",
        "warn": "#c62828",
        "ok": "#2e7d32",
    },
    "dark": {
        "bg": "#12151c",
        "panel": "#1b202b",
        "input_bg": "#252b38",
        "fg": "#e6edf3",
        "muted": "#9aa4b2",
        "accent": "#4fc3f7",
        "border": "#323a4b",
        "text_bg": "#161a23",
        "plot_bg": "#181d27",
        "fig_bg": "#12151c",
        "grid": "#2e3646",
        "unstable_fill": "#5c1d24",
        "wire": "#cfd8dc",
        "component": "#4fc3f7",
        "charge": "#00e5ff",
        "warn": "#ff5252",
        "ok": "#69f0ae",
    },
}


# --- Algebra polinomial em ordem crescente [c0, c1, ..., cn] ---

def poly_trim(p: list[float]) -> list[float]:
    res = list(p)
    while len(res) > 1 and abs(res[-1]) < 1e-14:
        res.pop()
    return res


def poly_add(a: list[float], b: list[float]) -> list[float]:
    n = max(len(a), len(b))
    res = [0.0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    return poly_trim(res)


def poly_sub(a: list[float], b: list[float]) -> list[float]:
    n = max(len(a), len(b))
    res = [0.0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] -= v
    return poly_trim(res)


def poly_mul(a: list[float], b: list[float]) -> list[float]:
    res = [0.0] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        for j, vb in enumerate(b):
            res[i + j] += va * vb
    return poly_trim(res)


def poly_pow(base: list[float], exp: int) -> list[float]:
    if exp < 0:
        raise ValueError("Expoentes negativos não são suportados.")
    if exp == 0:
        return [1.0]
    res = [1.0]
    cur = list(base)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul(res, cur)
        cur = poly_mul(cur, cur)
        e >>= 1
    return poly_trim(res)


def format_poly(coeffs: list[float]) -> str:
    terms = []
    for deg in range(len(coeffs) - 1, -1, -1):
        c = coeffs[deg]
        if abs(c) < 1e-12:
            continue
        sign = "-" if c < 0 else "+"
        mag = abs(c)
        mag_str = f"{mag:.4g}" if not (
            deg > 0 and abs(mag - 1.0) < 1e-12) else ""
        if deg == 0:
            body = f"{mag:.4g}"
        elif deg == 1:
            body = f"{mag_str}s"
        else:
            body = f"{mag_str}s^{deg}"
        terms.append((sign, body))

    if not terms:
        return "0"

    first_sign, first_body = terms[0]
    out = f"-{first_body}" if first_sign == "-" else first_body
    for sign, body in terms[1:]:
        out += f" {sign} {body}"
    return out


class _PolyParser:
    TOKEN_RE = re.compile(
        r"\s*(?:(\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)|([sS])|([+\-*^()]))")

    def __init__(self, text: str):
        self.tokens = []
        pos = 0
        while pos < len(text):
            if text[pos].isspace():
                pos += 1
                continue
            m = self.TOKEN_RE.match(text, pos)
            if not m:
                raise ValueError(
                    f"Caractere inválido '{text[pos]}' na expressão '{text}'.")
            num_tok, var_tok, op_tok = m.groups()
            if num_tok is not None:
                self.tokens.append(("NUM", float(num_tok)))
            elif var_tok is not None:
                self.tokens.append(("VAR", "s"))
            else:
                self.tokens.append((op_tok, op_tok))
            pos = m.end()
        self.idx = 0

    def peek(self):
        return self.tokens[self.idx] if self.idx < len(self.tokens) else ("EOF", None)

    def consume(self, expected_type=None):
        tok = self.peek()
        if expected_type and tok[0] != expected_type:
            raise ValueError(
                f"Esperado '{expected_type}', encontrado '{tok[1]}'.")
        self.idx += 1
        return tok

    def parse(self) -> list[float]:
        if not self.tokens:
            raise ValueError("O campo do polinômio não pode ficar vazio.")
        res = self._parse_expr()
        if self.peek()[0] != "EOF":
            raise ValueError(f"Trecho inesperado: '{self.peek()[1]}'.")
        return poly_trim(res)

    def _parse_expr(self) -> list[float]:
        left = self._parse_term()
        while self.peek()[0] in ("+", "-"):
            op = self.consume()[0]
            right = self._parse_term()
            left = poly_add(
                left, right) if op == "+" else poly_sub(left, right)
        return left

    def _parse_term(self) -> list[float]:
        left = self._parse_factor()
        while True:
            nxt = self.peek()[0]
            if nxt == "*":
                self.consume("*")
                left = poly_mul(left, self._parse_factor())
            elif nxt in ("(", "VAR", "NUM"):
                left = poly_mul(left, self._parse_factor())
            else:
                break
        return left

    def _parse_factor(self) -> list[float]:
        nxt = self.peek()[0]
        if nxt == "+":
            self.consume("+")
            return self._parse_factor()
        if nxt == "-":
            self.consume("-")
            return poly_sub([0.0], self._parse_factor())
        return self._parse_power()

    def _parse_power(self) -> list[float]:
        base = self._parse_atom()
        if self.peek()[0] == "^":
            self.consume("^")
            exp_tok = self.consume("NUM")
            exp_val = exp_tok[1]
            if not exp_val.is_integer() or exp_val < 0:
                raise ValueError(
                    "O expoente deve ser um número inteiro não-negativo.")
            return poly_pow(base, int(exp_val))
        return base

    def _parse_atom(self) -> list[float]:
        tok_type, tok_val = self.peek()
        if tok_type == "NUM":
            self.consume("NUM")
            return [tok_val]
        if tok_type == "VAR":
            self.consume("VAR")
            return [0.0, 1.0]
        if tok_type == "(":
            self.consume("(")
            inner = self._parse_expr()
            self.consume(")")
            return inner
        raise ValueError(f"Expressão incompleta próxima a '{tok_val}'.")


def parse_poly_coeffs(expr: str) -> list[float]:
    text = expr.strip()
    if not text:
        raise ValueError("O campo do polinômio não pode ficar vazio.")
    if "," in text:
        parts = [float(x.strip()) for x in text.split(",") if x.strip() != ""]
        if not parts:
            raise ValueError("Lista de coeficientes inválida.")
        return poly_trim(parts)
    return _PolyParser(text).parse()


def coeffs_to_csv(coeffs: list[float]) -> str:
    return ",".join(f"{c:.12g}" for c in coeffs)


def compute_damping_and_wn(re_val: float, im_val: float):
    wn = math.hypot(re_val, im_val)
    if wn < 1e-12:
        return 0.0, 1.0
    zeta = -re_val / wn
    return wn, zeta


class RootLocusApp:
    def __init__(self, root: tk.Tk):
        self.root = root
        self.root.title(
            "Root Locus & Control Systems Analyzer — v3.0 (Dark Mode + Kirchhoff & Animação)")
        self.root.geometry("1380x830")
        self.root.minsize(1140, 700)

        self.theme_name = "dark"
        self.style = ttk.Style()
        self.style.theme_use("clam")

        self.root_dir = Path(__file__).resolve().parent.parent
        exe_name = "rlocus_engine.exe" if sys.platform.startswith(
            "win") else "rlocus_engine"
        self.engine_path = self.root_dir / exe_name

        # Arquivos temporarios na pasta Temp do Windows (evita trava de sincronizacao do OneDrive)
        temp_dir = Path(tempfile.gettempdir())
        self.json_path = temp_dir / "rlocus_output.json"
        self.step_json_path = temp_dir / "rlocus_step_output.json"

        self.current_data = None
        self.current_step_data = None
        self.last_num_csv = "1"
        self.last_den_csv = "0,8,6,1"

        self.closed_loop_markers = None
        self.ax_rlocus = None
        self.ax_time = None

        # Estado do construtor fisico e animacao
        self.phys_param_vars = {}
        self.active_phys_kind = "rlc"
        self.anim_running = True
        self.anim_idx = 0
        self.anim_job = None

        self._build_ui()
        self._build_physical_params_form()
        self._apply_theme()
        self.run_simulation()

    def _read_json_safe(self, path: Path, retries: int = 8, delay: float = 0.02) -> dict:
        for attempt in range(retries):
            try:
                with open(path, "r", encoding="utf-8") as f:
                    return json.load(f)
            except PermissionError:
                if attempt == retries - 1:
                    raise
                time.sleep(delay)
        return {}

    def _build_ui(self):
        # Barra superior de configuracao
        self.ctrl_frame = ttk.LabelFrame(
            self.root,
            text="Configuração do Sistema em Malha Aberta: K · C(s) · G(s)H(s)",
            padding=10,
        )
        self.ctrl_frame.pack(side=tk.TOP, fill=tk.X, padx=10, pady=(10, 5))

        # Linha 0: Exemplos prontos + Especificacoes + Botao Tema Dark/Claro
        ttk.Label(self.ctrl_frame, text="Exemplos Prontos:").grid(
            row=0, column=0, sticky="w", padx=(0, 6), pady=3)
        self.preset_var = tk.StringVar(value=list(PRESETS.keys())[0])
        self.preset_cb = ttk.Combobox(
            self.ctrl_frame,
            textvariable=self.preset_var,
            values=list(PRESETS.keys()),
            width=42,
            state="readonly",
        )
        self.preset_cb.grid(row=0, column=1, columnspan=3, sticky="w", pady=3)
        self.preset_cb.bind("<<ComboboxSelected>>", self._on_preset_selected)

        ttk.Label(self.ctrl_frame, text="Mp máx (%):").grid(
            row=0, column=4, sticky="w", padx=(10, 4))
        self.mp_spec_var = tk.StringVar(value="")
        ttk.Entry(self.ctrl_frame, textvariable=self.mp_spec_var, width=6).grid(
            row=0, column=5, sticky="w", padx=(0, 8))

        ttk.Label(self.ctrl_frame, text="ts máx (s):").grid(
            row=0, column=6, sticky="w", padx=(0, 4))
        self.ts_spec_var = tk.StringVar(value="")
        ttk.Entry(self.ctrl_frame, textvariable=self.ts_spec_var, width=6).grid(
            row=0, column=7, sticky="w", padx=(0, 8))

        ttk.Label(self.ctrl_frame, text="T sim (0=auto):").grid(
            row=0, column=8, sticky="w", padx=(0, 4))
        self.tmax_var = tk.StringVar(value="0")
        ttk.Entry(self.ctrl_frame, textvariable=self.tmax_var, width=6).grid(
            row=0, column=9, sticky="w", padx=(0, 10))

        self.theme_btn = ttk.Button(
            self.ctrl_frame, text="☀️ Modo Claro", command=self._toggle_theme)
        self.theme_btn.grid(row=0, column=10, sticky="ew", padx=(4, 0))

        # Linha 1: Planta G(s)H(s) e Faixa de Ganho
        ttk.Label(self.ctrl_frame, text="Planta Num N(s):").grid(
            row=1, column=0, sticky="w", padx=(0, 6), pady=4)
        self.num_var = tk.StringVar(value="1")
        ttk.Entry(self.ctrl_frame, textvariable=self.num_var, width=22).grid(
            row=1, column=1, sticky="w", padx=(0, 12))

        ttk.Label(self.ctrl_frame, text="Planta Den D(s):").grid(
            row=1, column=2, sticky="w", padx=(0, 6))
        self.den_var = tk.StringVar(value="s(s + 2)(s + 4)")
        ttk.Entry(self.ctrl_frame, textvariable=self.den_var, width=26).grid(
            row=1, column=3, sticky="w", padx=(0, 12))

        ttk.Label(self.ctrl_frame, text="K mín:").grid(
            row=1, column=4, sticky="w", padx=(10, 4))
        self.kmin_var = tk.StringVar(value="0.0")
        ttk.Entry(self.ctrl_frame, textvariable=self.kmin_var, width=6).grid(
            row=1, column=5, sticky="w", padx=(0, 8))

        ttk.Label(self.ctrl_frame, text="K máx:").grid(
            row=1, column=6, sticky="w", padx=(0, 4))
        self.kmax_var = tk.StringVar(value="60.0")
        ttk.Entry(self.ctrl_frame, textvariable=self.kmax_var, width=6).grid(
            row=1, column=7, sticky="w", padx=(0, 8))

        run_btn = ttk.Button(
            self.ctrl_frame, text="Calcular e Plotar", command=self.run_simulation)
        run_btn.grid(row=1, column=8, columnspan=3, sticky="ew", padx=(4, 0))

        # Linha 2: Bloco de Compensador C(s)
        self.comp_enabled_var = tk.BooleanVar(value=False)
        comp_chk = ttk.Checkbutton(
            self.ctrl_frame,
            text="Ativar Compensador C(s)",
            variable=self.comp_enabled_var,
            command=self._on_comp_toggle,
        )
        comp_chk.grid(row=2, column=0, columnspan=2, sticky="w", pady=(4, 2))

        self.comp_preset_var = tk.StringVar(
            value=list(COMPENSATOR_PRESETS.keys())[1])
        self.comp_cb = ttk.Combobox(
            self.ctrl_frame,
            textvariable=self.comp_preset_var,
            values=list(COMPENSATOR_PRESETS.keys()),
            width=36,
            state="disabled",
        )
        self.comp_cb.grid(row=2, column=2, columnspan=2,
                          sticky="w", pady=(4, 2))
        self.comp_cb.bind("<<ComboboxSelected>>",
                          self._on_comp_preset_selected)

        ttk.Label(self.ctrl_frame, text="Num C(s):").grid(
            row=2, column=4, sticky="w", padx=(10, 4))
        self.cnum_var = tk.StringVar(value="s + 2")
        self.cnum_entry = ttk.Entry(
            self.ctrl_frame, textvariable=self.cnum_var, width=15, state="disabled")
        self.cnum_entry.grid(row=2, column=5, columnspan=2,
                             sticky="w", padx=(0, 8))

        ttk.Label(self.ctrl_frame, text="Den C(s):").grid(
            row=2, column=7, sticky="w", padx=(0, 4))
        self.cden_var = tk.StringVar(value="s + 10")
        self.cden_entry = ttk.Entry(
            self.ctrl_frame, textvariable=self.cden_var, width=15, state="disabled")
        self.cden_entry.grid(row=2, column=8, columnspan=2, sticky="w")

        # Linha 3: Slider de Ganho de Operacao K_op
        slider_frame = ttk.Frame(self.ctrl_frame)
        slider_frame.grid(row=3, column=0, columnspan=11,
                          sticky="ew", pady=(8, 0))

        ttk.Label(slider_frame, text="Ganho de Operação (K_op):").pack(
            side=tk.LEFT, padx=(0, 8))
        self.kop_var = tk.DoubleVar(value=10.0)
        self.kop_slider = ttk.Scale(
            slider_frame,
            from_=0.0,
            to=60.0,
            orient=tk.HORIZONTAL,
            variable=self.kop_var,
            command=self._on_slider_moved,
        )
        self.kop_slider.pack(side=tk.LEFT, fill=tk.X,
                             expand=True, padx=(0, 10))
        self.kop_slider.bind("<ButtonRelease-1>", self._on_slider_released)

        self.kop_label = ttk.Label(slider_frame, text="K = 10.00", font=(
            "Consolas", 10, "bold"), width=14)
        self.kop_label.pack(side=tk.LEFT)

        # Notebook principal: Aba 1 (Graficos) e Aba 2 (Construtor Fisico Kirchhoff & Animacao)
        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(side=tk.TOP, fill=tk.BOTH,
                           expand=True, padx=10, pady=5)

        # --- ABA 1: Analise Grafica (Lugar das Raizes + Resposta Temporal) ---
        tab_plots = ttk.Frame(self.notebook)
        self.notebook.add(
            tab_plots, text="  1. Lugar das Raízes & Resposta Temporal  ")

        main_pane = ttk.PanedWindow(tab_plots, orient=tk.HORIZONTAL)
        main_pane.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)

        plot_frame = ttk.Frame(main_pane)
        main_pane.add(plot_frame, weight=4)

        self.fig, (self.ax_rlocus, self.ax_time) = plt.subplots(
            1, 2, figsize=(10.6, 5.2), dpi=100)
        self.fig.subplots_adjust(
            left=0.07, right=0.97, top=0.90, bottom=0.12, wspace=0.25)

        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.toolbar = NavigationToolbar2Tk(self.canvas, plot_frame)
        self.toolbar.update()

        self.canvas.mpl_connect("button_press_event", self._on_plot_click)

        info_frame = ttk.LabelFrame(
            main_pane, text="Telemetria de Malha Fechada", padding=10)
        main_pane.add(info_frame, weight=1)

        self.telemetry_text = tk.Text(
            info_frame,
            width=36,
            font=("Consolas", 10),
            state=tk.DISABLED,
            relief=tk.FLAT,
        )
        self.telemetry_text.pack(fill=tk.BOTH, expand=True)

        # --- ABA 2: Construtor Fisico (Kirchhoff / Newton) & Animacao ---
        tab_phys = ttk.Frame(self.notebook)
        self.notebook.add(
            tab_phys, text="  2. Construtor Físico (Kirchhoff / Mecânica) & Animação  ")

        phys_pane = ttk.PanedWindow(tab_phys, orient=tk.HORIZONTAL)
        phys_pane.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)

        # Esquerda da Aba 2: Escolha do sistema, componentes e deducao de Kirchhoff
        phys_left = ttk.LabelFrame(
            phys_pane, text="Modelagem Caixa-Branca (Equacionamento Físico)", padding=10)
        phys_pane.add(phys_left, weight=2)

        ttk.Label(phys_left, text="Sistema Físico:").pack(anchor="w")
        self.phys_model_var = tk.StringVar(
            value=list(PHYSICAL_MODELS.keys())[0])
        phys_cb = ttk.Combobox(
            phys_left,
            textvariable=self.phys_model_var,
            values=list(PHYSICAL_MODELS.keys()),
            state="readonly",
            width=42,
        )
        phys_cb.pack(fill=tk.X, pady=(2, 8))
        phys_cb.bind("<<ComboboxSelected>>", self._on_phys_model_changed)

        self.phys_inputs_frame = ttk.Frame(phys_left)
        self.phys_inputs_frame.pack(fill=tk.X, pady=(0, 8))

        apply_phys_btn = ttk.Button(
            phys_left,
            text="Deduzir G(s) por Kirchhoff/Newton e Simular",
            command=self._apply_physical_model,
        )
        apply_phys_btn.pack(fill=tk.X, ipady=3, pady=(0, 8))

        ttk.Label(phys_left, text="Dedução Matemática Passo a Passo:").pack(
            anchor="w")
        self.derivation_text = tk.Text(
            phys_left,
            height=16,
            width=44,
            font=("Consolas", 10),
            state=tk.DISABLED,
            relief=tk.FLAT,
            wrap=tk.WORD,
        )
        self.derivation_text.pack(fill=tk.BOTH, expand=True, pady=(3, 0))

        # Direita da Aba 2: Esquemático animado em tempo real
        phys_right = ttk.LabelFrame(
            phys_pane, text="Simulação Física em Tempo Real (Sincronizada com RK4)", padding=10)
        phys_pane.add(phys_right, weight=3)

        anim_ctrl = ttk.Frame(phys_right)
        anim_ctrl.pack(fill=tk.X, pady=(0, 6))

        self.anim_toggle_btn = ttk.Button(
            anim_ctrl, text="⏸ Pausar", command=self._toggle_animation, width=12)
        self.anim_toggle_btn.pack(side=tk.LEFT, padx=(0, 6))

        ttk.Button(anim_ctrl, text="↺ Reiniciar Degrau",
                   command=self._restart_animation, width=18).pack(side=tk.LEFT, padx=(0, 12))

        self.anim_readout_var = tk.StringVar(value="t = 0.00 s | y(t) = 0.000")
        ttk.Label(anim_ctrl, textvariable=self.anim_readout_var,
                  font=("Consolas", 10, "bold")).pack(side=tk.RIGHT)

        self.phys_canvas = tk.Canvas(
            phys_right, height=440, highlightthickness=1)
        self.phys_canvas.pack(fill=tk.BOTH, expand=True)

        # Barra de status inferior
        self.status_var = tk.StringVar(value="Pronto.")
        status_bar = ttk.Label(self.root, textvariable=self.status_var,
                               relief=tk.SUNKEN, anchor="w", padding=(8, 3))
        status_bar.pack(side=tk.BOTTOM, fill=tk.X)

        self.root.protocol("WM_DELETE_WINDOW", self._on_close)

    def _on_close(self):
        if self.anim_job is not None:
            self.root.after_cancel(self.anim_job)
        self.root.destroy()

    # --- Tema Dark / Light ---

    def _toggle_theme(self):
        self.theme_name = "light" if self.theme_name == "dark" else "dark"
        self.theme_btn.configure(
            text="🌙 Modo Dark" if self.theme_name == "light" else "☀️ Modo Claro")
        self._apply_theme()
        self._draw_root_locus()
        self._update_operating_point()
        self._draw_step_response()
        self._render_physical_frame()

    def _apply_theme(self):
        t = THEMES[self.theme_name]
        self.root.configure(bg=t["bg"])

        self.style.configure(
            ".", background=t["bg"], foreground=t["fg"], fieldbackground=t["input_bg"])
        self.style.configure("TFrame", background=t["bg"])
        self.style.configure(
            "TLabelframe", background=t["bg"], bordercolor=t["border"])
        self.style.configure(
            "TLabelframe.Label", background=t["bg"], foreground=t["accent"], font=("Segoe UI", 9, "bold"))
        self.style.configure("TLabel", background=t["bg"], foreground=t["fg"])
        self.style.configure(
            "TButton", background=t["panel"], foreground=t["fg"], bordercolor=t["border"], padding=4)
        self.style.map("TButton", background=[("active", t["border"])])
        self.style.configure(
            "TEntry", fieldbackground=t["input_bg"], foreground=t["fg"], insertcolor=t["fg"])
        self.style.configure(
            "TCombobox", fieldbackground=t["input_bg"], background=t["panel"], foreground=t["fg"])
        self.style.map("TCombobox", fieldbackground=[
                       ("readonly", t["input_bg"])], foreground=[("readonly", t["fg"])])
        self.style.configure(
            "TCheckbutton", background=t["bg"], foreground=t["fg"])
        self.style.configure(
            "TScale", background=t["bg"], troughcolor=t["input_bg"])
        self.style.configure("TPanedwindow", background=t["bg"])
        self.style.configure(
            "TNotebook", background=t["bg"], bordercolor=t["border"])
        self.style.configure(
            "TNotebook.Tab", background=t["panel"], foreground=t["muted"], padding=(10, 5))
        self.style.map("TNotebook.Tab", background=[
                       ("selected", t["input_bg"])], foreground=[("selected", t["accent"])])

        for txt_widget in (self.telemetry_text, self.derivation_text):
            txt_widget.configure(
                bg=t["text_bg"], fg=t["fg"], insertbackground=t["fg"])

        self.phys_canvas.configure(
            bg=t["plot_bg"], highlightbackground=t["border"])
        self.fig.patch.set_facecolor(t["fig_bg"])
        self.toolbar.config(background=t["bg"])
        for child in self.toolbar.winfo_children():
            try:
                child.config(background=t["bg"])
            except tk.TclError:
                pass

    # --- Construtor Fisico (Kirchhoff / Newton) ---

    def _on_phys_model_changed(self, _event=None):
        self._build_physical_params_form()
        self._apply_physical_model(switch_tab=False)

    def _build_physical_params_form(self):
        for w in self.phys_inputs_frame.winfo_children():
            w.destroy()
        self.phys_param_vars.clear()

        spec = PHYSICAL_MODELS[self.phys_model_var.get()]
        self.active_phys_kind = spec["kind"]

        for row_idx, (key, label_txt, default_val) in enumerate(spec["params"]):
            ttk.Label(self.phys_inputs_frame, text=label_txt +
                      ":").grid(row=row_idx, column=0, sticky="w", pady=2)
            var = tk.StringVar(value=default_val)
            self.phys_param_vars[key] = var
            ttk.Entry(self.phys_inputs_frame, textvariable=var, width=14).grid(
                row=row_idx, column=1, sticky="e", padx=(10, 0), pady=2)

        self.phys_inputs_frame.columnconfigure(0, weight=1)

    def _apply_physical_model(self, switch_tab: bool = False):
        spec = PHYSICAL_MODELS[self.phys_model_var.get()]
        kind = spec["kind"]

        try:
            vals = {k: float(v.get()) for k, v in self.phys_param_vars.items()}
            if any(v <= 0.0 for v in vals.values()):
                raise ValueError(
                    "Todos os parâmetros físicos devem ser maiores que zero.")

            if kind == "rlc":
                R = vals["R"]
                L = vals["L"] * 1e-3
                C = vals["C"] * 1e-6
                a2 = L * C
                a1 = R * C
                num_str = "1"
                den_str = f"{a2:.6g}s^2 + {a1:.6g}s + 1"
                wn = 1.0 / math.sqrt(a2)
                zeta = 0.5 * R * math.sqrt(C / L)
                deriv = (
                    "1. Lei das Tensões de Kirchhoff (LKT):\n"
                    "   v_in(t) = R·i(t) + L·(di/dt) + vC(t)\n\n"
                    "2. Relação do Capacitor:\n"
                    "   i(t) = C·(dvC/dt)\n\n"
                    "3. Equação Diferencial (EDO):\n"
                    "   LC·(d²vC/dt²) + RC·(dvC/dt) + vC = v_in\n\n"
                    "4. Transformada de Laplace (C.I. nulas):\n"
                    "   G(s) = Vc(s)/Vin(s) = 1 / (LC·s² + RC·s + 1)\n\n"
                    f"5. Valores Substituídos:\n"
                    f"   L·C = {a2:.6g} s² | R·C = {a1:.6g} s\n"
                    f"   ωn = {wn:.3f} rad/s | ζ = {zeta:.3f}\n"
                    f"   G(s) = 1 / ({den_str})"
                )

            elif kind == "rc2":
                R1 = vals["R1"] * 1e3
                C1 = vals["C1"] * 1e-6
                R2 = vals["R2"] * 1e3
                C2 = vals["C2"] * 1e-6
                a2 = R1 * C1 * R2 * C2
                a1 = R1 * C1 + R2 * C2 + R1 * C2
                num_str = "1"
                den_str = f"{a2:.6g}s^2 + {a1:.6g}s + 1"
                deriv = (
                    "1. Lei das Correntes de Kirchhoff (LCK):\n"
                    "   Nó 1: (v_in - vC1)/R1 = C1·v̇C1 + (vC1 - vC2)/R2\n"
                    "   Nó 2: (vC1 - vC2)/R2 = C2·v̇C2\n\n"
                    "2. Eliminação de vC1(s) no Domínio-s:\n"
                    "   G(s) = Vc2(s)/Vin(s) =\n"
                    "   1 / [R1C1R2C2·s² + (R1C1 + R2C2 + R1C2)s + 1]\n\n"
                    "3. Valores Substituídos:\n"
                    f"   a2 = {a2:.6g} s² | a1 = {a1:.6g} s\n"
                    f"   G(s) = 1 / ({den_str})"
                )

            elif kind == "boost":
                Vin = vals["Vin"]
                D = vals["D"]
                if not (0.05 <= D <= 0.85):
                    raise ValueError(
                        "Mantenha a razão cíclica D entre 0.05 e 0.85.")
                L = vals["L"] * 1e-6
                C = vals["C"] * 1e-6
                R = vals["R"]
                Dp = 1.0 - D
                Vo = Vin / Dp
                dc_gain = Vo / Dp
                tau_z = L / (Dp * Dp * R)
                a2 = (L * C) / (Dp * Dp)
                a1 = L / (Dp * Dp * R)
                num_str = f"{dc_gain:.4g} - {dc_gain * tau_z:.6g}s"
                den_str = f"{a2:.6g}s^2 + {a1:.6g}s + 1"
                z_rhp = 1.0 / tau_z
                deriv = (
                    "1. Modelo Médio por Espaço de Estados:\n"
                    "   L·(diL/dt) = Vin - (1 - d)·vo\n"
                    "   C·(dvo/dt) = (1 - d)·iL - vo/R\n\n"
                    "2. Linearização em Pequenos Sinais:\n"
                    f"   Ponto Operação: Vo = {Vo:.2f} V (D' = {Dp:.2f})\n"
                    "   Gvd(s) = vo(s)/d(s) =\n"
                    "   (Vo/D')·(1 - s·L/(D'²R)) / (s²·LC/D'² + s·L/(D'²R) + 1)\n\n"
                    "3. Zero no Semiplano Direito (RHP):\n"
                    f"   z = +{z_rhp:.1f} rad/s (causa resposta inversa!)\n"
                    f"   Gvd(s) = ({num_str}) / ({den_str})"
                )

            else:  # msd
                m = vals["m"]
                b = vals["b"]
                k = vals["k"]
                num_str = "1"
                den_str = f"{m:.6g}s^2 + {b:.6g}s + {k:.6g}"
                wn = math.sqrt(k / m)
                zeta = b / (2.0 * math.sqrt(k * m))
                deriv = (
                    "1. 2ª Lei de Newton (ΣF = m·a):\n"
                    "   F(t) - b·(dx/dt) - k·x(t) = m·(d²x/dt²)\n\n"
                    "2. Equação Diferencial:\n"
                    "   m·ẍ(t) + b·ẋ(t) + k·x(t) = F(t)\n\n"
                    "3. Função de Transferência X(s)/F(s):\n"
                    "   G(s) = 1 / (m·s² + b·s + k)\n\n"
                    f"4. Valores Substituídos:\n"
                    f"   ωn = {wn:.3f} rad/s | ζ = {zeta:.3f}\n"
                    f"   G(s) = 1 / ({den_str})"
                )

        except ValueError as err:
            messagebox.showwarning("Parâmetro Físico Inválido", str(err))
            return

        self.derivation_text.configure(state=tk.NORMAL)
        self.derivation_text.delete("1.0", tk.END)
        self.derivation_text.insert(tk.END, deriv)
        self.derivation_text.configure(state=tk.DISABLED)

        self.num_var.set(num_str)
        self.den_var.set(den_str)
        self.kmin_var.set(str(spec["kmin"]))
        self.kmax_var.set(str(spec["kmax"]))
        self.kop_var.set(spec["kop"])

        self.run_simulation()
        if switch_tab:
            self.notebook.select(1)

    # --- Animacao Fisica Sincronizada com o RK4 ---

    def _toggle_animation(self):
        self.anim_running = not self.anim_running
        self.anim_toggle_btn.configure(
            text="⏸ Pausar" if self.anim_running else "▶ Continuar")
        if self.anim_running:
            self._schedule_anim()

    def _restart_animation(self):
        self.anim_idx = 0
        self.anim_running = True
        self.anim_toggle_btn.configure(text="⏸ Pausar")
        self._schedule_anim()

    def _schedule_anim(self):
        if self.anim_job is not None:
            self.root.after_cancel(self.anim_job)
            self.anim_job = None
        if self.anim_running:
            self.anim_job = self.root.after(28, self._step_animation)

    def _step_animation(self):
        self.anim_job = None
        step_data = self.current_step_data
        if step_data and step_data.get("t"):
            n_pts = len(step_data["t"])
            self.anim_idx = (self.anim_idx + 2) % n_pts
            self._render_physical_frame()
        if self.anim_running:
            self._schedule_anim()

    def _render_physical_frame(self):
        c = self.phys_canvas
        c.delete("all")
        th = THEMES[self.theme_name]

        w = max(c.winfo_width(), 520)
        h = max(c.winfo_height(), 400)

        step_data = self.current_step_data
        if not step_data or not step_data.get("t"):
            c.create_text(w // 2, h // 2, text="Execute uma simulação para iniciar a animação.",
                          fill=th["muted"], font=("Segoe UI", 11))
            return

        t_arr = step_data["t"]
        y_arr = step_data["y"]
        idx = min(self.anim_idx, len(t_arr) - 1)
        t_now = t_arr[idx]
        y_now = y_arr[idx]
        regime = step_data["regime"]

        # Normaliza amplitude para visualizacao fisica
        y_ref = max(max(abs(v) for v in y_arr[: min(len(y_arr), 150)]), 1e-3)
        if regime == "stable" and abs(step_data["metrics"]["steady_state"]) > 1e-4:
            y_ref = abs(step_data["metrics"]["steady_state"])
        norm = max(min(y_now / y_ref, 2.2), -2.2)

        self.anim_readout_var.set(
            f"t = {t_now:6.3f} s  |  Saída y(t) = {y_now:+.4f}  |  K = {step_data['K']:.2f}")

        # Banner de status fisico no topo do canvas
        if regime == "stable":
            badge_txt = "SISTEMA ESTÁVEL: Energia dissipada, acomodando no regime permanente"
            badge_col = th["ok"]
        elif regime == "marginal":
            badge_txt = "MARGINALMENTE ESTÁVEL: Troca de energia sem amortecimento (oscilação contínua)"
            badge_col = "#ff9800"
        else:
            badge_txt = "SISTEMA INSTÁVEL: Realimentação injeta energia — Saturação / Divergência!"
            badge_col = th["warn"]

        c.create_text(w // 2, 22, text=badge_txt, fill=badge_col,
                      font=("Segoe UI", 10, "bold"))

        if self.active_phys_kind in ("rlc", "rc2", "boost"):
            self._draw_circuit_schematic(c, w, h, th, norm, y_now, regime)
        else:
            self._draw_msd_schematic(c, w, h, th, norm, y_now, regime)

        # Mini osciloscopio sincronizado na base do canvas
        self._draw_mini_scope(c, w, h, th, t_arr, y_arr, idx, badge_col)

    def _draw_circuit_schematic(self, c: tk.Canvas, w: int, h: int, th: dict, norm: float, y_now: float, regime: str):
        cx = w // 2
        top_y = 85
        bot_y = 215
        left_x = cx - 190
        right_x = cx + 190

        # Malha principal
        c.create_line(left_x, top_y, right_x, top_y, fill=th["wire"], width=2)
        c.create_line(left_x, bot_y, right_x, bot_y, fill=th["wire"], width=2)
        c.create_line(left_x, top_y, left_x, bot_y, fill=th["wire"], width=2)

        # Fonte de entrada a esquerda
        mid_y = (top_y + bot_y) // 2
        c.create_oval(left_x - 22, mid_y - 22, left_x + 22, mid_y +
                      22, fill=th["panel"], outline=th["component"], width=2)
        c.create_text(left_x, mid_y - 7, text="+",
                      fill=th["component"], font=("Consolas", 11, "bold"))
        c.create_text(left_x, mid_y + 8, text="-",
                      fill=th["component"], font=("Consolas", 11, "bold"))
        c.create_text(left_x - 45, mid_y, text="Degrau\nVin",
                      fill=th["fg"], font=("Segoe UI", 9))

        # Bloco serie (R + L ou R1 + R2)
        c.create_rectangle(cx - 105, top_y - 16, cx - 25, top_y +
                           16, fill=th["panel"], outline=th["component"], width=2)
        lbl_1 = "R / R1" if self.active_phys_kind != "boost" else "Indutor L"
        c.create_text(cx - 65, top_y, text=lbl_1,
                      fill=th["fg"], font=("Segoe UI", 9, "bold"))

        c.create_rectangle(cx + 15, top_y - 16, cx + 95, top_y +
                           16, fill=th["panel"], outline=th["component"], width=2)
        lbl_2 = "Indutor L" if self.active_phys_kind == "rlc" else (
            "R2" if self.active_phys_kind == "rc2" else "Chave PWM")
        c.create_text(cx + 55, top_y, text=lbl_2,
                      fill=th["fg"], font=("Segoe UI", 9, "bold"))

        # Capacitor de saida a direita com preenchimento proporcional a vC(t)
        cap_y1 = mid_y - 10
        cap_y2 = mid_y + 10
        c.create_line(right_x, top_y, right_x, cap_y1,
                      fill=th["wire"], width=2)
        c.create_line(right_x, cap_y2, right_x,
                      bot_y, fill=th["wire"], width=2)
        c.create_line(right_x - 26, cap_y1, right_x + 26,
                      cap_y1, fill=th["component"], width=3)
        c.create_line(right_x - 26, cap_y2, right_x + 26,
                      cap_y2, fill=th["component"], width=3)

        # Barra visual de carga/tensao no capacitor
        bar_h = 110
        bar_x = right_x + 48
        c.create_rectangle(bar_x, mid_y - bar_h // 2, bar_x + 18,
                           mid_y + bar_h // 2, outline=th["border"], fill=th["panel"])
        fill_px = int(min(abs(norm), 1.4) * (bar_h // 2))
        fill_col = th["warn"] if (
            regime == "unstable" and abs(norm) > 1.2) else th["charge"]
        if norm >= 0:
            c.create_rectangle(bar_x + 2, mid_y - fill_px,
                               bar_x + 16, mid_y, fill=fill_col, outline="")
        else:
            c.create_rectangle(bar_x + 2, mid_y, bar_x + 16,
                               mid_y + fill_px, fill="#ff9800", outline="")
        c.create_text(bar_x + 9, mid_y - bar_h // 2 - 12,
                      text=f"vC = {y_now:.2f}", fill=fill_col, font=("Consolas", 9, "bold"))

        # Pontos animados representando corrente na malha
        phase = (self.anim_idx * 7) % 140
        for offset in range(0, 280, 70):
            px = left_x + 40 + ((offset + phase) % 280)
            c.create_oval(px - 4, top_y - 4, px + 4, top_y +
                          4, fill=th["charge"], outline="")

    def _draw_msd_schematic(self, c: tk.Canvas, w: int, h: int, th: dict, norm: float, y_now: float, regime: str):
        base_y = 175
        wall_x = w // 2 - 220
        rest_x = w // 2 + 10
        disp = int(max(min(norm * 65, 135), -110))
        mass_x = rest_x + disp

        # Parede fixa e piso
        c.create_line(wall_x, base_y - 65, wall_x,
                      base_y + 35, fill=th["wire"], width=4)
        c.create_line(wall_x, base_y + 35, w // 2 + 230,
                      base_y + 35, fill=th["wire"], width=2)

        # Mola em zigue-zague ate o bloco
        spring_y = base_y - 25
        coils = 10
        span = max(mass_x - 35 - wall_x, 20)
        pts = [wall_x, spring_y]
        for i in range(1, coils):
            sx = wall_x + (span * i) / coils
            sy = spring_y + (-10 if i % 2 else 10)
            pts.extend([sx, sy])
        pts.extend([mass_x - 35, spring_y])
        c.create_line(*pts, fill=th["component"], width=2)

        # Amortecedor paralelo abaixo da mola
        damp_y = base_y + 10
        mid_d = wall_x + span // 2
        c.create_line(wall_x, damp_y, mid_d, damp_y, fill=th["muted"], width=2)
        c.create_rectangle(mid_d - 12, damp_y - 8, mid_d +
                           16, damp_y + 8, outline=th["muted"], width=2)
        c.create_line(mid_d + 6, damp_y, mass_x - 35,
                      damp_y, fill=th["muted"], width=2)

        # Linha de referencia x = 0
        c.create_line(rest_x, base_y - 60, rest_x, base_y +
                      35, fill=th["muted"], dash=(3, 3))
        c.create_text(rest_x, base_y - 70, text="x = 0",
                      fill=th["muted"], font=("Consolas", 9))

        # Bloco da massa m
        box_col = th["warn"] if (regime == "unstable" and abs(
            norm) > 1.3) else th["component"]
        c.create_rectangle(mass_x - 35, base_y - 45, mass_x + 35,
                           base_y + 33, fill=th["panel"], outline=box_col, width=3)
        c.create_text(mass_x, base_y - 6,
                      text=f"Massa\nx={y_now:.2f}", fill=th["fg"], font=("Consolas", 9, "bold"))

    def _draw_mini_scope(self, c: tk.Canvas, w: int, h: int, th: dict, t_arr: list, y_arr: list, idx: int, line_col: str):
        sx1, sy1 = 45, h - 145
        sx2, sy2 = w - 35, h - 25
        c.create_rectangle(sx1, sy1, sx2, sy2,
                           fill=th["text_bg"], outline=th["border"])

        t_min, t_max = t_arr[0], max(t_arr[-1], 1e-6)
        y_min, y_max = min(y_arr), max(y_arr)
        if abs(y_max - y_min) < 1e-6:
            y_min -= 1.0
            y_max += 1.0
        pad = 0.12 * (y_max - y_min)
        y_min -= pad
        y_max += pad

        def to_px(tv, yv):
            px = sx1 + ((tv - t_min) / (t_max - t_min)) * (sx2 - sx1)
            py = sy2 - ((yv - y_min) / (y_max - y_min)) * (sy2 - sy1)
            return px, py

        # Eixo zero
        if y_min <= 0.0 <= y_max:
            _, zy = to_px(t_min, 0.0)
            c.create_line(sx1, zy, sx2, zy, fill=th["grid"], dash=(2, 2))

        pts = []
        step = max(1, len(t_arr) // 220)
        for i in range(0, len(t_arr), step):
            pts.extend(to_px(t_arr[i], y_arr[i]))
        if len(pts) >= 4:
            c.create_line(*pts, fill=line_col, width=2)

        # Cursor animado atual
        cx, cy = to_px(t_arr[idx], y_arr[idx])
        c.create_line(cx, sy1, cx, sy2, fill=th["accent"], dash=(2, 2))
        c.create_oval(cx - 5, cy - 5, cx + 5, cy + 5,
                      fill=th["accent"], outline=th["panel"], width=2)

    # --- Eventos da Interface Principal ---

    def _on_preset_selected(self, _event=None):
        num_str, den_str, kmin, kmax, kop = PRESETS[self.preset_var.get()]
        self.num_var.set(num_str)
        self.den_var.set(den_str)
        self.kmin_var.set(str(kmin))
        self.kmax_var.set(str(kmax))
        self.kop_var.set(kop)
        self.run_simulation()

    def _on_comp_toggle(self):
        enabled = self.comp_enabled_var.get()
        self.comp_cb.configure(state="readonly" if enabled else "disabled")
        self.cnum_entry.configure(state="normal" if enabled else "disabled")
        self.cden_entry.configure(state="normal" if enabled else "disabled")
        self.run_simulation()

    def _on_comp_preset_selected(self, _event=None):
        cnum, cden = COMPENSATOR_PRESETS[self.comp_preset_var.get()]
        self.cnum_var.set(cnum)
        self.cden_var.set(cden)
        self.run_simulation()

    def run_simulation(self):
        if not self.engine_path.exists():
            messagebox.showerror(
                "Motor C não encontrado",
                f"Não foi possível localizar '{self.engine_path}'.\n"
                "Compile o motor em C antes de abrir a interface.",
            )
            return

        try:
            num_coeffs = parse_poly_coeffs(self.num_var.get())
            den_coeffs = parse_poly_coeffs(self.den_var.get())

            if self.comp_enabled_var.get():
                cnum_coeffs = parse_poly_coeffs(self.cnum_var.get())
                cden_coeffs = parse_poly_coeffs(self.cden_var.get())
                total_num = poly_mul(num_coeffs, cnum_coeffs)
                total_den = poly_mul(den_coeffs, cden_coeffs)
            else:
                total_num = num_coeffs
                total_den = den_coeffs

            if len(total_den) <= 1:
                raise ValueError(
                    "O denominador total deve ter grau >= 1 (conter 's').")

            num_csv = coeffs_to_csv(total_num)
            den_csv = coeffs_to_csv(total_den)

            kmin = float(self.kmin_var.get())
            kmax = float(self.kmax_var.get())
            tmax = float(self.tmax_var.get())
            if kmax <= kmin or tmax < 0.0:
                raise ValueError("Verifique se K_máx > K_mín e T_sim >= 0.")
        except ValueError as err:
            messagebox.showwarning("Entrada Inválida", str(err))
            return

        self.last_num_csv = num_csv
        self.last_den_csv = den_csv

        self.kop_slider.configure(from_=kmin, to=kmax)
        current_k = self.kop_var.get()
        if current_k < kmin or current_k > kmax:
            current_k = kmin + 0.15 * (kmax - kmin)
            self.kop_var.set(current_k)

        cmd = [
            str(self.engine_path),
            "--num", num_csv,
            "--den", den_csv,
            "--kmin", str(kmin),
            "--kmax", str(kmax),
            "--steps", "500",
            "--kstep", str(current_k),
            "--tmax", str(tmax),
            "--out", str(self.json_path),
        ]

        self.status_var.set(
            "Executando motor numérico e integrador RK4 em C...")
        self.root.update_idletasks()

        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            messagebox.showerror(
                "Erro no Motor C", res.stderr or "Falha desconhecida ao calcular.")
            self.status_var.set("Erro na execução.")
            return

        self.current_data = self._read_json_safe(self.json_path)
        self.current_step_data = self.current_data.get("step_response")

        self._draw_root_locus()
        self._update_operating_point()
        self._draw_step_response()
        self._restart_animation()

        comp_tag = " [COM COMPENSADOR C(s)]" if self.comp_enabled_var.get(
        ) else ""
        self.status_var.set(
            f"Expandido{comp_tag}: N(s) = {format_poly(total_num)}  |  D(s) = {format_poly(total_den)}"
        )

    def _refresh_step_response_only(self):
        if not self.engine_path.exists() or not self.current_data:
            return

        k_val = self.kop_var.get()
        try:
            tmax = float(self.tmax_var.get())
        except ValueError:
            tmax = 0.0

        cmd = [
            str(self.engine_path),
            "--step-only",
            "--num", self.last_num_csv,
            "--den", self.last_den_csv,
            "--kstep", str(k_val),
            "--tmax", str(tmax),
            "--out", str(self.step_json_path),
        ]

        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode == 0 and self.step_json_path.exists():
            payload = self._read_json_safe(self.step_json_path)
            self.current_step_data = payload.get("step_response")
        else:
            self.current_step_data = None

        self._update_operating_point()
        self._draw_step_response()
        self._restart_animation()

    def _style_axis(self, ax, th: dict):
        ax.set_facecolor(th["plot_bg"])
        ax.tick_params(colors=th["fg"], labelsize=9)
        ax.xaxis.label.set_color(th["fg"])
        ax.yaxis.label.set_color(th["fg"])
        ax.title.set_color(th["fg"])
        for spine in ax.spines.values():
            spine.set_color(th["border"])
        ax.grid(True, linestyle=":", color=th["grid"], alpha=0.75)

    def _draw_design_specs(self, xlim: tuple[float, float], ylim: tuple[float, float]):
        mp_txt = self.mp_spec_var.get().strip()
        ts_txt = self.ts_spec_var.get().strip()

        if mp_txt:
            try:
                mp = float(mp_txt)
                if 0.0 < mp < 100.0:
                    ln_mp = math.log(mp / 100.0)
                    zeta_min = -ln_mp / math.sqrt(math.pi ** 2 + ln_mp ** 2)
                    theta = math.acos(zeta_min)
                    ray_len = max(abs(xlim[0]), abs(
                        ylim[0]), abs(ylim[1])) * 1.8
                    x_end = -ray_len * math.cos(theta)
                    y_end = ray_len * math.sin(theta)
                    self.ax_rlocus.plot(
                        [0.0, x_end], [0.0, y_end],
                        linestyle="-.", color="#ba68c8", linewidth=1.1,
                        label=f"Mp ≤ {mp:g}% (ζ ≥ {zeta_min:.2f})",
                    )
                    self.ax_rlocus.plot(
                        [0.0, x_end], [0.0, -y_end],
                        linestyle="-.", color="#ba68c8", linewidth=1.1,
                    )
            except ValueError:
                pass

        if ts_txt:
            try:
                ts = float(ts_txt)
                if ts > 0.0:
                    sigma_req = -4.0 / ts
                    self.ax_rlocus.axvline(
                        sigma_req,
                        linestyle="--", color="#26c6da", linewidth=1.2,
                        label=f"ts ≤ {ts:g}s (σ ≤ {sigma_req:.2f})",
                    )
            except ValueError:
                pass

    def _draw_root_locus(self):
        data = self.current_data
        if not data:
            return

        th = THEMES[self.theme_name]
        self.ax_rlocus.clear()
        self._style_axis(self.ax_rlocus, th)

        poles = data["open_loop"]["poles"]
        zeros = data["open_loop"]["zeros"]
        centroid = data["asymptotes"]["centroid"]
        angles_deg = data["asymptotes"]["angles_deg"]
        loci = data["loci"]
        num_branches = len(loci[0]["roots"])

        all_re = [p["re"] for p in poles] + [z["re"] for z in zeros]
        all_im = [p["im"] for p in poles] + [z["im"] for z in zeros]
        for step in loci:
            for r in step["roots"]:
                all_re.append(r["re"])
                all_im.append(r["im"])

        span_re = max(max(all_re) - min(all_re), 2.0)
        span_im = max(max(all_im) - min(all_im), 2.0)
        xlim = (min(min(all_re) - 0.25 * span_re, -1.0),
                max(max(all_re) + 0.25 * span_re, 1.0))
        ylim = (min(min(all_im) - 0.25 * span_im, -1.0),
                max(max(all_im) + 0.25 * span_im, 1.0))
        max_span = max(xlim[1] - xlim[0], ylim[1] - ylim[0])

        self.ax_rlocus.axvspan(
            0, xlim[1], color=th["unstable_fill"], alpha=0.25)
        self.ax_rlocus.axhline(0, color=th["muted"], linewidth=0.9)
        self.ax_rlocus.axvline(0, color="#ef5350", linewidth=1.1, alpha=0.85)

        if angles_deg:
            ray_len = max_span * 2.0
            for deg in angles_deg:
                rad = math.radians(deg)
                self.ax_rlocus.plot(
                    [centroid, centroid + ray_len * math.cos(rad)],
                    [0.0, ray_len * math.sin(rad)],
                    linestyle="--",
                    color=th["muted"],
                    linewidth=0.9,
                )

        self._draw_design_specs(xlim, ylim)

        colors = plt.cm.tab10.colors if self.theme_name == "light" else (
            "#4fc3f7", "#ffb74d", "#81c784", "#f06292", "#ba68c8", "#4dd0e1", "#ffd54f"
        )
        jump_threshold = 0.25 * max_span
        for b in range(num_branches):
            b_re, b_im = [], []
            for idx, step in enumerate(loci):
                re, im = step["roots"][b]["re"], step["roots"][b]["im"]
                if idx > 0:
                    prev = loci[idx - 1]["roots"][b]
                    if math.hypot(re - prev["re"], im - prev["im"]) > jump_threshold:
                        b_re.append(float("nan"))
                        b_im.append(float("nan"))
                b_re.append(re)
                b_im.append(im)
            self.ax_rlocus.plot(
                b_re, b_im, color=colors[b % len(colors)], linewidth=2.1)

        if poles:
            self.ax_rlocus.scatter(
                [p["re"] for p in poles],
                [p["im"] for p in poles],
                marker="x",
                s=95,
                linewidths=2.2,
                color="#ff5252",
                zorder=5,
                label="Polos (MA)",
            )
        if zeros:
            self.ax_rlocus.scatter(
                [z["re"] for z in zeros],
                [z["im"] for z in zeros],
                marker="o",
                s=95,
                facecolors="none",
                edgecolors="#4fc3f7" if self.theme_name == "dark" else "#1976d2",
                linewidths=2.2,
                zorder=5,
                label="Zeros (MA)",
            )

        self.closed_loop_markers, = self.ax_rlocus.plot(
            [],
            [],
            marker="*",
            linestyle="None",
            markersize=13,
            markerfacecolor="#ffca28",
            markeredgecolor="#111111",
            markeredgewidth=1.1,
            zorder=8,
            label="Polos MF (K_op)",
        )

        self.ax_rlocus.set_xlim(xlim)
        self.ax_rlocus.set_ylim(ylim)
        title_suffix = " (Compensado)" if self.comp_enabled_var.get() else ""
        self.ax_rlocus.set_title(
            f"Lugar das Raízes{title_suffix}", fontsize=11, fontweight="bold")
        self.ax_rlocus.set_xlabel("Eixo Real — σ")
        self.ax_rlocus.set_ylabel("Eixo Imaginário — jω")
        leg = self.ax_rlocus.legend(
            loc="upper left", fontsize=8, framealpha=0.88)
        leg.get_frame().set_facecolor(th["panel"])
        leg.get_frame().set_edgecolor(th["border"])
        for txt in leg.get_texts():
            txt.set_color(th["fg"])

    def _draw_step_response(self):
        th = THEMES[self.theme_name]
        self.ax_time.clear()
        self._style_axis(self.ax_time, th)
        step_data = self.current_step_data

        if not step_data or not step_data.get("t"):
            self.ax_time.text(
                0.5,
                0.5,
                "Simulação temporal indisponível\n(Verifique se grau(N_total) ≤ grau(D_total)).",
                ha="center",
                va="center",
                fontsize=10,
                color=th["muted"],
            )
            self.ax_time.set_title(
                "Resposta ao Degrau Unitário y(t)", fontsize=11, fontweight="bold")
            self.canvas.draw_idle()
            return

        t = step_data["t"]
        y = step_data["y"]
        regime = step_data["regime"]
        metrics = step_data["metrics"]
        k_val = step_data["K"]

        if regime == "stable":
            curve_color = "#4fc3f7" if self.theme_name == "dark" else "#1565c0"
            regime_label = "Estável"
        elif regime == "marginal":
            curve_color = "#ffb74d" if self.theme_name == "dark" else "#ef6c00"
            regime_label = "Marginalmente Estável"
        else:
            curve_color = "#ff5252" if self.theme_name == "dark" else "#c62828"
            regime_label = "Instável"

        self.ax_time.axhline(0, color=th["muted"], linewidth=0.8)
        self.ax_time.plot(t, y, color=curve_color,
                          linewidth=2.2, label=f"y(t) — {regime_label}")

        if regime == "stable":
            y_inf = metrics["steady_state"]
            band = 0.02 * abs(y_inf) if abs(y_inf) > 1e-6 else 0.02
            ok_col = "#69f0ae" if self.theme_name == "dark" else "#2e7d32"
            self.ax_time.axhline(y_inf, color=ok_col, linestyle="--",
                                 linewidth=1.1, label=f"Regime y∞ = {y_inf:.3f}")
            self.ax_time.axhspan(y_inf - band, y_inf + band,
                                 color=ok_col, alpha=0.16, label="Faixa ±2%")

            if metrics["overshoot_pct"] > 0.1:
                self.ax_time.plot(
                    metrics["peak_time"],
                    metrics["peak_value"],
                    "o",
                    color="#ff5252",
                    markersize=6,
                    label=f"Pico ({metrics['overshoot_pct']:.1f}%)",
                )

        self.ax_time.set_title(
            f"Resposta ao Degrau Unitário (K = {k_val:.2f})", fontsize=11, fontweight="bold")
        self.ax_time.set_xlabel("Tempo (s)")
        self.ax_time.set_ylabel("Amplitude y(t)")
        leg = self.ax_time.legend(loc="best", fontsize=8, framealpha=0.88)
        leg.get_frame().set_facecolor(th["panel"])
        leg.get_frame().set_edgecolor(th["border"])
        for txt in leg.get_texts():
            txt.set_color(th["fg"])
        self.canvas.draw_idle()

    def _on_slider_moved(self, _val=None):
        self._update_operating_point()

    def _on_slider_released(self, _event=None):
        self._refresh_step_response_only()

    def _on_plot_click(self, event):
        if event.inaxes != self.ax_rlocus or not self.current_data or event.xdata is None:
            return
        best_dist = float("inf")
        best_k = None
        for step in self.current_data["loci"]:
            for r in step["roots"]:
                dist = math.hypot(r["re"] - event.xdata, r["im"] - event.ydata)
                if dist < best_dist:
                    best_dist = dist
                    best_k = step["K"]
        if best_k is not None:
            self.kop_var.set(best_k)
            self._refresh_step_response_only()

    def _update_operating_point(self):
        if not self.current_data or self.closed_loop_markers is None:
            return

        target_k = self.kop_var.get()
        loci = self.current_data["loci"]
        closest_step = min(loci, key=lambda s: abs(s["K"] - target_k))
        roots = closest_step["roots"]

        self.kop_label.configure(text=f"K = {target_k:.2f}")

        re_list = [r["re"] for r in roots]
        im_list = [r["im"] for r in roots]
        self.closed_loop_markers.set_data(re_list, im_list)
        self.canvas.draw_idle()

        is_unstable = any(r["re"] > 1e-6 for r in roots)
        is_marginal = (not is_unstable) and any(
            abs(r["re"]) <= 1e-6 for r in roots)
        regime_txt = "INSTÁVEL (Re > 0)" if is_unstable else (
            "MARGINAL (Re = 0)" if is_marginal else "ESTÁVEL (Re < 0)")

        lines = [
            f"Ganho Operação: K = {target_k:.4f}",
            f"Compensador C(s): {'ATIVO' if self.comp_enabled_var.get() else 'Desligado'}",
            f"Regime: {regime_txt}",
            "-" * 35,
            "Métricas Temporais (Degrau):",
        ]

        step_data = self.current_step_data
        if step_data and step_data.get("regime") == "stable":
            m = step_data["metrics"]
            lines.extend([
                f"  Valor Final (y∞) : {m['steady_state']:.4f}",
                f"  Erro Estac. (ess): {m['steady_state_error']:.4f}",
                f"  Sobressinal (Mp) : {m['overshoot_pct']:.2f} %",
                f"  Tempo Pico (tp)  : {m['peak_time']:.3f} s",
                f"  Tempo Subida (tr): {m['rise_time']:.3f} s",
                f"  Acomodação (ts2%): {m['settling_time']:.3f} s",
            ])
        elif step_data and step_data.get("regime") == "marginal":
            lines.append("  Oscilação sustentada (não acomoda)")
        elif step_data and step_data.get("regime") == "unstable":
            lines.append("  Sistema diverge (sem regime perm.)")
        else:
            lines.append("  Aguardando simulação...")

        lines.extend([
            "-" * 35,
            "Polos de Malha Fechada (aprox.):",
        ])
        for idx, r in enumerate(roots, start=1):
            wn, zeta = compute_damping_and_wn(r["re"], r["im"])
            sign = "+" if r["im"] >= 0 else "-"
            lines.append(f"p{idx} = {r['re']:+.3f} {sign} j{abs(r['im']):.3f}")
            lines.append(f"     ζ = {zeta:.3f} | ωn = {wn:.3f} rad/s")

        self.telemetry_text.configure(state=tk.NORMAL)
        self.telemetry_text.delete("1.0", tk.END)
        self.telemetry_text.insert(tk.END, "\n".join(lines))
        self.telemetry_text.configure(state=tk.DISABLED)


if __name__ == "__main__":
    root = tk.Tk()
    app = RootLocusApp(root)
    root.mainloop()
