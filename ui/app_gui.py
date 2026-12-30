import cmath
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
    "PI Clássico: (s + 1) / s": ("s + 1", "s"),
    "PD Clássico: (s + 4) / 1": ("s + 4", "1"),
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


def build_pid_polynomials(kp: float, ki: float, kd: float, n_filter: float) -> tuple[list[float], list[float], list[complex]]:
    if n_filter < 0.0:
        raise ValueError("O filtro derivativo N deve ser >= 0.")
    tau_f = (1.0 / n_filter) if n_filter > 1e-9 else 0.0

    has_i = abs(ki) > 1e-12
    has_d = abs(kd) > 1e-12

    if not has_i and not has_d:
        nc = [kp]
        dc = [1.0]
    elif has_i and not has_d:
        nc = [ki, kp]
        dc = [0.0, 1.0]
    elif not has_i and has_d:
        nc = [kp, kp * tau_f + kd]
        dc = [1.0, tau_f] if tau_f > 0.0 else [1.0]
    else:
        nc = [ki, kp + ki * tau_f, kp * tau_f + kd]
        dc = [0.0, 1.0, tau_f] if tau_f > 0.0 else [0.0, 1.0]

    nc = poly_trim(nc)
    dc = poly_trim(dc)

    zeros: list[complex] = []
    if len(nc) == 2 and abs(nc[1]) > 1e-12:
        zeros.append(complex(-nc[0] / nc[1], 0.0))
    elif len(nc) == 3 and abs(nc[2]) > 1e-12:
        a, b, c = nc[2], nc[1], nc[0]
        disc = cmath.sqrt(b * b - 4.0 * a * c)
        zeros.append((-b + disc) / (2.0 * a))
        zeros.append((-b - disc) / (2.0 * a))

    return nc, dc, zeros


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
            "Root Locus & Control Systems Analyzer — v3.2 (C99 Routh-Hurwitz & Nyquist + PID + Kirchhoff)")
        self.root.geometry("1420x870")
        self.root.minsize(1180, 730)

        self.theme_name = "dark"
        self.style = ttk.Style()
        self.style.theme_use("clam")

        self.root_dir = Path(__file__).resolve().parent.parent
        exe_name = "rlocus_engine.exe" if sys.platform.startswith(
            "win") else "rlocus_engine"
        self.engine_path = self.root_dir / exe_name

        temp_dir = Path(tempfile.gettempdir())
        self.json_path = temp_dir / "rlocus_output.json"
        self.step_json_path = temp_dir / "rlocus_step_output.json"

        self.current_data = None
        self.current_step_data = None
        self.current_stability_data = None
        self.last_num_csv = "1"
        self.last_den_csv = "0,8,6,1"
        self.last_pid_zeros: list[complex] = []

        self.closed_loop_markers = None
        self.rlocus_unstable_patch = None
        self.ax_rlocus = None
        self.ax_time = None

        # Estado de zoom interativo, pan e mira de coordenadas
        self._default_limits = {}
        self._pan_state = None
        self._crosshairs = {}
        self._last_sim_status = "Pronto."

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
        self.ctrl_frame = ttk.LabelFrame(
            self.root,
            text="Configuração do Sistema em Malha Aberta: K · C(s) · G(s)H(s)",
            padding=10,
        )
        self.ctrl_frame.pack(side=tk.TOP, fill=tk.X, padx=10, pady=(10, 5))

        # Linha 0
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

        # Linha 1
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

        # Linha 2: Controlador C(s)
        comp_bar = ttk.Frame(self.ctrl_frame)
        comp_bar.grid(row=2, column=0, columnspan=11, sticky="ew", pady=(4, 2))

        self.comp_enabled_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            comp_bar,
            text="Ativar Controlador C(s)",
            variable=self.comp_enabled_var,
            command=self._on_comp_toggle,
        ).pack(side=tk.LEFT, padx=(0, 12))

        ttk.Label(comp_bar, text="Modo:").pack(side=tk.LEFT, padx=(0, 4))
        self.comp_mode_var = tk.StringVar(value="pid")
        self.rb_pid = ttk.Radiobutton(
            comp_bar,
            text="Sintonia PID Real (Kp, Ki, Kd)",
            variable=self.comp_mode_var,
            value="pid",
            command=self._on_comp_mode_changed,
            state="disabled",
        )
        self.rb_pid.pack(side=tk.LEFT, padx=(0, 10))

        self.rb_poly = ttk.Radiobutton(
            comp_bar,
            text="Polinomial C(s) = Nc(s)/Dc(s)",
            variable=self.comp_mode_var,
            value="poly",
            command=self._on_comp_mode_changed,
            state="disabled",
        )
        self.rb_poly.pack(side=tk.LEFT, padx=(0, 12))

        # Sub-painel PID
        self.pid_panel = ttk.Frame(self.ctrl_frame)
        self.pid_panel.grid(row=3, column=0, columnspan=11,
                            sticky="ew", pady=(2, 2))

        self.kp_var = tk.DoubleVar(value=6.0)
        self.ki_var = tk.DoubleVar(value=2.0)
        self.kd_var = tk.DoubleVar(value=1.5)
        self.nfilt_var = tk.StringVar(value="25.0")
        self.pid_widgets = []

        ttk.Label(self.pid_panel, text="Kp (Proporcional):", font=(
            "Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        self.kp_scale = ttk.Scale(self.pid_panel, from_=0.0, to=40.0,
                                  variable=self.kp_var, length=125, command=lambda _: self._on_pid_slide())
        self.kp_scale.pack(side=tk.LEFT, padx=(0, 4))
        self.kp_scale.bind("<ButtonRelease-1>",
                           lambda _: self.run_simulation())
        self.kp_entry = ttk.Entry(
            self.pid_panel, textvariable=self.kp_var, width=6)
        self.kp_entry.pack(side=tk.LEFT, padx=(0, 12))
        self.kp_entry.bind("<Return>", lambda _: self.run_simulation())

        ttk.Label(self.pid_panel, text="Ki (Integrativo):", font=(
            "Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        self.ki_scale = ttk.Scale(self.pid_panel, from_=0.0, to=30.0,
                                  variable=self.ki_var, length=125, command=lambda _: self._on_pid_slide())
        self.ki_scale.pack(side=tk.LEFT, padx=(0, 4))
        self.ki_scale.bind("<ButtonRelease-1>",
                           lambda _: self.run_simulation())
        self.ki_entry = ttk.Entry(
            self.pid_panel, textvariable=self.ki_var, width=6)
        self.ki_entry.pack(side=tk.LEFT, padx=(0, 12))
        self.ki_entry.bind("<Return>", lambda _: self.run_simulation())

        ttk.Label(self.pid_panel, text="Kd (Derivativo):", font=(
            "Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        self.kd_scale = ttk.Scale(self.pid_panel, from_=0.0, to=20.0,
                                  variable=self.kd_var, length=125, command=lambda _: self._on_pid_slide())
        self.kd_scale.pack(side=tk.LEFT, padx=(0, 4))
        self.kd_scale.bind("<ButtonRelease-1>",
                           lambda _: self.run_simulation())
        self.kd_entry = ttk.Entry(
            self.pid_panel, textvariable=self.kd_var, width=6)
        self.kd_entry.pack(side=tk.LEFT, padx=(0, 12))
        self.kd_entry.bind("<Return>", lambda _: self.run_simulation())

        ttk.Label(self.pid_panel,
                  text="Filtro N (rad/s):").pack(side=tk.LEFT, padx=(0, 4))
        self.nfilt_entry = ttk.Entry(
            self.pid_panel, textvariable=self.nfilt_var, width=6)
        self.nfilt_entry.pack(side=tk.LEFT, padx=(0, 8))
        self.nfilt_entry.bind("<Return>", lambda _: self.run_simulation())

        self.pid_reset_btn = ttk.Button(
            self.pid_panel, text="Zerar Ki/Kd (Só P)", command=self._set_p_only)
        self.pid_reset_btn.pack(side=tk.LEFT)

        self.pid_widgets.extend([
            self.kp_scale, self.kp_entry,
            self.ki_scale, self.ki_entry,
            self.kd_scale, self.kd_entry,
            self.nfilt_entry, self.pid_reset_btn,
        ])
        for w in self.pid_widgets:
            w.configure(state="disabled")

        # Sub-painel Polinomial
        self.poly_panel = ttk.Frame(self.ctrl_frame)
        ttk.Label(self.poly_panel, text="Estrutura:").pack(
            side=tk.LEFT, padx=(0, 6))
        self.comp_preset_var = tk.StringVar(
            value=list(COMPENSATOR_PRESETS.keys())[1])
        self.comp_cb = ttk.Combobox(
            self.poly_panel,
            textvariable=self.comp_preset_var,
            values=list(COMPENSATOR_PRESETS.keys()),
            width=36,
            state="disabled",
        )
        self.comp_cb.pack(side=tk.LEFT, padx=(0, 12))
        self.comp_cb.bind("<<ComboboxSelected>>",
                          self._on_comp_preset_selected)

        ttk.Label(self.poly_panel, text="Num Nc(s):").pack(
            side=tk.LEFT, padx=(0, 4))
        self.cnum_var = tk.StringVar(value="s + 2")
        self.cnum_entry = ttk.Entry(
            self.poly_panel, textvariable=self.cnum_var, width=20, state="disabled")
        self.cnum_entry.pack(side=tk.LEFT, padx=(0, 12))

        ttk.Label(self.poly_panel, text="Den Dc(s):").pack(
            side=tk.LEFT, padx=(0, 4))
        self.cden_var = tk.StringVar(value="s + 10")
        self.cden_entry = ttk.Entry(
            self.poly_panel, textvariable=self.cden_var, width=20, state="disabled")
        self.cden_entry.pack(side=tk.LEFT)

        # Linha 4: Slider de Ganho de Operacao K_op
        slider_frame = ttk.Frame(self.ctrl_frame)
        slider_frame.grid(row=4, column=0, columnspan=11,
                          sticky="ew", pady=(6, 0))

        self.kop_title_lbl = ttk.Label(
            slider_frame, text="Ganho de Operação (K_op):")
        self.kop_title_lbl.pack(side=tk.LEFT, padx=(0, 8))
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

        # Notebook principal (3 Abas)
        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(side=tk.TOP, fill=tk.BOTH,
                           expand=True, padx=10, pady=5)

        # --- ABA 1: Lugar das Raizes & Resposta Temporal ---
        tab_plots = ttk.Frame(self.notebook)
        self.notebook.add(
            tab_plots, text="  1. Lugar das Raízes & Resposta Temporal  ")

        main_pane = ttk.PanedWindow(tab_plots, orient=tk.HORIZONTAL)
        main_pane.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)

        plot_frame = ttk.Frame(main_pane)
        main_pane.add(plot_frame, weight=4)

        self.fig, (self.ax_rlocus, self.ax_time) = plt.subplots(
            1, 2, figsize=(10.6, 5.1), dpi=100)
        self.fig.subplots_adjust(
            left=0.07, right=0.97, top=0.90, bottom=0.12, wspace=0.25)

        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.toolbar = NavigationToolbar2Tk(self.canvas, plot_frame)
        self.toolbar.update()

        self._bind_interactive_plot(self.canvas)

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

        # --- ABA 2: Construtor Fisico & Animacao ---
        tab_phys = ttk.Frame(self.notebook)
        self.notebook.add(
            tab_phys, text="  2. Construtor Físico (Kirchhoff / Mecânica) & Animação  ")

        phys_pane = ttk.PanedWindow(tab_phys, orient=tk.HORIZONTAL)
        phys_pane.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)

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

        # --- ABA 3: Estabilidade Cruzada (Routh-Hurwitz & Nyquist em C99) ---
        tab_stab = ttk.Frame(self.notebook)
        self.notebook.add(
            tab_stab, text="  3. Estabilidade Cruzada (Routh-Hurwitz & Nyquist)  ")

        stab_pane = ttk.PanedWindow(tab_stab, orient=tk.HORIZONTAL)
        stab_pane.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)

        routh_frame = ttk.LabelFrame(
            stab_pane, text="Critério Algébrico de Routh-Hurwitz (Motor C99)", padding=10)
        stab_pane.add(routh_frame, weight=2)

        self.routh_text = tk.Text(
            routh_frame,
            width=48,
            font=("Consolas", 10),
            state=tk.DISABLED,
            relief=tk.FLAT,
            wrap=tk.NONE,
        )
        self.routh_text.pack(fill=tk.BOTH, expand=True)

        nyq_frame = ttk.LabelFrame(
            stab_pane, text="Diagrama Polar de Nyquist & Margens de Robustez (Motor C99)", padding=10)
        stab_pane.add(nyq_frame, weight=3)

        nyq_ctrl = ttk.Frame(nyq_frame)
        nyq_ctrl.pack(fill=tk.X, pady=(0, 4))

        self.nyq_zoom_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(
            nyq_ctrl,
            text="Focar Região Crítica (-1 + j0) e Círculo Unitário",
            variable=self.nyq_zoom_var,
            command=self._draw_nyquist_plot,
        ).pack(side=tk.LEFT)

        self.nyq_summary_var = tk.StringVar(value="Z = N + P")
        ttk.Label(nyq_ctrl, textvariable=self.nyq_summary_var,
                  font=("Consolas", 10, "bold")).pack(side=tk.RIGHT)

        self.fig_nyq, self.ax_nyq = plt.subplots(figsize=(6.2, 4.8), dpi=100)
        self.fig_nyq.subplots_adjust(
            left=0.11, right=0.96, top=0.90, bottom=0.12)

        self.canvas_nyq = FigureCanvasTkAgg(self.fig_nyq, master=nyq_frame)
        self.canvas_nyq.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.toolbar_nyq = NavigationToolbar2Tk(self.canvas_nyq, nyq_frame)
        self.toolbar_nyq.update()

        self._bind_interactive_plot(self.canvas_nyq)

        # Barra de status inferior (com coordenadas do cursor a direita)
        status_container = ttk.Frame(self.root)
        status_container.pack(side=tk.BOTTOM, fill=tk.X)

        self.status_var = tk.StringVar(value="Pronto.")
        status_bar = ttk.Label(status_container, textvariable=self.status_var,
                               relief=tk.SUNKEN, anchor="w", padding=(8, 3))
        status_bar.pack(side=tk.LEFT, fill=tk.X, expand=True)

        self.coord_var = tk.StringVar(
            value="Scroll: Zoom | Arrastar: Mover | Duplo-clique: Reset")
        coord_bar = ttk.Label(
            status_container,
            textvariable=self.coord_var,
            relief=tk.SUNKEN,
            anchor="e",
            font=("Consolas", 9, "bold"),
            padding=(10, 3),
        )
        coord_bar.pack(side=tk.RIGHT)

        self.root.protocol("WM_DELETE_WINDOW", self._on_close)

    def _on_close(self):
        if self.anim_job is not None:
            self.root.after_cancel(self.anim_job)
        self.root.destroy()

    # --- Zoom Interativo, Pan e Leitura de Coordenadas ---

    def _bind_interactive_plot(self, canvas: FigureCanvasTkAgg):
        canvas.mpl_connect("scroll_event", self._on_plot_scroll)
        canvas.mpl_connect("button_press_event", self._on_plot_press)
        canvas.mpl_connect("motion_notify_event", self._on_plot_motion)
        canvas.mpl_connect("button_release_event", self._on_plot_release)
        canvas.mpl_connect("axes_leave_event", self._on_plot_leave)

    def _ensure_crosshair(self, ax):
        if ax not in self._crosshairs:
            th = THEMES[self.theme_name]
            vline = ax.axvline(
                0.0, color=th["accent"], linestyle=":", linewidth=0.9, alpha=0.75, visible=False, zorder=15)
            hline = ax.axhline(
                0.0, color=th["accent"], linestyle=":", linewidth=0.9, alpha=0.75, visible=False, zorder=15)
            self._crosshairs[ax] = (vline, hline)
        return self._crosshairs[ax]

    def _sync_dynamic_overlays(self, ax):
        if ax is self.ax_rlocus and self.rlocus_unstable_patch is not None:
            _, x_max = ax.get_xlim()
            x_right = max(x_max, 0.0)
            xy = self.rlocus_unstable_patch.get_xy()
            if len(xy) >= 4:
                xy[2, 0] = x_right
                xy[3, 0] = x_right
                self.rlocus_unstable_patch.set_xy(xy)

    def _on_plot_scroll(self, event):
        ax = event.inaxes
        if ax is None or event.xdata is None or event.ydata is None:
            return

        # Evita conflito se o usuario ativou Zoom/Pan nativo da barra inferior
        if getattr(self.toolbar, "mode", "") or getattr(self.toolbar_nyq, "mode", ""):
            return

        scale = 0.80 if event.button == "up" else 1.25
        cur_xmin, cur_xmax = ax.get_xlim()
        cur_ymin, cur_ymax = ax.get_ylim()

        xdata, ydata = event.xdata, event.ydata
        new_xmin = xdata - (xdata - cur_xmin) * scale
        new_xmax = xdata + (cur_xmax - xdata) * scale
        new_ymin = ydata - (ydata - cur_ymin) * scale
        new_ymax = ydata + (cur_ymax - ydata) * scale

        if (new_xmax - new_xmin) < 1e-7 or (new_ymax - new_ymin) < 1e-7:
            return

        ax.set_xlim(new_xmin, new_xmax)
        ax.set_ylim(new_ymin, new_ymax)
        self._sync_dynamic_overlays(ax)
        ax.figure.canvas.draw_idle()
        self._update_cursor_readout(ax, xdata, ydata)

    def _on_plot_press(self, event):
        ax = event.inaxes
        if ax is None or event.xdata is None or event.ydata is None:
            return

        if getattr(self.toolbar, "mode", "") or getattr(self.toolbar_nyq, "mode", ""):
            return

        if event.dblclick:
            if ax in self._default_limits:
                xlim, ylim = self._default_limits[ax]
                ax.set_xlim(xlim)
                ax.set_ylim(ylim)
                self._sync_dynamic_overlays(ax)
                ax.figure.canvas.draw_idle()
            self._pan_state = None
            return

        if event.button in (1, 2, 3):
            self._pan_state = {
                "ax": ax,
                "button": event.button,
                "start_x": event.x,
                "start_y": event.y,
                "last_x": event.x,
                "last_y": event.y,
                "xdata": event.xdata,
                "ydata": event.ydata,
                "moved": False,
            }

    def _on_plot_motion(self, event):
        ax = event.inaxes

        if self._pan_state is not None:
            pan_ax = self._pan_state["ax"]
            if event.x is not None and event.y is not None:
                if math.hypot(event.x - self._pan_state["start_x"], event.y - self._pan_state["start_y"]) > 4.0:
                    self._pan_state["moved"] = True

                if self._pan_state["moved"]:
                    inv = pan_ax.transData.inverted()
                    x0, y0 = inv.transform(
                        (self._pan_state["last_x"], self._pan_state["last_y"]))
                    x1, y1 = inv.transform((event.x, event.y))
                    dx = x0 - x1
                    dy = y0 - y1

                    cur_xmin, cur_xmax = pan_ax.get_xlim()
                    cur_ymin, cur_ymax = pan_ax.get_ylim()
                    pan_ax.set_xlim(cur_xmin + dx, cur_xmax + dx)
                    pan_ax.set_ylim(cur_ymin + dy, cur_ymax + dy)
                    self._sync_dynamic_overlays(pan_ax)

                    self._pan_state["last_x"] = event.x
                    self._pan_state["last_y"] = event.y
                    pan_ax.figure.canvas.draw_idle()

        if ax is None or event.xdata is None or event.ydata is None:
            return

        vline, hline = self._ensure_crosshair(ax)
        vline.set_xdata([event.xdata, event.xdata])
        hline.set_ydata([event.ydata, event.ydata])
        vline.set_visible(True)
        hline.set_visible(True)
        ax.figure.canvas.draw_idle()

        self._update_cursor_readout(ax, event.xdata, event.ydata)

    def _on_plot_release(self, event):
        if self._pan_state is None:
            return

        state = self._pan_state
        self._pan_state = None

        # Clique simples sem arrastar no Lugar das Raizes: escolhe K_op mais proximo
        if state["button"] == 1 and not state["moved"] and state["ax"] is self.ax_rlocus:
            self._select_nearest_k_at(state["xdata"], state["ydata"])

    def _on_plot_leave(self, event):
        ax = event.inaxes
        if ax in self._crosshairs:
            vline, hline = self._crosshairs[ax]
            vline.set_visible(False)
            hline.set_visible(False)
            ax.figure.canvas.draw_idle()
        self.coord_var.set(
            "Scroll: Zoom | Arrastar: Mover | Duplo-clique: Reset")

    def _update_cursor_readout(self, ax, x: float, y: float):
        if ax is self.ax_rlocus:
            wn, zeta = compute_damping_and_wn(x, y)
            sgn = "+" if y >= 0 else "-"
            self.coord_var.set(
                f"Plano-s: {x:+.3f} {sgn} j{abs(y):.3f}  |  ωn = {wn:.3f} rad/s, ζ = {zeta:.3f}"
            )
        elif ax is self.ax_time:
            self.coord_var.set(
                f"Tempo: t = {x:.4f} s  |  Amplitude: y(t) = {y:+.4f}")
        elif ax is self.ax_nyq:
            mag = math.hypot(x, y)
            mag_db = 20.0 * math.log10(max(mag, 1e-12))
            ang_deg = math.degrees(math.atan2(y, x))
            self.coord_var.set(
                f"Nyquist: Re = {x:+.3f}, Im = {y:+.3f}  |  |L| = {mag:.3f} ({mag_db:+.1f} dB), ∠ = {ang_deg:+.1f}°"
            )

    def _select_nearest_k_at(self, xdata: float, ydata: float):
        if not self.current_data or xdata is None or ydata is None:
            return
        best_dist = float("inf")
        best_k = None
        for step in self.current_data["loci"]:
            for r in step["roots"]:
                dist = math.hypot(r["re"] - xdata, r["im"] - ydata)
                if dist < best_dist:
                    best_dist = dist
                    best_k = step["K"]
        if best_k is not None:
            self.kop_var.set(best_k)
            self._refresh_step_response_only()

    # --- Controle PID e Compensador ---

    def _on_pid_slide(self):
        self.kp_var.set(round(self.kp_var.get(), 2))
        self.ki_var.set(round(self.ki_var.get(), 2))
        self.kd_var.set(round(self.kd_var.get(), 2))

    def _set_p_only(self):
        self.ki_var.set(0.0)
        self.kd_var.set(0.0)
        self.run_simulation()

    def _on_comp_toggle(self):
        enabled = self.comp_enabled_var.get()
        state_rb = "normal" if enabled else "disabled"
        self.rb_pid.configure(state=state_rb)
        self.rb_poly.configure(state=state_rb)

        for w in self.pid_widgets:
            w.configure(state="normal" if (
                enabled and self.comp_mode_var.get() == "pid") else "disabled")

        self.comp_cb.configure(state="readonly" if (
            enabled and self.comp_mode_var.get() == "poly") else "disabled")
        self.cnum_entry.configure(state="normal" if (
            enabled and self.comp_mode_var.get() == "poly") else "disabled")
        self.cden_entry.configure(state="normal" if (
            enabled and self.comp_mode_var.get() == "poly") else "disabled")

        if enabled and self.comp_mode_var.get() == "pid":
            if float(self.kmin_var.get()) <= 1.0 <= float(self.kmax_var.get()):
                self.kop_var.set(1.0)
            self.kop_title_lbl.configure(text="Multiplicador de Malha (K_op):")
        else:
            self.kop_title_lbl.configure(text="Ganho de Operação (K_op):")

        self.run_simulation()

    def _on_comp_mode_changed(self):
        mode = self.comp_mode_var.get()
        if mode == "pid":
            self.poly_panel.grid_forget()
            self.pid_panel.grid(
                row=3, column=0, columnspan=11, sticky="ew", pady=(2, 2))
        else:
            self.pid_panel.grid_forget()
            self.poly_panel.grid(
                row=3, column=0, columnspan=11, sticky="ew", pady=(2, 2))
        self._on_comp_toggle()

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
        self._render_routh_panel()
        self._draw_nyquist_plot()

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
            "TRadiobutton", background=t["bg"], foreground=t["fg"])
        self.style.configure(
            "TScale", background=t["bg"], troughcolor=t["input_bg"])
        self.style.configure("TPanedwindow", background=t["bg"])
        self.style.configure(
            "TNotebook", background=t["bg"], bordercolor=t["border"])
        self.style.configure(
            "TNotebook.Tab", background=t["panel"], foreground=t["muted"], padding=(10, 5))
        self.style.map("TNotebook.Tab", background=[
                       ("selected", t["input_bg"])], foreground=[("selected", t["accent"])])

        for txt_widget in (self.telemetry_text, self.derivation_text, self.routh_text):
            txt_widget.configure(
                bg=t["text_bg"], fg=t["fg"], insertbackground=t["fg"])

        self.phys_canvas.configure(
            bg=t["plot_bg"], highlightbackground=t["border"])
        self.fig.patch.set_facecolor(t["fig_bg"])
        self.fig_nyq.patch.set_facecolor(t["fig_bg"])

        for tb in (self.toolbar, self.toolbar_nyq):
            tb.config(background=t["bg"])
            for child in tb.winfo_children():
                try:
                    child.config(background=t["bg"])
                except tk.TclError:
                    pass

    # --- Aba 3: Routh-Hurwitz & Nyquist ---

    def _render_routh_panel(self):
        self.routh_text.configure(state=tk.NORMAL)
        self.routh_text.delete("1.0", tk.END)

        stab = self.current_stability_data
        if not stab or "routh" not in stab:
            self.routh_text.insert(
                tk.END,
                "Dados de Routh-Hurwitz não encontrados no JSON.\n"
                "Verifique se src/routh.c e src/freq.c foram compilados\n"
                "no rlocus_engine.exe via 'mingw32-make'.",
            )
            self.routh_text.configure(state=tk.DISABLED)
            return

        r = stab["routh"]
        f = stab.get("freq", {})
        deg = r["degree"]
        table = r["table"]
        k_op = self.kop_var.get()

        lines = [
            f"Equação Característica: P(s) = D(s) + K_op·N(s) = 0",
            f"K_op atual = {k_op:.4f} | Ordem n = {deg}",
            f"P(s) = {format_poly(r['char_poly'])}",
            "=" * 54,
            "TABELA DE ROUTH-HURWITZ (1ª Coluna define estabilidade):",
            "-" * 54,
        ]

        for row_idx in range(r["rows"]):
            pwr = deg - row_idx
            row_vals = table[row_idx]
            cells = []
            for col_idx, val in enumerate(row_vals):
                if r["epsilon_used"] and row_idx == r["epsilon_row"] and col_idx == 0:
                    cells.append(f"{'ε (1e-6)':>11}")
                else:
                    cells.append(f"{val:11.4g}")
            tag = ""
            if r["aux_used"] and row_idx == r["aux_row"]:
                tag = "  <- dA(s)/ds"
            lines.append(f"s^{pwr:<2d} | " + " ".join(cells) + tag)

        lines.append("-" * 54)

        if r["epsilon_used"]:
            lines.append(
                f"[Caso Especial 1] Zero isolado na 1ª coluna (linha s^{deg - r['epsilon_row']}).")
            lines.append("  Substituído por ε -> 0+ para continuar o arranjo.")
        if r["aux_used"]:
            lines.append(
                f"[Caso Especial 2] Linha s^{deg - r['aux_row']} zerou completamente!")
            lines.append(
                f"  Polinômio Auxiliar A(s) = {format_poly(r['aux_poly'])}")
            lines.append(
                "  Indica raízes simétricas (ex.: par ±jω no eixo imaginário).")
        if r["has_origin_pole"]:
            lines.append(
                "[Aviso] Termo independente c0 = 0 (polo na origem s = 0).")

        lines.extend([
            "",
            "DIAGNÓSTICO CRUZADO (ROUTH vs NYQUIST vs PLANO-S):",
            "-" * 54,
            f"• Trocas de sinal 1ª coluna (Routh) : Z_routh = {r['sign_changes']}",
        ])

        if f:
            lines.append(
                f"• Critério de Nyquist (Z = N + P)   : Z_nyq   = {f['closed_loop_rhp_poles']} "
                f"(N={f['encirclements_cw']}, P={f['open_loop_rhp_poles']})"
            )

        if r["is_stable"]:
            lines.append(
                "• Conclusão: MALHA FECHADA ESTÁVEL (0 polos com Re > 0)")
        elif r["is_marginal"]:
            lines.append("• Conclusão: MARGINALMENTE ESTÁVEL (polos sobre jω)")
        else:
            lines.append(
                f"• Conclusão: INSTÁVEL ({r['sign_changes']} polo(s) no semiplano direito)")

        if r["has_k_crit"]:
            lines.append(
                f"• Ganho Crítico estimado na faixa   : K_crit ≈ {r['k_crit']:.4f}")

        if f:
            lines.extend([
                "",
                "MARGENS DE ROBUSTEZ EM FREQUÊNCIA:",
                "-" * 54,
            ])
            if f["has_gm"]:
                lines.append(
                    f"• Margem de Ganho (MG): {f['gm_db']:+.2f} dB ({f['gm_linear']:.3f}x) em ω_pc = {f['w_pc']:.3f} rad/s")
            else:
                lines.append("• Margem de Ganho (MG): ∞ dB (não cruza -180°)")

            if f["has_pm"]:
                lines.append(
                    f"• Margem de Fase (MF) : {f['pm_deg']:+.2f}° em ω_gc = {f['w_gc']:.3f} rad/s")
            else:
                lines.append(
                    "• Margem de Fase (MF) : N/A (|L(jω)| não cruza 0 dB)")

        self.routh_text.insert(tk.END, "\n".join(lines))
        self.routh_text.configure(state=tk.DISABLED)

    def _draw_nyquist_plot(self):
        th = THEMES[self.theme_name]
        self.ax_nyq.clear()
        self._crosshairs.pop(self.ax_nyq, None)
        self._style_axis(self.ax_nyq, th)

        stab = self.current_stability_data
        if not stab or "freq" not in stab:
            self.ax_nyq.text(0.5, 0.5, "Sem dados de Nyquist.",
                             ha="center", va="center", color=th["muted"])
            self.canvas_nyq.draw_idle()
            return

        f = stab["freq"]
        re = f["re"]
        im = f["im"]

        self.nyq_summary_var.set(
            f"Z = N + P = ({f['encirclements_cw']}) + ({f['open_loop_rhp_poles']}) = {f['closed_loop_rhp_poles']}"
        )

        self.ax_nyq.axhline(0, color=th["muted"], linewidth=0.9)
        self.ax_nyq.axvline(0, color=th["muted"], linewidth=0.9)

        theta_c = [2.0 * math.pi * i / 180.0 for i in range(181)]
        self.ax_nyq.plot(
            [math.cos(a) for a in theta_c],
            [math.sin(a) for a in theta_c],
            linestyle=":",
            color=th["muted"],
            linewidth=1.0,
            label="|L(jω)| = 1 (0 dB)",
        )

        col_pos = "#4fc3f7" if self.theme_name == "dark" else "#1565c0"
        col_neg = "#ffb74d" if self.theme_name == "dark" else "#ef6c00"
        self.ax_nyq.plot(re, im, color=col_pos, linewidth=2.2,
                         label="L(jω)  (ω > 0)")
        self.ax_nyq.plot(re, [-v for v in im], linestyle="--", color=col_neg,
                         linewidth=1.3, alpha=0.8, label="L(-jω) (ω < 0)")

        for idx in (len(re) // 4, len(re) // 2, (3 * len(re)) // 4):
            if 0 < idx < len(re) - 1:
                dx = re[idx + 1] - re[idx - 1]
                dy = im[idx + 1] - im[idx - 1]
                if math.hypot(dx, dy) > 1e-5:
                    self.ax_nyq.annotate(
                        "",
                        xy=(re[idx + 1], im[idx + 1]),
                        xytext=(re[idx - 1], im[idx - 1]),
                        arrowprops=dict(arrowstyle="->",
                                        color=col_pos, lw=1.6),
                    )

        self.ax_nyq.plot(
            [-1.0], [0.0],
            marker="+",
            markersize=13,
            markeredgewidth=2.5,
            color="#ff5252",
            zorder=9,
            label="Ponto Crítico (-1 + j0)",
        )

        if f["has_gm"] and f["gm_linear"] > 1e-6:
            x_pc = -1.0 / f["gm_linear"]
            self.ax_nyq.plot(
                [x_pc], [0.0],
                "o",
                color="#69f0ae" if self.theme_name == "dark" else "#2e7d32",
                markersize=7,
                zorder=8,
                label=f"Cruz. -180° (x = {x_pc:.3f})",
            )

        if self.nyq_zoom_var.get():
            xlim = (-2.6, 1.4)
            ylim = (-2.0, 2.0)
        else:
            all_x = re + [-1.0, 1.0]
            all_y = im + [-v for v in im] + [-1.0, 1.0]
            xmin, xmax = max(min(all_x), -25.0), min(max(all_x), 25.0)
            ymin, ymax = max(min(all_y), -25.0), min(max(all_y), 25.0)
            sx = max(xmax - xmin, 2.0) * 0.15
            sy = max(ymax - ymin, 2.0) * 0.15
            xlim = (xmin - sx, xmax + sx)
            ylim = (ymin - sy, ymax + sy)

        self.ax_nyq.set_xlim(xlim)
        self.ax_nyq.set_ylim(ylim)
        self._default_limits[self.ax_nyq] = (xlim, ylim)

        self.ax_nyq.set_title(
            f"Diagrama de Nyquist (K_op = {self.kop_var.get():.2f})", fontsize=11, fontweight="bold")
        self.ax_nyq.set_xlabel("Eixo Real — Re{L(jω)}")
        self.ax_nyq.set_ylabel("Eixo Imaginário — Im{L(jω)}")
        leg = self.ax_nyq.legend(
            loc="upper right", fontsize=8, framealpha=0.88)
        leg.get_frame().set_facecolor(th["panel"])
        leg.get_frame().set_edgecolor(th["border"])
        for txt in leg.get_texts():
            txt.set_color(th["fg"])
        self.canvas_nyq.draw_idle()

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

            else:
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

        y_ref = max(max(abs(v) for v in y_arr[: min(len(y_arr), 150)]), 1e-3)
        if regime == "stable" and abs(step_data["metrics"]["steady_state"]) > 1e-4:
            y_ref = abs(step_data["metrics"]["steady_state"])
        norm = max(min(y_now / y_ref, 2.2), -2.2)

        self.anim_readout_var.set(
            f"t = {t_now:6.3f} s  |  Saída y(t) = {y_now:+.4f}  |  K = {step_data['K']:.2f}")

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

        self._draw_mini_scope(c, w, h, th, t_arr, y_arr, idx, badge_col)

    def _draw_circuit_schematic(self, c: tk.Canvas, w: int, h: int, th: dict, norm: float, y_now: float, regime: str):
        cx = w // 2
        top_y = 85
        bot_y = 215
        left_x = cx - 190
        right_x = cx + 190

        c.create_line(left_x, top_y, right_x, top_y, fill=th["wire"], width=2)
        c.create_line(left_x, bot_y, right_x, bot_y, fill=th["wire"], width=2)
        c.create_line(left_x, top_y, left_x, bot_y, fill=th["wire"], width=2)

        mid_y = (top_y + bot_y) // 2
        c.create_oval(left_x - 22, mid_y - 22, left_x + 22, mid_y +
                      22, fill=th["panel"], outline=th["component"], width=2)
        c.create_text(left_x, mid_y - 7, text="+",
                      fill=th["component"], font=("Consolas", 11, "bold"))
        c.create_text(left_x, mid_y + 8, text="-",
                      fill=th["component"], font=("Consolas", 11, "bold"))
        c.create_text(left_x - 45, mid_y, text="Degrau\nVin",
                      fill=th["fg"], font=("Segoe UI", 9))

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

        c.create_line(wall_x, base_y - 65, wall_x,
                      base_y + 35, fill=th["wire"], width=4)
        c.create_line(wall_x, base_y + 35, w // 2 + 230,
                      base_y + 35, fill=th["wire"], width=2)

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

        damp_y = base_y + 10
        mid_d = wall_x + span // 2
        c.create_line(wall_x, damp_y, mid_d, damp_y, fill=th["muted"], width=2)
        c.create_rectangle(mid_d - 12, damp_y - 8, mid_d +
                           16, damp_y + 8, outline=th["muted"], width=2)
        c.create_line(mid_d + 6, damp_y, mass_x - 35,
                      damp_y, fill=th["muted"], width=2)

        c.create_line(rest_x, base_y - 60, rest_x, base_y +
                      35, fill=th["muted"], dash=(3, 3))
        c.create_text(rest_x, base_y - 70, text="x = 0",
                      fill=th["muted"], font=("Consolas", 9))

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

        if y_min <= 0.0 <= y_max:
            _, zy = to_px(t_min, 0.0)
            c.create_line(sx1, zy, sx2, zy, fill=th["grid"], dash=(2, 2))

        pts = []
        step = max(1, len(t_arr) // 220)
        for i in range(0, len(t_arr), step):
            pts.extend(to_px(t_arr[i], y_arr[i]))
        if len(pts) >= 4:
            c.create_line(*pts, fill=line_col, width=2)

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
            self.last_pid_zeros = []

            if self.comp_enabled_var.get():
                if self.comp_mode_var.get() == "pid":
                    kp = float(self.kp_var.get())
                    ki = float(self.ki_var.get())
                    kd = float(self.kd_var.get())
                    n_filt = float(self.nfilt_var.get())
                    cnum_coeffs, cden_coeffs, self.last_pid_zeros = build_pid_polynomials(
                        kp, ki, kd, n_filt)
                else:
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
            "Executando motor numérico em C99 (Root Locus, RK4, Routh-Hurwitz & Nyquist)...")
        self.root.update_idletasks()

        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            messagebox.showerror(
                "Erro no Motor C", res.stderr or "Falha desconhecida ao calcular.")
            self.status_var.set("Erro na execução.")
            return

        self.current_data = self._read_json_safe(self.json_path)
        self.current_step_data = self.current_data.get("step_response")
        self.current_stability_data = self.current_data.get("stability")

        self._draw_root_locus()
        self._update_operating_point()
        self._draw_step_response()
        self._render_routh_panel()
        self._draw_nyquist_plot()
        self._restart_animation()

        if self.comp_enabled_var.get() and self.comp_mode_var.get() == "pid":
            comp_tag = f" [PID: Kp={self.kp_var.get():g}, Ki={self.ki_var.get():g}, Kd={self.kd_var.get():g}]"
        elif self.comp_enabled_var.get():
            comp_tag = " [COM COMPENSADOR C(s)]"
        else:
            comp_tag = ""

        self._last_sim_status = (
            f"Expandido{comp_tag}: N(s) = {format_poly(total_num)}  |  D(s) = {format_poly(total_den)}"
        )
        self.status_var.set(self._last_sim_status)

    def _refresh_step_response_only(self):
        if not self.engine_path.exists() or not self.current_data:
            return

        k_val = self.kop_var.get()
        try:
            tmax = float(self.tmax_var.get())
            kmin = float(self.kmin_var.get())
            kmax = float(self.kmax_var.get())
        except ValueError:
            tmax, kmin, kmax = 0.0, 0.0, 60.0

        cmd = [
            str(self.engine_path),
            "--step-only",
            "--num", self.last_num_csv,
            "--den", self.last_den_csv,
            "--kmin", str(kmin),
            "--kmax", str(kmax),
            "--kstep", str(k_val),
            "--tmax", str(tmax),
            "--out", str(self.step_json_path),
        ]

        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode == 0 and self.step_json_path.exists():
            payload = self._read_json_safe(self.step_json_path)
            self.current_step_data = payload.get("step_response")
            if "stability" in payload:
                self.current_stability_data = payload["stability"]
        else:
            self.current_step_data = None

        self._update_operating_point()
        self._draw_step_response()
        self._render_routh_panel()
        self._draw_nyquist_plot()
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
                        ylim[0]), abs(ylim[1])) * 3.5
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
        self._crosshairs.pop(self.ax_rlocus, None)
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

        full_span_re = max(max(all_re) - min(all_re), 2.0)
        full_span_im = max(max(all_im) - min(all_im), 2.0)
        full_max_span = max(full_span_re, full_span_im)

        # Enquadramento inteligente ao redor dos polos/zeros principais e do ponto K_op
        target_k = self.kop_var.get()
        closest_step = min(loci, key=lambda s: abs(s["K"] - target_k))
        core_re = [p["re"] for p in poles] + [z["re"]
                                              for z in zeros] + [r["re"] for r in closest_step["roots"]]
        core_im = [p["im"] for p in poles] + [z["im"]
                                              for z in zeros] + [r["im"] for r in closest_step["roots"]]
        if not core_re:
            core_re, core_im = all_re, all_im

        core_span_re = max(max(core_re) - min(core_re), 2.0)
        core_span_im = max(max(core_im) - min(core_im), 2.0)
        if full_span_re > 6.0 * core_span_re or full_span_im > 6.0 * core_span_im:
            xlim = (min(min(core_re) - 0.35 * core_span_re, -1.0),
                    max(max(core_re) + 0.35 * core_span_re, 1.0))
            ylim = (min(min(core_im) - 0.35 * core_span_im, -1.0),
                    max(max(core_im) + 0.35 * core_span_im, 1.0))
        else:
            xlim = (min(min(all_re) - 0.25 * full_span_re, -1.0),
                    max(max(all_re) + 0.25 * full_span_re, 1.0))
            ylim = (min(min(all_im) - 0.25 * full_span_im, -1.0),
                    max(max(all_im) + 0.25 * full_span_im, 1.0))

        self.rlocus_unstable_patch = self.ax_rlocus.axvspan(
            0, max(xlim[1], 0.0), color=th["unstable_fill"], alpha=0.25)
        self.ax_rlocus.axhline(0, color=th["muted"], linewidth=0.9)
        self.ax_rlocus.axvline(0, color="#ef5350", linewidth=1.1, alpha=0.85)

        if angles_deg:
            ray_len = full_max_span * 4.0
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
        jump_threshold = 0.25 * full_max_span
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
        self._default_limits[self.ax_rlocus] = (xlim, ylim)

        if self.comp_enabled_var.get() and self.comp_mode_var.get() == "pid":
            title_suffix = " (Com PID)"
        elif self.comp_enabled_var.get():
            title_suffix = " (Compensado)"
        else:
            title_suffix = ""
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
        self._crosshairs.pop(self.ax_time, None)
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

        self.canvas.draw()
        self._default_limits[self.ax_time] = (
            self.ax_time.get_xlim(), self.ax_time.get_ylim())

    def _on_slider_moved(self, _val=None):
        self._update_operating_point()

    def _on_slider_released(self, _event=None):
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
            f"Regime: {regime_txt}",
        ]

        if self.comp_enabled_var.get() and self.comp_mode_var.get() == "pid":
            lines.extend([
                "-" * 35,
                f"PID Real: Kp={self.kp_var.get():.2f} | Ki={self.ki_var.get():.2f} | Kd={self.kd_var.get():.2f}",
            ])
            if self.last_pid_zeros:
                z_strs = []
                for z in self.last_pid_zeros:
                    if abs(z.imag) < 1e-5:
                        z_strs.append(f"{z.real:+.3f}")
                    else:
                        sgn = "+" if z.imag >= 0 else "-"
                        z_strs.append(f"{z.real:+.2f}{sgn}j{abs(z.imag):.2f}")
                lines.append("Zeros do PID: " + ", ".join(z_strs))
        elif self.comp_enabled_var.get():
            lines.append("Compensador Polinomial: ATIVO")

        lines.extend([
            "-" * 35,
            "Métricas Temporais (Degrau):",
        ])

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
