import json
import math
import re
import subprocess
import sys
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
    """Formata lista crescente [c0, c1, ...] para leitura humana (ex: s^3 + 6s^2 + 8s)."""
    terms = []
    for deg in range(len(coeffs) - 1, -1, -1):
        c = coeffs[deg]
        if abs(c) < 1e-12:
            continue
        sign = "-" if c < 0 else "+"
        mag = abs(c)
        mag_str = f"{mag:g}" if not (
            deg > 0 and abs(mag - 1.0) < 1e-12) else ""
        if deg == 0:
            body = f"{mag:g}"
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
    """Parser descendente recursivo para polinomios expandidos ou fatorados em 's'."""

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
                # Multiplicacao implicita: s(s+2), 2s, (s+1)(s+2)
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
    """Aceita expressao algebrica/fatorada ('s(s+2)(s+4)') ou CSV crescente ('0,8,6,1')."""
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
            "Root Locus & Control Analyzer — v2.1 (Expressões Fatoradas + Compensador C(s))")
        self.root.geometry("1360x810")
        self.root.minsize(1120, 680)

        self.root_dir = Path(__file__).resolve().parent.parent
        exe_name = "rlocus_engine.exe" if sys.platform.startswith(
            "win") else "rlocus_engine"
        self.engine_path = self.root_dir / exe_name
        self.json_path = self.root_dir / "output.json"
        self.step_json_path = self.root_dir / "step_output.json"

        self.current_data = None
        self.current_step_data = None
        self.last_num_csv = "1"
        self.last_den_csv = "0,8,6,1"

        self.closed_loop_markers = None
        self.ax_rlocus = None
        self.ax_time = None

        self._build_ui()
        self.run_simulation()

    def _build_ui(self):
        ctrl_frame = ttk.LabelFrame(
            self.root,
            text="Configuração do Sistema em Malha Aberta: K · C(s) · G(s)H(s)",
            padding=10,
        )
        ctrl_frame.pack(side=tk.TOP, fill=tk.X, padx=10, pady=(10, 5))

        # Linha 0: Exemplos prontos + Especificacoes de Projeto + Botao Executar
        ttk.Label(ctrl_frame, text="Exemplos Prontos:").grid(
            row=0, column=0, sticky="w", padx=(0, 6), pady=3)
        self.preset_var = tk.StringVar(value=list(PRESETS.keys())[0])
        preset_cb = ttk.Combobox(
            ctrl_frame,
            textvariable=self.preset_var,
            values=list(PRESETS.keys()),
            width=44,
            state="readonly",
        )
        preset_cb.grid(row=0, column=1, columnspan=3, sticky="w", pady=3)
        preset_cb.bind("<<ComboboxSelected>>", self._on_preset_selected)

        ttk.Label(ctrl_frame, text="Mp máx (%):").grid(
            row=0, column=4, sticky="w", padx=(10, 4))
        self.mp_spec_var = tk.StringVar(value="")
        ttk.Entry(ctrl_frame, textvariable=self.mp_spec_var, width=7).grid(
            row=0, column=5, sticky="w", padx=(0, 8))

        ttk.Label(ctrl_frame, text="ts máx (s):").grid(
            row=0, column=6, sticky="w", padx=(0, 4))
        self.ts_spec_var = tk.StringVar(value="")
        ttk.Entry(ctrl_frame, textvariable=self.ts_spec_var, width=7).grid(
            row=0, column=7, sticky="w", padx=(0, 8))

        ttk.Label(ctrl_frame, text="T sim (0=auto):").grid(
            row=0, column=8, sticky="w", padx=(0, 4))
        self.tmax_var = tk.StringVar(value="0")
        ttk.Entry(ctrl_frame, textvariable=self.tmax_var, width=7).grid(
            row=0, column=9, sticky="w", padx=(0, 12))

        run_btn = ttk.Button(
            ctrl_frame, text="Calcular e Plotar", command=self.run_simulation)
        run_btn.grid(row=0, column=10, rowspan=2, sticky="ns", ipadx=12)

        # Linha 1: Planta G(s)H(s) e Faixa de Ganho
        ttk.Label(ctrl_frame, text="Planta Num N(s):").grid(
            row=1, column=0, sticky="w", padx=(0, 6), pady=4)
        self.num_var = tk.StringVar(value="1")
        ttk.Entry(ctrl_frame, textvariable=self.num_var, width=22).grid(
            row=1, column=1, sticky="w", padx=(0, 12))

        ttk.Label(ctrl_frame, text="Planta Den D(s):").grid(
            row=1, column=2, sticky="w", padx=(0, 6))
        self.den_var = tk.StringVar(value="s(s + 2)(s + 4)")
        ttk.Entry(ctrl_frame, textvariable=self.den_var, width=26).grid(
            row=1, column=3, sticky="w", padx=(0, 12))

        ttk.Label(ctrl_frame, text="K mín:").grid(
            row=1, column=4, sticky="w", padx=(10, 4))
        self.kmin_var = tk.StringVar(value="0.0")
        ttk.Entry(ctrl_frame, textvariable=self.kmin_var, width=7).grid(
            row=1, column=5, sticky="w", padx=(0, 8))

        ttk.Label(ctrl_frame, text="K máx:").grid(
            row=1, column=6, sticky="w", padx=(0, 4))
        self.kmax_var = tk.StringVar(value="60.0")
        ttk.Entry(ctrl_frame, textvariable=self.kmax_var, width=7).grid(
            row=1, column=7, sticky="w", padx=(0, 8))

        # Linha 2: Bloco de Compensador C(s)
        self.comp_enabled_var = tk.BooleanVar(value=False)
        comp_chk = ttk.Checkbutton(
            ctrl_frame,
            text="Ativar Compensador C(s)",
            variable=self.comp_enabled_var,
            command=self._on_comp_toggle,
        )
        comp_chk.grid(row=2, column=0, columnspan=2, sticky="w", pady=(4, 2))

        self.comp_preset_var = tk.StringVar(
            value=list(COMPENSATOR_PRESETS.keys())[1])
        self.comp_cb = ttk.Combobox(
            ctrl_frame,
            textvariable=self.comp_preset_var,
            values=list(COMPENSATOR_PRESETS.keys()),
            width=36,
            state="disabled",
        )
        self.comp_cb.grid(row=2, column=2, columnspan=2,
                          sticky="w", pady=(4, 2))
        self.comp_cb.bind("<<ComboboxSelected>>",
                          self._on_comp_preset_selected)

        ttk.Label(ctrl_frame, text="Num C(s):").grid(
            row=2, column=4, sticky="w", padx=(10, 4))
        self.cnum_var = tk.StringVar(value="s + 2")
        self.cnum_entry = ttk.Entry(
            ctrl_frame, textvariable=self.cnum_var, width=16, state="disabled")
        self.cnum_entry.grid(row=2, column=5, columnspan=2,
                             sticky="w", padx=(0, 8))

        ttk.Label(ctrl_frame, text="Den C(s):").grid(
            row=2, column=7, sticky="w", padx=(0, 4))
        self.cden_var = tk.StringVar(value="s + 10")
        self.cden_entry = ttk.Entry(
            ctrl_frame, textvariable=self.cden_var, width=16, state="disabled")
        self.cden_entry.grid(row=2, column=8, columnspan=2, sticky="w")

        # Linha 3: Slider de Ganho de Operacao K_op
        slider_frame = ttk.Frame(ctrl_frame)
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

        # Area central: Graficos Matplotlib + Painel de Telemetria
        main_pane = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        main_pane.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=10, pady=5)

        plot_frame = ttk.Frame(main_pane)
        main_pane.add(plot_frame, weight=4)

        self.fig, (self.ax_rlocus, self.ax_time) = plt.subplots(
            1, 2, figsize=(10.8, 5.4), dpi=100)
        self.fig.subplots_adjust(
            left=0.07, right=0.97, top=0.90, bottom=0.12, wspace=0.25)

        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        toolbar = NavigationToolbar2Tk(self.canvas, plot_frame)
        toolbar.update()

        self.canvas.mpl_connect("button_press_event", self._on_plot_click)

        info_frame = ttk.LabelFrame(
            main_pane, text="Telemetria de Malha Fechada", padding=10)
        main_pane.add(info_frame, weight=1)

        self.telemetry_text = tk.Text(
            info_frame,
            width=36,
            font=("Consolas", 10),
            state=tk.DISABLED,
            bg="#f8f9fa",
            relief=tk.FLAT,
        )
        self.telemetry_text.pack(fill=tk.BOTH, expand=True)

        self.status_var = tk.StringVar(value="Pronto.")
        status_bar = ttk.Label(self.root, textvariable=self.status_var,
                               relief=tk.SUNKEN, anchor="w", padding=(8, 3))
        status_bar.pack(side=tk.BOTTOM, fill=tk.X)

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

        with open(self.json_path, "r", encoding="utf-8") as f:
            self.current_data = json.load(f)

        self.current_step_data = self.current_data.get("step_response")

        self._draw_root_locus()
        self._update_operating_point()
        self._draw_step_response()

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
            with open(self.step_json_path, "r", encoding="utf-8") as f:
                payload = json.load(f)
            self.current_step_data = payload.get("step_response")
        else:
            self.current_step_data = None

        self._update_operating_point()
        self._draw_step_response()

    def _draw_design_specs(self, xlim: tuple[float, float], ylim: tuple[float, float]):
        """Desenha as fronteiras geometricas de Mp_max (%) e ts_max (s) no plano-s."""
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
                        linestyle="-.", color="#7b1fa2", linewidth=1.1,
                        label=f"Mp ≤ {mp:g}% (ζ ≥ {zeta_min:.2f})",
                    )
                    self.ax_rlocus.plot(
                        [0.0, x_end], [0.0, -y_end],
                        linestyle="-.", color="#7b1fa2", linewidth=1.1,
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
                        linestyle="--", color="#00838f", linewidth=1.2,
                        label=f"ts ≤ {ts:g}s (σ ≤ {sigma_req:.2f})",
                    )
            except ValueError:
                pass

    def _draw_root_locus(self):
        data = self.current_data
        if not data:
            return

        self.ax_rlocus.clear()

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

        self.ax_rlocus.axvspan(0, xlim[1], color="#ffcccc", alpha=0.22)
        self.ax_rlocus.axhline(0, color="#444444", linewidth=0.9)
        self.ax_rlocus.axvline(0, color="#b00020", linewidth=1.1, alpha=0.75)

        if angles_deg:
            ray_len = max_span * 2.0
            for deg in angles_deg:
                rad = math.radians(deg)
                self.ax_rlocus.plot(
                    [centroid, centroid + ray_len * math.cos(rad)],
                    [0.0, ray_len * math.sin(rad)],
                    linestyle="--",
                    color="#888888",
                    linewidth=0.9,
                )

        # Regioes de especificacao de projeto (Mp e ts)
        self._draw_design_specs(xlim, ylim)

        colors = plt.cm.tab10.colors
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
                b_re, b_im, color=colors[b % len(colors)], linewidth=2.0)

        if poles:
            self.ax_rlocus.scatter(
                [p["re"] for p in poles],
                [p["im"] for p in poles],
                marker="x",
                s=95,
                linewidths=2.2,
                color="#d32f2f",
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
                edgecolors="#1976d2",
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
        self.ax_rlocus.grid(True, linestyle=":", alpha=0.6)
        self.ax_rlocus.legend(loc="upper left", fontsize=8, framealpha=0.9)

    def _draw_step_response(self):
        self.ax_time.clear()
        step_data = self.current_step_data

        if not step_data or not step_data.get("t"):
            self.ax_time.text(
                0.5,
                0.5,
                "Simulação temporal indisponível\n(Verifique se grau(N_total) ≤ grau(D_total)).",
                ha="center",
                va="center",
                fontsize=10,
                color="#666666",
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
            curve_color = "#1565c0"
            regime_label = "Estável"
        elif regime == "marginal":
            curve_color = "#ef6c00"
            regime_label = "Marginalmente Estável"
        else:
            curve_color = "#c62828"
            regime_label = "Instável"

        self.ax_time.axhline(0, color="#444444", linewidth=0.8)
        self.ax_time.plot(t, y, color=curve_color,
                          linewidth=2.1, label=f"y(t) — {regime_label}")

        if regime == "stable":
            y_inf = metrics["steady_state"]
            band = 0.02 * abs(y_inf) if abs(y_inf) > 1e-6 else 0.02
            self.ax_time.axhline(y_inf, color="#2e7d32", linestyle="--",
                                 linewidth=1.1, label=f"Regime y∞ = {y_inf:.3f}")
            self.ax_time.axhspan(y_inf - band, y_inf + band,
                                 color="#a5d6a7", alpha=0.25, label="Faixa ±2%")

            if metrics["overshoot_pct"] > 0.1:
                self.ax_time.plot(
                    metrics["peak_time"],
                    metrics["peak_value"],
                    "ro",
                    markersize=6,
                    label=f"Pico ({metrics['overshoot_pct']:.1f}%)",
                )

        self.ax_time.set_title(
            f"Resposta ao Degrau Unitário (K = {k_val:.2f})", fontsize=11, fontweight="bold")
        self.ax_time.set_xlabel("Tempo (s)")
        self.ax_time.set_ylabel("Amplitude y(t)")
        self.ax_time.grid(True, linestyle=":", alpha=0.6)
        self.ax_time.legend(loc="best", fontsize=8, framealpha=0.9)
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
