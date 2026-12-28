import argparse
import json
import math
import subprocess
import sys
from pathlib import Path
import matplotlib.pyplot as plt


def get_project_paths():
    """Resolve os caminhos da raiz do projeto independentemente de onde o script for chamado."""
    root_dir = Path(__file__).resolve().parent.parent
    exe_name = "rlocus_engine.exe" if sys.platform.startswith("win") else "rlocus_engine"
    engine_path = root_dir / exe_name
    json_path = root_dir / "output.json"
    return root_dir, engine_path, json_path


def run_engine(engine_path: Path, num: str, den: str, kmin: float, kmax: float, steps: int, out_path: Path):
    """Invoca o motor matematico compilado em C para gerar o output.json."""
    if not engine_path.exists():
        raise FileNotFoundError(
            f"Executavel nao encontrado em '{engine_path}'. "
            "Compile o motor em C antes de rodar a interface."
        )

    cmd = [
        str(engine_path),
        "--num", num,
        "--den", den,
        "--kmin", str(kmin),
        "--kmax", str(kmax),
        "--steps", str(steps),
        "--out", str(out_path),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"Erro na execucao do motor C:\n{result.stderr}")
    print(result.stdout.strip())


def compute_damping_and_wn(re: float, im: float):
    """Calcula frequencia natural (wn) e fator de amortecimento (zeta) de um polo s = re + j*im."""
    wn = math.hypot(re, im)
    if wn < 1e-12:
        return 0.0, 1.0
    zeta = -re / wn  # Negativo indica polo no semiplano direito (instavel)
    return wn, zeta


def plot_root_locus(data: dict, title_expr: str):
    """Renderiza o plano complexo interativo com Matplotlib."""
    poles = data["open_loop"]["poles"]
    zeros = data["open_loop"]["zeros"]
    centroid = data["asymptotes"]["centroid"]
    angles_deg = data["asymptotes"]["angles_deg"]
    loci = data["loci"]

    if not loci:
        print("Nenhum dado de trajetoria encontrado no JSON.")
        return

    num_branches = len(loci[0]["roots"])

    # Coleta todas as coordenadas para definir os limites da janela antes de tracar assintotas
    all_re = [p["re"] for p in poles] + [z["re"] for z in zeros]
    all_im = [p["im"] for p in poles] + [z["im"] for z in zeros]
    for step in loci:
        for r in step["roots"]:
            all_re.append(r["re"])
            all_im.append(r["im"])

    min_re, max_re = min(all_re), max(all_re)
    min_im, max_im = min(all_im), max(all_im)

    span_re = max(max_re - min_re, 2.0)
    span_im = max(max_im - min_im, 2.0)

    xlim = (min(min_re - 0.25 * span_re, -1.0), max(max_re + 0.25 * span_re, 1.0))
    ylim = (min(min_im - 0.25 * span_im, -1.0), max(max_im + 0.25 * span_im, 1.0))
    max_span = max(xlim[1] - xlim[0], ylim[1] - ylim[0])

    fig, ax = plt.subplots(figsize=(10, 7))
    fig.canvas.manager.set_window_title("Root Locus Analyzer - Motor C + UI Python")

    # 1. Eixos coordenados e destaque da regiao instavel (Re(s) > 0)
    ax.axvspan(0, xlim[1], color="#ffcccc", alpha=0.22, label="Região Instável (Re(s) > 0)")
    ax.axhline(0, color="#444444", linewidth=1.0)
    ax.axvline(0, color="#b00020", linewidth=1.2, linestyle="-", alpha=0.7)

    # 2. Assintotas (se n > m)
    if angles_deg:
        ray_len = max_span * 2.0
        for idx, deg in enumerate(angles_deg):
            rad = math.radians(deg)
            x_end = centroid + ray_len * math.cos(rad)
            y_end = 0.0 + ray_len * math.sin(rad)
            ax.plot(
                [centroid, x_end],
                [0.0, y_end],
                linestyle="--",
                color="#888888",
                linewidth=1.0,
                label="Assíntotas" if idx == 0 else None,
            )
        ax.plot(centroid, 0.0, marker="d", color="#666666", markersize=6, label=f"Centroide ({centroid:.2f})")

    # 3. Ramos do Lugar das Raizes (quebra linha se houver troca de indice em breakaway)
    colors = plt.cm.tab10.colors
    jump_threshold = 0.25 * max_span

    for b in range(num_branches):
        branch_re = []
        branch_im = []
        for s_idx, step in enumerate(loci):
            re = step["roots"][b]["re"]
            im = step["roots"][b]["im"]
            if s_idx > 0:
                prev_re = loci[s_idx - 1]["roots"][b]["re"]
                prev_im = loci[s_idx - 1]["roots"][b]["im"]
                if math.hypot(re - prev_re, im - prev_im) > jump_threshold:
                    branch_re.append(float("nan"))
                    branch_im.append(float("nan"))
            branch_re.append(re)
            branch_im.append(im)

        ax.plot(
            branch_re,
            branch_im,
            color=colors[b % len(colors)],
            linewidth=2.2,
            label=f"Ramo {b + 1}",
        )

    # 4. Polos (X) e Zeros (O) de malha aberta
    if poles:
        ax.scatter(
            [p["re"] for p in poles],
            [p["im"] for p in poles],
            marker="x",
            s=110,
            linewidths=2.5,
            color="#d32f2f",
            zorder=5,
            label="Polos (Malha Aberta)",
        )

    if zeros:
        ax.scatter(
            [z["re"] for z in zeros],
            [z["im"] for z in zeros],
            marker="o",
            s=110,
            facecolors="none",
            edgecolors="#1976d2",
            linewidths=2.5,
            zorder=5,
            label="Zeros (Malha Aberta)",
        )

    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xlabel("Eixo Real — $\\sigma$ ($s^{-1}$)", fontsize=11)
    ax.set_ylabel("Eixo Imaginário — $j\\omega$ ($rad/s$)", fontsize=11)
    ax.set_title(f"Lugar das Raízes: {title_expr}", fontsize=13, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="upper left", fontsize=9, framealpha=0.9)

    # 5. Interatividade: inspetor de ganho K, amortecimento zeta e frequencia natural wn
    points_cache = []
    for step in loci:
        k_val = step["K"]
        for r in step["roots"]:
            points_cache.append((r["re"], r["im"], k_val))

    highlight_dot, = ax.plot([], [], "ko", markersize=7, zorder=6)
    annot = ax.annotate(
        "",
        xy=(0, 0),
        xytext=(15, 15),
        textcoords="offset points",
        bbox=dict(boxstyle="round,pad=0.4", fc="#fffde7", ec="#fbc02d", lw=1.2),
        arrowprops=dict(arrowstyle="->", color="#555555"),
        fontsize=9,
        zorder=10,
    )
    annot.set_visible(False)

    def on_mouse_move(event):
        if event.inaxes != ax or event.xdata is None or event.ydata is None:
            if annot.get_visible():
                annot.set_visible(False)
                highlight_dot.set_data([], [])
                fig.canvas.draw_idle()
            return

        # Encontra o ponto calculado mais proximo do cursor (normalizado pela escala dos eixos)
        x_scale = xlim[1] - xlim[0]
        y_scale = ylim[1] - ylim[0]
        best_dist = float("inf")
        best_pt = None

        for re, im, k_val in points_cache:
            dx = (re - event.xdata) / x_scale
            dy = (im - event.ydata) / y_scale
            dist = math.hypot(dx, dy)
            if dist < best_dist:
                best_dist = dist
                best_pt = (re, im, k_val)

        if best_pt is not None and best_dist < 0.03:
            re, im, k_val = best_pt
            wn, zeta = compute_damping_and_wn(re, im)
            sign = "+" if im >= 0 else "-"
            status = "Estável" if re < 0 else ("Marginal" if abs(re) < 1e-6 else "Instável")

            highlight_dot.set_data([re], [im])
            annot.xy = (re, im)
            annot.set_text(
                f"s = {re:.3f} {sign} j{abs(im):.3f} ({status})\n"
                f"K = {k_val:.3f}\n"
                f"ζ = {zeta:.3f} | ωn = {wn:.3f} rad/s"
            )
            annot.set_visible(True)
            fig.canvas.draw_idle()
        elif annot.get_visible():
            annot.set_visible(False)
            highlight_dot.set_data([], [])
            fig.canvas.draw_idle()

    fig.canvas.mpl_connect("motion_notify_event", on_mouse_move)
    plt.tight_layout()
    plt.show()


def main():
    parser = argparse.ArgumentParser(description="Visualizador Interativo de Lugar das Raizes")
    parser.add_argument("--num", type=str, default="1", help="Numerador CSV crescente (ex: \"3,1\" para s+3)")
    parser.add_argument("--den", type=str, default="0,8,6,1", help="Denominador CSV crescente (ex: \"0,8,6,1\")")
    parser.add_argument("--kmin", type=float, default=0.0, help="Ganho inicial K_min")
    parser.add_argument("--kmax", type=float, default=60.0, help="Ganho final K_max")
    parser.add_argument("--steps", type=int, default=500, help="Quantidade de passos de K")
    parser.add_argument("--no-run", action="store_true", help="Apenas le o output.json existente sem chamar o C")
    args = parser.parse_args()

    _, engine_path, json_path = get_project_paths()

    if not args.no_run:
        run_engine(engine_path, args.num, args.den, args.kmin, args.kmax, args.steps, json_path)

    if not json_path.exists():
        raise FileNotFoundError(f"Arquivo '{json_path}' nao encontrado.")

    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    title_expr = f"N=[{args.num}] / D=[{args.den}] (K ∈ [{args.kmin}, {args.kmax}])"
    plot_root_locus(data, title_expr)


if __name__ == "__main__":
    main()