import numpy as np
import matplotlib.pyplot as plt

_trapz = getattr(np, "trapezoid", None) or np.trapz


def compute_metrics(history):
    """Calcula as métricas principais a partir da curva de empuxo."""
    t = np.asarray(history["time"], dtype=float)
    f = np.asarray(history["thrust"], dtype=float)
    if len(t) < 2:
        raise ValueError("Histórico vazio ou com menos de 2 pontos.")

    dt = t[1] - t[0]
    burn_time = t[-1] + dt
    impulse = float(_trapz(f, t))
    i_max = int(np.argmax(f))

    metrics = {
        "total_impulse": impulse,
        "burn_time": burn_time,
        "avg_thrust": impulse / burn_time,
        "max_thrust": float(f[i_max]),
        "t_max_thrust": float(t[i_max]),
    }
    if "pressure" in history and len(history["pressure"]):
        p = np.asarray(history["pressure"], dtype=float)
        j = int(np.argmax(p))
        metrics["max_pressure"] = float(p[j])
        metrics["t_max_pressure"] = float(t[j])
    return metrics


def _smooth(y, window):
    if window is None or window <= 1:
        return np.asarray(y, dtype=float)
    y = np.asarray(y, dtype=float)
    kernel = np.ones(window) / window
    padded = np.pad(y, (window // 2, window - 1 - window // 2), mode="edge")
    return np.convolve(padded, kernel, mode="valid")


def plot_thrust_curve(history, title="Curva de empuxo", smooth_window=None,
                      save_path=None, show=True):
    """Plota a curva de empuxo x tempo com média e pico anotados."""
    m = compute_metrics(history)
    t = np.asarray(history["time"], dtype=float)
    f = _smooth(history["thrust"], smooth_window)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(t, f, linewidth=1.8, label="Empuxo")
    ax.fill_between(t, f, alpha=0.15)
    ax.axhline(m["avg_thrust"], color="gray", linestyle="--", linewidth=1,
               label=f"Média: {m['avg_thrust']:.1f} N")
    ax.plot(m["t_max_thrust"], m["max_thrust"], "ro")
    ax.annotate(f"Pico: {m['max_thrust']:.1f} N",
                xy=(m["t_max_thrust"], m["max_thrust"]),
                xytext=(10, -5), textcoords="offset points", color="red")

    ax.set_xlabel("Tempo (s)")
    ax.set_ylabel("Empuxo (N)")
    ax.set_title(f"{title}\nImpulso total: {m['total_impulse']:.1f} N·s  |  "
                 f"Tempo de queima: {m['burn_time']:.2f} s")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()

    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")
    if show:
        plt.show()
    return fig


def plot_motor_curves(history, title="Simulação do motor", smooth_window=None,
                      save_path=None, show=True):
    """Painel 2x2: empuxo, pressão na câmara, Kn e vazão mássica."""
    m = compute_metrics(history)
    t = np.asarray(history["time"], dtype=float)

    panels = [
        ("thrust", "Empuxo (N)", 1.0, "Empuxo"),
        ("pressure", "Pressão na câmara (MPa)", 1e-6, "Pressão"),
        ("kn", "Kn (Ab / At)", 1.0, "Kn"),
        ("mass_flow", "Vazão mássica (kg/s)", 1.0, "Vazão pelo bocal"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(12, 7), sharex=True)
    for ax, (key, ylabel, scale, name) in zip(axes.ravel(), panels):
        if key in history and len(history[key]):
            y = _smooth(history[key], smooth_window) * scale
            ax.plot(t, y, linewidth=1.6)
        else:
            ax.text(0.5, 0.5, f"'{key}' não disponível", ha="center",
                    va="center", transform=ax.transAxes, color="gray")
        ax.set_ylabel(ylabel)
        ax.set_title(name)
        ax.set_xlim(left=0)
        ax.grid(True, alpha=0.3)

    for ax in axes[1]:
        ax.set_xlabel("Tempo (s)")

    resumo = (f"Impulso: {m['total_impulse']:.1f} N·s  |  "
              f"Empuxo médio/máx: {m['avg_thrust']:.1f} / {m['max_thrust']:.1f} N  |  "
              f"Queima: {m['burn_time']:.2f} s")
    if "max_pressure" in m:
        resumo += f"  |  P máx: {m['max_pressure'] / 1e6:.2f} MPa"
    fig.suptitle(f"{title}\n{resumo}", fontsize=11)
    fig.tight_layout()

    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")
    if show:
        plt.show()
    return fig


def export_csv(history, path="curva_motor.csv"):
    """Exporta o histórico para CSV (colunas = chaves do histórico)."""
    keys = [k for k in history if len(history[k])]
    data = np.column_stack([np.asarray(history[k], dtype=float) for k in keys])
    np.savetxt(path, data, delimiter=",", header=",".join(keys), comments="")
    return path