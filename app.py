"""App Streamlit - motor-foguete sólido (grãos Bates, KNSB) + algoritmo genético.

Rodar:  streamlit run app.py
"""
import json
import math
import time

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from ga_optimizer import DEFAULT_BOUNDS, GENE_NAMES, Objective, run_ga
from simulation import check_constraints, simulate_history

st.set_page_config(page_title="Motor sólido + AG", page_icon="🚀", layout="wide")

# ----------------------------------------------------------------------------
# Estado persistente
# ----------------------------------------------------------------------------
SIM_DEFAULTS = dict(
    sim_core=40.0, sim_len=170.0, sim_od=100.0, sim_n=1, sim_throat=20.0, sim_eps=9.0,
    sim_inhib=False, sim_dt=0.001, sim_tmax=15.0,
    sim_pmax=7.0, sim_kn=(150, 350), sim_port=2.0, sim_web=4.0,
)
GA_DEFAULTS = dict(
    ga_impulse=1500.0, ga_pmax=7.0, ga_kn=(150, 350), ga_port=2.0, ga_web=4.0,
    ga_t_target=0.0, ga_f_target=0.0, ga_mass=0.0,
    ga_w_impulse=1.0, ga_w_time=0.5, ga_w_thrust=0.5, ga_w_mass=0.1, ga_w_exp=0.05,
    ga_b_core=(15.0, 80.0), ga_b_len=(80.0, 250.0), ga_b_od=(100.0, 100.0), ga_b_n=(1, 7),
    ga_b_throat=(10.0, 30.0), ga_b_eps=(3.0, 10.0),
    ga_pop=30, ga_gen=30, ga_elite=2, ga_tourn=3, ga_cx=0.9, ga_blx=0.3,
    ga_mut=0.25, ga_sigma=0.12, ga_dt=0.002, ga_tmax=15.0,
    ga_seed=42, ga_fixseed=True, ga_jobs=1,
)
for _k, _v in {**SIM_DEFAULTS, **GA_DEFAULTS, "page": "Simulação"}.items():
    st.session_state.setdefault(_k, _v)
    # truque: reatribuir mantém o valor de widgets que não foram desenhados nesta página
    st.session_state[_k] = st.session_state[_k]

# Faixas dos campos (iguais no simulador e no GA, para poder copiar projetos entre eles)
RANGES = dict(core=(1.0, 190.0), length=(20.0, 400.0), od=(40.0, 200.0), n=(1, 10),
              throat=(5.0, 60.0), eps=(1.5, 20.0))


# ----------------------------------------------------------------------------
# Funções auxiliares
# ----------------------------------------------------------------------------
@st.cache_data(show_spinner=False)
def cached_sim(core, length, od, n, throat, eps, inhib, dt, tmax):
    p = dict(grain_core=core / 1000, grain_length=length / 1000, grain_outer_diameter=od / 1000,
             grain_number=n, throat_diameter=throat / 1000, expansion_ratio=eps,
             inhibited_ends=int(inhib))
    return simulate_history(p, dt=dt, max_time=tmax)


def curves_figure(h, m, pmax_mpa=None, kn_range=None):
    t = h["time"]
    panels = [
        ("thrust", "Empuxo (N)", 1.0, 1, 1),
        ("pressure", "Pressão na câmara (MPa)", 1e-6, 1, 2),
        ("kn", "Kn = Ab / At", 1.0, 2, 1),
        ("mass_flow", "Vazão mássica pelo bocal (kg/s)", 1.0, 2, 2),
        ("regression_rate", "Taxa de regressão (mm/s)", 1e3, 3, 1),
        ("propellant_mass", "Massa de propelente restante (kg)", 1.0, 3, 2),
    ]
    fig = make_subplots(rows=3, cols=2, shared_xaxes=True, vertical_spacing=0.08,
                        horizontal_spacing=0.08, subplot_titles=[p[1] for p in panels])
    for key, _, scale, r, c in panels:
        fig.add_trace(go.Scatter(x=t, y=h[key] * scale, mode="lines", showlegend=False),
                      row=r, col=c)
    fig.add_hline(y=m["avg_thrust"], line_dash="dash", opacity=0.6, row=1, col=1,
                  annotation_text=f"média {m['avg_thrust']:.0f} N", annotation_position="top left")
    fig.add_trace(go.Scatter(x=[m["t_max_thrust"]], y=[m["max_thrust"]], mode="markers",
                             marker=dict(size=9, color="red"), showlegend=False,
                             hovertemplate=f"pico {m['max_thrust']:.0f} N<extra></extra>"),
                  row=1, col=1)
    if pmax_mpa:
        fig.add_hline(y=pmax_mpa, line_dash="dash", line_color="red", opacity=0.7, row=1, col=2,
                      annotation_text="limite do case", annotation_position="bottom right")
    if kn_range:
        fig.add_hrect(y0=kn_range[0], y1=kn_range[1], fillcolor="green", opacity=0.12,
                      line_width=0, row=2, col=1)
    fig.update_xaxes(title_text="Tempo (s)", row=3, col=1)
    fig.update_xaxes(title_text="Tempo (s)", row=3, col=2)
    fig.update_layout(height=820, margin=dict(l=10, r=10, t=40, b=10))
    return fig


def annulus(r_out, r_in, n=120):
    th = np.linspace(0, 2 * np.pi, n)
    x = np.concatenate([r_out * np.cos(th), r_in * np.cos(th[::-1])])
    y = np.concatenate([r_out * np.sin(th), r_in * np.sin(th[::-1])])
    return x, y


def section_figure(od, core, case_od):
    """Seção transversal do grão (mm)."""
    th = np.linspace(0, 2 * np.pi, 120)
    ax, ay = annulus(od / 2, core / 2)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=(case_od / 2) * np.cos(th), y=(case_od / 2) * np.sin(th),
                             mode="lines", line=dict(color="gray", width=2), hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=ax, y=ay, mode="lines", fill="toself", line=dict(width=0),
                             fillcolor="rgba(230,120,40,0.75)", hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=(core / 2) * np.cos(th), y=(core / 2) * np.sin(th), mode="lines",
                             line=dict(color="rgb(200,80,20)", width=2), hoverinfo="skip"))
    lim = case_od / 2 * 1.08
    fig.update_xaxes(range=[-lim, lim], title_text="mm", scaleanchor="y", constrain="domain")
    fig.update_yaxes(range=[-lim, lim], title_text="mm")
    fig.update_layout(height=360, showlegend=False, title="Seção transversal",
                      margin=dict(l=10, r=10, t=40, b=10))
    return fig


def side_figure(od, core, length, length0):
    """Vista lateral (corte longitudinal) de um grão, em mm."""
    x0, x1 = -length / 2, length / 2
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=[-length0 / 2, length0 / 2, length0 / 2, -length0 / 2, -length0 / 2],
                             y=[od / 2, od / 2, -od / 2, -od / 2, od / 2], mode="lines",
                             line=dict(color="gray", width=2, dash="dot"), hoverinfo="skip"))
    for sgn in (1, -1):
        fig.add_trace(go.Scatter(
            x=[x0, x1, x1, x0, x0],
            y=[sgn * core / 2, sgn * core / 2, sgn * od / 2, sgn * od / 2, sgn * core / 2],
            mode="lines", fill="toself", fillcolor="rgba(230,120,40,0.75)",
            line=dict(color="rgb(200,80,20)", width=1), hoverinfo="skip"))
    fig.update_xaxes(range=[-length0 / 2 * 1.1, length0 / 2 * 1.1], title_text="mm")
    fig.update_yaxes(range=[-od / 2 * 1.3, od / 2 * 1.3], scaleanchor="x", title_text="mm")
    fig.update_layout(height=360, showlegend=False, title="Corte longitudinal (1 grão)",
                      margin=dict(l=10, r=10, t=40, b=10))
    return fig


def history_df(h):
    return pd.DataFrame({
        "t [s]": h["time"], "empuxo [N]": h["thrust"], "pressão [Pa]": h["pressure"],
        "vazão [kg/s]": h["mass_flow"], "Kn": h["kn"], "regressão [m/s]": h["regression_rate"],
        "furo [m]": h["core_diameter"], "comp. grão [m]": h["grain_length"],
        "massa propelente [kg]": h["propellant_mass"],
    })


def metrics_row(m):
    c = st.columns(4)
    c[0].metric("Impulso total", f"{m['total_impulse']:.0f} N·s", f"classe {m['motor_class']}",
                delta_color="off")
    c[1].metric("Empuxo médio / máx", f"{m['avg_thrust']:.0f} / {m['max_thrust']:.0f} N")
    c[2].metric("Tempo de queima", f"{m['burn_time']:.2f} s")
    c[3].metric("Pressão máx", f"{m['max_pressure'] / 1e6:.2f} MPa")
    c = st.columns(4)
    c[0].metric("Kn (mín – máx)", f"{m['kn_min']:.0f} – {m['kn_max']:.0f}")
    c[1].metric("Massa de propelente", f"{m['propellant_mass']:.3f} kg")
    c[2].metric("Isp", f"{m['isp']:.1f} s")
    c[3].metric("Porta / garganta", f"{m['port_throat_ratio']:.2f}")


def constraints_table(m, obj):
    rows = check_constraints(m, obj)
    df = pd.DataFrame({
        "Restrição": [r["nome"] for r in rows],
        "Valor": [f"{r['valor']:.2f}" if isinstance(r["valor"], float) else r["valor"] for r in rows],
        "Limite": [r["limite"] for r in rows],
        "": ["✅" if r["ok"] else "❌" for r in rows],
    })
    st.dataframe(df, hide_index=True, width="stretch")
    return all(r["ok"] for r in rows)


def load_into_sim(p):
    """Callback: copia um projeto (dict em unidades SI) para os campos do simulador."""
    def clip(v, rng):
        return min(max(v, rng[0]), rng[1])
    s = st.session_state
    s["sim_core"] = clip(round(p["grain_core"] * 1000, 2), RANGES["core"])
    s["sim_len"] = clip(round(p["grain_length"] * 1000, 2), RANGES["length"])
    s["sim_od"] = clip(round(p["grain_outer_diameter"] * 1000, 2), RANGES["od"])
    s["sim_n"] = int(clip(int(p["grain_number"]), RANGES["n"]))
    s["sim_throat"] = clip(round(p["throat_diameter"] * 1000, 2), RANGES["throat"])
    s["sim_eps"] = clip(round(p["expansion_ratio"], 3), RANGES["eps"])
    s["sim_inhib"] = False
    s["page"] = "Simulação"


# ----------------------------------------------------------------------------
# Navegação
# ----------------------------------------------------------------------------
with st.sidebar:
    st.title("🚀 Motor sólido")
    st.radio("Página", ["Simulação", "Otimização (AG)"], key="page")
    st.caption("Propelente KNSB (Nakka) · grãos Bates · bocal convergente-divergente. "
               "Unidades da interface em mm / MPa / N.")


# ============================================================================
# PÁGINA 1 - SIMULAÇÃO
# ============================================================================
def page_simulation():
    st.header("Simulação do motor")
    left, right = st.columns([1, 3], gap="large")

    with left:
        st.subheader("Geometria")
        st.number_input("Furo do grão / core (mm)", *RANGES["core"], step=1.0, format="%.2f",
                        key="sim_core")
        st.number_input("Diâmetro externo do grão (mm)", *RANGES["od"], step=1.0, format="%.2f",
                        key="sim_od")
        st.number_input("Comprimento de cada grão (mm)", *RANGES["length"], step=5.0, format="%.2f",
                        key="sim_len")
        st.number_input("Nº de grãos", *RANGES["n"], step=1, key="sim_n")
        st.checkbox("Extremidades inibidas", key="sim_inhib")
        st.subheader("Bocal")
        st.number_input("Diâmetro da garganta (mm)", *RANGES["throat"], step=0.5, format="%.2f",
                        key="sim_throat")
        st.number_input("Razão de expansão ε", *RANGES["eps"], step=0.5, format="%.2f",
                        key="sim_eps")
        st.caption(f"Diâmetro de saída: "
                   f"{st.session_state['sim_throat'] * math.sqrt(st.session_state['sim_eps']):.2f} mm")
        with st.expander("Numérico"):
            st.number_input("Passo de tempo (s)", 0.0002, 0.01, step=0.0005, format="%.4f",
                            key="sim_dt")
            st.number_input("Tempo máximo (s)", 1.0, 60.0, step=1.0, key="sim_tmax")
        with st.expander("Limites de referência"):
            st.number_input("Pressão máx. do case (MPa)", 0.5, 30.0, step=0.5, key="sim_pmax")
            st.slider("Faixa de Kn desejada", 20, 800, key="sim_kn")
            st.number_input("Porta/garganta mínima", 0.5, 10.0, step=0.1, key="sim_port")
            st.number_input("Web mínimo (mm)", 0.5, 30.0, step=0.5, key="sim_web")

    s = st.session_state
    if s["sim_core"] >= s["sim_od"]:
        right.error("O furo precisa ser menor que o diâmetro externo do grão.")
        return

    h, m = cached_sim(s["sim_core"], s["sim_len"], s["sim_od"], s["sim_n"], s["sim_throat"],
                      s["sim_eps"], s["sim_inhib"], s["sim_dt"], s["sim_tmax"])
    obj = Objective(max_pressure=s["sim_pmax"] * 1e6, kn_range=tuple(s["sim_kn"]),
                    min_port_throat_ratio=s["sim_port"], min_web_thickness=s["sim_web"] / 1000)

    with right:
        if len(h["time"]) < 2:
            st.error("A simulação não produziu pontos (grão sem propelente ou parâmetros inválidos).")
            return
        if m["aborted"]:
            st.error("Pressão passou de 30 MPa — simulação interrompida (provável sobrepressão / "
                     "garganta pequena demais).")
        elif m["hit_time_limit"]:
            st.warning("Atingiu o tempo máximo antes de queimar todo o grão.")
        metrics_row(m)

        tab_curves, tab_geo, tab_check, tab_data = st.tabs(
            ["Curvas", "Geometria do grão", "Restrições", "Dados"])

        with tab_curves:
            st.plotly_chart(curves_figure(h, m, s["sim_pmax"], s["sim_kn"]), width="stretch")

        with tab_geo:
            t_end = float(h["time"][-1])
            step = float(max(s["sim_dt"], round(t_end / 200, 4)))
            t_sel = st.slider("Instante (s)", 0.0, t_end, 0.0, step=step)
            i = int(np.argmin(np.abs(h["time"] - t_sel)))
            core_mm = h["core_diameter"][i] * 1000
            len_mm = h["grain_length"][i] * 1000
            c1, c2 = st.columns(2)
            c1.plotly_chart(section_figure(s["sim_od"], core_mm, s["sim_od"]), width="stretch")
            c2.plotly_chart(side_figure(s["sim_od"], core_mm, len_mm, s["sim_len"]),
                            width="stretch")
            cc = st.columns(5)
            cc[0].metric("Empuxo", f"{h['thrust'][i]:.0f} N")
            cc[1].metric("Pressão", f"{h['pressure'][i] / 1e6:.2f} MPa")
            cc[2].metric("Kn", f"{h['kn'][i]:.0f}")
            cc[3].metric("Regressão", f"{h['regression_rate'][i] * 1000:.2f} mm/s")
            cc[4].metric("Propelente", f"{h['propellant_mass'][i]:.3f} kg")

            fig = make_subplots(specs=[[{"secondary_y": True}]])
            fig.add_trace(go.Scatter(x=h["time"], y=h["core_diameter"] * 1000, name="Furo (mm)"),
                          secondary_y=False)
            fig.add_trace(go.Scatter(x=h["time"], y=h["grain_length"] * 1000,
                                     name="Comprimento do grão (mm)"), secondary_y=True)
            fig.add_vline(x=h["time"][i], line_dash="dash", opacity=0.6)
            fig.update_xaxes(title_text="Tempo (s)")
            fig.update_yaxes(title_text="Furo (mm)", secondary_y=False)
            fig.update_yaxes(title_text="Comprimento (mm)", secondary_y=True)
            fig.update_layout(height=320, margin=dict(l=10, r=10, t=10, b=10),
                              legend=dict(orientation="h", y=1.1))
            st.plotly_chart(fig, width="stretch")

        with tab_check:
            ok = constraints_table(m, obj)
            (st.success if ok else st.warning)(
                "Atende todas as restrições de referência." if ok else
                "Alguma restrição de referência não foi atendida.")

        with tab_data:
            df = history_df(h)
            st.dataframe(df, hide_index=True, width="stretch", height=300)
            st.download_button("Baixar CSV da curva", df.to_csv(index=False).encode(),
                               "curva_motor.csv", "text/csv")


# ============================================================================
# PÁGINA 2 - ALGORITMO GENÉTICO
# ============================================================================
def build_objective(s):
    return Objective(
        target_impulse=s["ga_impulse"],
        target_burn_time=s["ga_t_target"] or None,
        target_avg_thrust=s["ga_f_target"] or None,
        max_pressure=s["ga_pmax"] * 1e6,
        kn_range=tuple(map(float, s["ga_kn"])),
        min_port_throat_ratio=s["ga_port"],
        max_propellant_mass=s["ga_mass"] or None,
        min_web_thickness=s["ga_web"] / 1000,
        w_impulse=s["ga_w_impulse"], w_burn_time=s["ga_w_time"], w_avg_thrust=s["ga_w_thrust"],
        w_mass=s["ga_w_mass"], w_expansion=s["ga_w_exp"],
    )


def build_bounds(s):
    return {
        "grain_core": tuple(v / 1000 for v in s["ga_b_core"]),
        "grain_length": tuple(v / 1000 for v in s["ga_b_len"]),
        "grain_outer_diameter": tuple(v / 1000 for v in s["ga_b_od"]),
        "grain_number": tuple(s["ga_b_n"]),
        "throat_diameter": tuple(v / 1000 for v in s["ga_b_throat"]),
        "expansion_ratio": tuple(s["ga_b_eps"]),
    }


def convergence_figure(gens, best, mean):
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=gens, y=best, name="Melhor", mode="lines"))
    fig.add_trace(go.Scatter(x=gens, y=mean, name="Média", mode="lines"))
    fig.update_yaxes(type="log", title_text="Custo")
    fig.update_xaxes(title_text="Geração")
    fig.update_layout(height=340, margin=dict(l=10, r=10, t=10, b=10),
                      legend=dict(orientation="h", y=1.1))
    return fig


def page_ga():
    st.header("Otimização por algoritmo genético")
    st.caption("Configure o objetivo, os limites dos genes e os parâmetros do AG, depois rode. "
               "Nada recalcula até apertar o botão.")

    with st.form("ga_form"):
        c1, c2 = st.columns(2)
        with c1:
            st.subheader("Objetivo e restrições")
            st.number_input("Impulso alvo (N·s)", 10.0, 50000.0, step=50.0, key="ga_impulse")
            st.number_input("Pressão máxima do case (MPa)", 0.5, 30.0, step=0.5, key="ga_pmax")
            st.slider("Faixa de Kn permitida", 20, 800, key="ga_kn")
            st.number_input("Porta/garganta mínima", 0.5, 10.0, step=0.1, key="ga_port")
            st.number_input("Web mínimo (mm)", 0.5, 30.0, step=0.5, key="ga_web")
            st.number_input("Tempo de queima alvo (s) — 0 = ignorar", 0.0, 60.0, step=0.5,
                            key="ga_t_target")
            st.number_input("Empuxo médio alvo (N) — 0 = ignorar", 0.0, 50000.0, step=50.0,
                            key="ga_f_target")
            st.number_input("Massa máx. de propelente (kg) — 0 = ignorar", 0.0, 100.0, step=0.5,
                            key="ga_mass")
        with c2:
            st.subheader("Limites dos genes")
            st.slider("Furo / core (mm)", *RANGES["core"], step=0.5, key="ga_b_core")
            st.slider("Comprimento do grão (mm)", *RANGES["length"], step=1.0, key="ga_b_len")
            st.slider("Diâmetro externo (mm) — igual = fixo", *RANGES["od"], step=0.5,
                      key="ga_b_od")
            st.slider("Nº de grãos", *RANGES["n"], key="ga_b_n")
            st.slider("Garganta (mm)", *RANGES["throat"], step=0.5, key="ga_b_throat")
            st.slider("Razão de expansão ε", *RANGES["eps"], step=0.1, key="ga_b_eps")

        with st.expander("Pesos do custo"):
            w = st.columns(5)
            w[0].number_input("Impulso", 0.0, 10.0, step=0.1, key="ga_w_impulse")
            w[1].number_input("Tempo", 0.0, 10.0, step=0.1, key="ga_w_time")
            w[2].number_input("Empuxo médio", 0.0, 10.0, step=0.1, key="ga_w_thrust")
            w[3].number_input("Massa", 0.0, 10.0, step=0.05, key="ga_w_mass")
            w[4].number_input("Expansão", 0.0, 10.0, step=0.01, key="ga_w_exp")

        with st.expander("Parâmetros do AG"):
            g = st.columns(4)
            g[0].number_input("População", 6, 300, step=2, key="ga_pop")
            g[1].number_input("Gerações", 1, 300, step=5, key="ga_gen")
            g[2].number_input("Elitismo", 0, 10, key="ga_elite")
            g[3].number_input("Torneio (k)", 2, 10, key="ga_tourn")
            g = st.columns(4)
            g[0].number_input("Prob. cruzamento", 0.0, 1.0, step=0.05, key="ga_cx")
            g[1].number_input("BLX-α", 0.0, 1.0, step=0.05, key="ga_blx")
            g[2].number_input("Taxa de mutação", 0.0, 1.0, step=0.05, key="ga_mut")
            g[3].number_input("σ da mutação", 0.01, 0.5, step=0.01, key="ga_sigma")
            g = st.columns(4)
            g[0].number_input("dt da simulação (s)", 0.0005, 0.01, step=0.0005, format="%.4f",
                              key="ga_dt")
            g[1].number_input("Tempo máx. (s)", 1.0, 60.0, step=1.0, key="ga_tmax")
            g[2].number_input("Semente", 0, 10**6, key="ga_seed")
            g[3].checkbox("Semente fixa", key="ga_fixseed")
            st.number_input("Processos em paralelo", 1, 16, key="ga_jobs",
                            help="Se travar no Windows, deixe em 1.")

        submitted = st.form_submit_button("▶ Rodar otimização", type="primary", width="stretch")

    s = st.session_state
    if submitted:
        run_ga_and_store(s)

    res = s.get("ga_result")
    if res:
        show_ga_result(res)


def run_ga_and_store(s):
    obj, bounds = build_objective(s), build_bounds(s)
    pop, gens = int(s["ga_pop"]), int(s["ga_gen"])
    progress = st.progress(0.0, text="Iniciando…")
    live = st.empty()
    gen_hist, designs = [], []
    seen = set()

    def on_generation(gen, total, costs, decoded, metrics):
        order = int(np.argmin(costs))
        gen_hist.append((gen, costs[order], float(np.mean(costs))))
        for c, d, m in zip(costs, decoded, metrics):
            key = tuple(round(v, 6) for v in d.values())
            if m is None or key in seen:
                continue
            seen.add(key)
            designs.append({
                "geração": gen, "custo": c,
                "furo (mm)": d["grain_core"] * 1000, "comp. grão (mm)": d["grain_length"] * 1000,
                "D ext (mm)": d["grain_outer_diameter"] * 1000, "nº grãos": d["grain_number"],
                "garganta (mm)": d["throat_diameter"] * 1000, "ε": d["expansion_ratio"],
                "impulso (N·s)": m["total_impulse"], "queima (s)": m["burn_time"],
                "empuxo médio (N)": m["avg_thrust"], "pressão máx (MPa)": m["max_pressure"] / 1e6,
                "Kn mín": m["kn_min"], "Kn máx": m["kn_max"], "massa (kg)": m["propellant_mass"],
                "Isp (s)": m["isp"],
            })
        progress.progress(gen / total, text=f"Geração {gen}/{total} — melhor custo "
                                            f"{min(g[1] for g in gen_hist):.4f}")
        gh = np.array(gen_hist)
        live.plotly_chart(convergence_figure(gh[:, 0], np.minimum.accumulate(gh[:, 1]), gh[:, 2]),
                          width="stretch", key=f"live_{gen}")

    t0 = time.time()
    try:
        result = run_ga(
            bounds, obj, pop_size=pop, generations=gens, elite=int(s["ga_elite"]),
            tournament_size=int(s["ga_tourn"]), crossover_rate=s["ga_cx"], blx_alpha=s["ga_blx"],
            mutation_rate=s["ga_mut"], mutation_sigma=s["ga_sigma"], sim_dt=s["ga_dt"],
            sim_max_time=s["ga_tmax"], n_jobs=int(s["ga_jobs"]),
            seed=int(s["ga_seed"]) if s["ga_fixseed"] else None, verbose=False,
            callback=on_generation,
        )
    except Exception as e:  # noqa: BLE001
        progress.empty()
        live.empty()
        st.error(f"O AG falhou: {e}")
        return
    progress.empty()
    live.empty()

    s["ga_result"] = dict(
        result=result, objective=obj, designs=pd.DataFrame(designs),
        elapsed=time.time() - t0, dt=s["ga_dt"], tmax=s["ga_tmax"],
        pmax_mpa=s["ga_pmax"], kn=tuple(s["ga_kn"]),
    )


def show_ga_result(res):
    result, obj = res["result"], res["objective"]
    if result.best_metrics is None:
        st.error("Nenhum projeto válido foi encontrado. Afrouxe os limites e tente de novo.")
        return
    p = result.best_params
    # re-simula o melhor projeto com o mesmo dt do AG (reproduz as métricas do AG e dá as curvas)
    hist, m = simulate_history(p, dt=res["dt"], max_time=res["tmax"])
    st.success(f"Otimização concluída em {res['elapsed']:.1f} s — "
               f"{len(res['designs'])} projetos distintos avaliados. "
               f"Melhor custo: {result.best_cost:.4f}")

    st.subheader("Melhor projeto")
    metrics_row(m)
    c1, c2 = st.columns([1, 1])
    with c1:
        geo = pd.DataFrame({
            "Parâmetro": ["Furo (core)", "Comprimento do grão", "Diâmetro externo", "Nº de grãos",
                          "Garganta", "Saída", "Razão de expansão ε"],
            "Valor": [f"{p['grain_core'] * 1000:.2f} mm", f"{p['grain_length'] * 1000:.2f} mm",
                      f"{p['grain_outer_diameter'] * 1000:.2f} mm", f"{p['grain_number']}",
                      f"{p['throat_diameter'] * 1000:.2f} mm", f"{p['exit_diameter'] * 1000:.2f} mm",
                      f"{p['expansion_ratio']:.2f}"],
        })
        st.dataframe(geo, hide_index=True, width="stretch")
    with c2:
        constraints_table(m, obj)

    b1, b2, _ = st.columns([1, 1, 2])
    b1.button("Abrir no simulador", on_click=load_into_sim, args=(p,), width="stretch")
    b2.download_button("Baixar projeto (JSON)", json.dumps(
        {"params_SI": p, "metrics": {k: (v if not isinstance(v, (np.floating, np.integer))
                                         else float(v)) for k, v in m.items()},
         "cost": result.best_cost}, indent=2, default=float),
        "melhor_projeto.json", "application/json", width="stretch")

    tab_conv, tab_space, tab_curves, tab_top = st.tabs(
        ["Convergência", "Espaço de projeto", "Curvas do melhor", "Top projetos"])

    with tab_conv:
        gens, best, mean = zip(*result.history)
        st.plotly_chart(convergence_figure(gens, np.minimum.accumulate(best), mean),
                        width="stretch")

    designs = res["designs"]
    with tab_space:
        opts = [c for c in designs.columns if c != "geração"]
        a, b = st.columns(2)
        xk = a.selectbox("Eixo X", opts, index=opts.index("impulso (N·s)"))
        yk = b.selectbox("Eixo Y", opts, index=opts.index("pressão máx (MPa)"))
        fig = go.Figure(go.Scattergl(
            x=designs[xk], y=designs[yk], mode="markers",
            marker=dict(size=6, color=np.log10(designs["custo"].clip(lower=1e-3)),
                        colorscale="Viridis_r", showscale=True,
                        colorbar=dict(title="log10 custo")),
            customdata=designs[["geração", "custo"]].to_numpy(),
            hovertemplate="geração %{customdata[0]}<br>custo %{customdata[1]:.3f}"
                          f"<br>{xk}: %{{x:.2f}}<br>{yk}: %{{y:.2f}}<extra></extra>"))
        if xk == "impulso (N·s)":
            fig.add_vline(x=obj.target_impulse, line_dash="dash", annotation_text="alvo")
        if yk == "pressão máx (MPa)":
            fig.add_hline(y=obj.max_pressure / 1e6, line_dash="dash", line_color="red",
                          annotation_text="limite")
        fig.update_xaxes(title_text=xk)
        fig.update_yaxes(title_text=yk)
        fig.update_layout(height=480, margin=dict(l=10, r=10, t=10, b=10))
        st.plotly_chart(fig, width="stretch")

    with tab_curves:
        st.plotly_chart(curves_figure(hist, m, res["pmax_mpa"], res["kn"]), width="stretch")
        df = history_df(hist)
        st.download_button("Baixar CSV da curva", df.to_csv(index=False).encode(),
                           "curva_melhor_motor.csv", "text/csv")

    with tab_top:
        top = designs.sort_values("custo").head(15).reset_index(drop=True)
        st.caption("Selecione uma linha para abrir esse projeto no simulador.")
        ev = st.dataframe(top, hide_index=True, width="stretch", on_select="rerun",
                          selection_mode="single-row", key="ga_top_tbl")
        rows = ev.selection.rows if ev and ev.selection else []
        if rows:
            r = top.iloc[rows[0]]
            pr = dict(grain_core=r["furo (mm)"] / 1000, grain_length=r["comp. grão (mm)"] / 1000,
                      grain_outer_diameter=r["D ext (mm)"] / 1000, grain_number=int(r["nº grãos"]),
                      throat_diameter=r["garganta (mm)"] / 1000, expansion_ratio=float(r["ε"]))
            st.button("Abrir selecionado no simulador", on_click=load_into_sim, args=(pr,))


# ----------------------------------------------------------------------------
if st.session_state["page"] == "Simulação":
    page_simulation()
else:
    page_ga()
