"""Simulação do motor com histórico completo, usada pelo app Streamlit.

Replica o laço de ga_optimizer.simulate_motor (mesmas equações e mesmas métricas),
mas devolve também as curvas ao longo do tempo. Não imprime nada.
"""
import math

import numpy as np

from engine.ballistics.nozzle import Nozzle
from engine.grains.bates import BatesGrains
from engine.grains.propellants import Nakka_KNSB
from ga_optimizer import G0, GRAIN_DENSITY, P_ATM

# Limite superior de cada classe de impulso (N·s) - classificação NAR/Tripoli
_CLASSES = [
    ("A", 2.5), ("B", 5), ("C", 10), ("D", 20), ("E", 40), ("F", 80),
    ("G", 160), ("H", 320), ("I", 640), ("J", 1280), ("K", 2560),
    ("L", 5120), ("M", 10240), ("N", 20480), ("O", 40960),
]


def motor_class(total_impulse):
    if total_impulse <= 1.25:
        return "< A"
    for letter, upper in _CLASSES:
        if total_impulse <= upper:
            return letter
    return "> O"


def simulate_history(params, dt=0.001, max_time=15.0, p_abort=3.0e7):
    """Simula a queima. Retorna (history, metrics).

    params: grain_core, grain_length, grain_outer_diameter (m), grain_number,
            throat_diameter (m), expansion_ratio (ou exit_diameter), inhibited_ends (0/1).
    """
    propellant = Nakka_KNSB()
    data = propellant.get_propellant_data()
    R = data["specific_gas_constant"]
    T0 = data["stagnation_temperature"]
    gamma = data.get("gamma_nozzle", data.get("gamma_chamber", 1.4))
    table = data["propellant_table"]

    n = int(params["grain_number"])
    exit_d = params.get("exit_diameter") or (
        params["throat_diameter"] * math.sqrt(params["expansion_ratio"])
    )
    grain = BatesGrains(
        grain_core=params["grain_core"],
        grain_length=params["grain_length"],
        grain_outer_diameter=params["grain_outer_diameter"],
        grain_number=n,
        grain_density=GRAIN_DENSITY,
        propellant=propellant,
        inhibited_ends=int(params.get("inhibited_ends", 0)),
    )
    nozzle = Nozzle(params["throat_diameter"], exit_d)

    chamber_length = n * params["grain_length"]
    r_out = params["grain_outer_diameter"] / 2.0
    chamber_vol_total = math.pi * r_out ** 2 * chamber_length

    def free_volume():
        gv = n * math.pi * ((grain.grain_outer_diameter / 2.0) ** 2
                            - (grain.grain_core / 2.0) ** 2) * grain.grain_length
        return max(chamber_vol_total - gv, 1e-6)

    m0 = grain.propellant_mass()
    port_throat = grain.get_port_area() / nozzle.throat_area
    web = (grain.grain_outer_diameter - grain.grain_core) / 2.0

    pc = P_ATM
    gas_mass = P_ATM * free_volume() / (R * T0)

    keys = ("time", "thrust", "pressure", "mass_flow", "kn", "regression_rate",
            "core_diameter", "grain_length", "propellant_mass")
    h = {k: [] for k in keys}

    t = 0.0
    impulse = f_max = p_max = 0.0
    t_f_max = t_p_max = 0.0
    kn_min, kn_max = float("inf"), 0.0
    p_int = 0.0
    aborted = False

    while (t < max_time and grain.grain_core < grain.grain_outer_diameter
           and grain.grain_length > 0.0):
        vol = free_volume()
        ab = grain.get_burn_area()
        rr = grain.get_regression_rate(pc, table) or 0.0
        gen = ab * rr * grain.grain_density * dt

        out = nozzle.get_exit_mass(chamber_pressure=pc, propellant=propellant, time_step=dt)
        out = min(out, gas_mass + gen)
        gas_mass = max(gas_mass + gen - out, 0.0)
        pc = max((gas_mass / vol) * R * T0, P_ATM)

        thrust = nozzle.get_thrust(pc, p_amb=P_ATM, mdot=out / dt,
                                   Ae=nozzle.exit_area, At=nozzle.throat_area,
                                   gamma=gamma, R_spec=R, Tc=T0)

        kn = ab / nozzle.throat_area
        kn_min, kn_max = min(kn_min, kn), max(kn_max, kn)
        impulse += thrust * dt
        if thrust > f_max:
            f_max, t_f_max = thrust, t
        if pc > p_max:
            p_max, t_p_max = pc, t
        p_int += pc * dt

        h["time"].append(t)
        h["thrust"].append(thrust)
        h["pressure"].append(pc)
        h["mass_flow"].append(out / dt)
        h["kn"].append(kn)
        h["regression_rate"].append(rr)
        h["core_diameter"].append(grain.grain_core)
        h["grain_length"].append(grain.grain_length)
        h["propellant_mass"].append(grain.propellant_mass())

        if pc > p_abort:
            aborted = True
            break

        grain.regression(dt, rr)
        t += dt

    p_avg = p_int / t if t > 0 else P_ATM
    try:
        _, pe, _ = nozzle.get_exhaust_velocity(p_avg, propellant)
    except Exception:
        pe = P_ATM

    metrics = {
        "total_impulse": impulse,
        "burn_time": t,
        "avg_thrust": impulse / t if t > 0 else 0.0,
        "max_thrust": f_max,
        "t_max_thrust": t_f_max,
        "max_pressure": p_max,
        "t_max_pressure": t_p_max,
        "avg_pressure": p_avg,
        "exit_pressure_ratio": pe / P_ATM,
        "kn_min": kn_min if kn_min != float("inf") else 0.0,
        "kn_max": kn_max,
        "propellant_mass": m0,
        "isp": impulse / (m0 * G0) if m0 > 0 else 0.0,
        "port_throat_ratio": port_throat,
        "web": web,
        "aborted": aborted,
        "hit_time_limit": t >= max_time,
        "motor_class": motor_class(impulse),
        "exit_diameter": nozzle.exit_diameter,
    }
    history = {k: np.asarray(v, dtype=float) for k, v in h.items()}
    return history, metrics


def check_constraints(m, obj):
    """Confere as restrições do Objective. Retorna lista de dicts (nome, valor, limite, ok)."""
    rows = [
        ("Pressão máxima (MPa)", m["max_pressure"] / 1e6, f"≤ {obj.max_pressure / 1e6:.2f}",
         m["max_pressure"] <= obj.max_pressure),
        ("Kn mínimo", m["kn_min"], f"≥ {obj.kn_range[0]:.0f}", m["kn_min"] >= obj.kn_range[0]),
        ("Kn máximo", m["kn_max"], f"≤ {obj.kn_range[1]:.0f}", m["kn_max"] <= obj.kn_range[1]),
        ("Porta / garganta (inicial)", m["port_throat_ratio"],
         f"≥ {obj.min_port_throat_ratio:.2f}", m["port_throat_ratio"] >= obj.min_port_throat_ratio),
        ("Web (mm)", m["web"] * 1000, f"≥ {obj.min_web_thickness * 1000:.1f}",
         m["web"] >= obj.min_web_thickness),
    ]
    if obj.max_propellant_mass:
        rows.append(("Massa de propelente (kg)", m["propellant_mass"],
                     f"≤ {obj.max_propellant_mass:.2f}",
                     m["propellant_mass"] <= obj.max_propellant_mass))
    rows.append(("Queima completa (sem abortar / sem estourar o tempo)",
                 "ok" if not (m["aborted"] or m["hit_time_limit"]) else "falhou", "—",
                 not (m["aborted"] or m["hit_time_limit"])))
    return [dict(zip(("nome", "valor", "limite", "ok"), r)) for r in rows]
