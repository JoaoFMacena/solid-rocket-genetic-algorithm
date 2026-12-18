import math
import random
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

from engine.grains.bates import BatesGrains
from engine.grains.propellants import Nakka_KNSB
from engine.ballistics.nozzle import Nozzle

P_ATM = 101325.0
G0 = 9.80665
GRAIN_DENSITY = 1841.0  # kg/m³ (KNSB)

GENE_NAMES = [
    "grain_core",
    "grain_length",
    "grain_outer_diameter",
    "grain_number",
    "throat_diameter",
    "expansion_ratio",
]
INTEGER_GENES = {"grain_number"}

DEFAULT_BOUNDS = {
    "grain_core": (0.015, 0.080),
    "grain_length": (0.080, 0.250),
    "grain_outer_diameter": (0.100, 0.100),   # fixo (diâmetro do case)
    "grain_number": (1, 7),
    "throat_diameter": (0.010, 0.030),
    "expansion_ratio": (3.0, 10.0),
}

@dataclass
class Objective:
    target_impulse: float = 1500.0          # N·s
    target_burn_time: float | None = None   # s (opcional)
    target_avg_thrust: float | None = None  # N (opcional)

    max_pressure: float = 7.0e6             # Pa  (limite do case)
    kn_range: tuple = (150.0, 350.0)        # Kn = Ab/At durante toda a queima
    min_port_throat_ratio: float = 2.0      # Aporta_inicial / Agarganta
    max_propellant_mass: float | None = None  # kg
    min_web_thickness: float = 0.004        # m

    # pesos do custo (quanto menor o custo, melhor)
    w_impulse: float = 1.0
    w_burn_time: float = 0.5
    w_avg_thrust: float = 0.5
    w_mass: float = 0.1       # minimizar massa de propelente (relativa)
    w_expansion: float = 0.05  # aproxima pressão de saída da ambiente
    penalty_base: float = 5.0  # custo mínimo somado a qualquer solução inviável
    penalty_scale: float = 20.0


def decode(genes_norm, bounds):
    """Converte genes normalizados [0,1] em parâmetros físicos (com reparos)."""
    p = {}
    for g, name in zip(genes_norm, GENE_NAMES):
        lo, hi = bounds[name]
        v = lo + g * (hi - lo)
        if name in INTEGER_GENES:
            v = int(round(v))
            v = min(max(v, int(lo)), int(hi))
        p[name] = v

    # reparo: furo precisa ser menor que o diâmetro externo (web mínimo)
    p["grain_core"] = min(p["grain_core"], 0.9 * p["grain_outer_diameter"])
    p["exit_diameter"] = p["throat_diameter"] * math.sqrt(p["expansion_ratio"])
    return p


def _regression_rate(grain, pressure, table):
    try:
        r = grain.get_regression_rate(pressure, table)
    except TypeError:
        r = grain.get_regression_rate(pressure)
    return r if r is not None else 0.0


def simulate_motor(p, dt=0.002, max_time=15.0, p_abort=3.0e7):
    """Simula a queima e devolve um dict de métricas."""
    propellant = Nakka_KNSB()
    data = propellant.get_propellant_data()
    R = data["specific_gas_constant"]
    T0 = data["stagnation_temperature"]
    gamma = data.get("gamma_nozzle", data.get("gamma_chamber", 1.4))
    table = data["propellant_table"]

    n = p["grain_number"]
    grain = BatesGrains(
        grain_core=p["grain_core"],
        grain_length=p["grain_length"],
        grain_outer_diameter=p["grain_outer_diameter"],
        grain_number=n,
        grain_density=GRAIN_DENSITY,
        propellant=propellant,
        inhibited_ends=0,
    )
    nozzle = Nozzle(p["throat_diameter"], p["exit_diameter"])

    chamber_length = n * p["grain_length"]
    r_out = p["grain_outer_diameter"] / 2.0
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

    t = 0.0
    impulse = f_max = p_max = 0.0
    kn_min, kn_max = float("inf"), 0.0
    p_int = 0.0  # integral de p dt (pressão média)
    aborted = False

    while (t < max_time and grain.grain_core < grain.grain_outer_diameter
           and grain.grain_length > 0.0):
        vol = free_volume()
        ab = grain.get_burn_area()
        rr = _regression_rate(grain, pc, table)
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
        f_max = max(f_max, thrust)
        p_max = max(p_max, pc)
        p_int += pc * dt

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

    return {
        "total_impulse": impulse,
        "burn_time": t,
        "avg_thrust": impulse / t if t > 0 else 0.0,
        "max_thrust": f_max,
        "max_pressure": p_max,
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
    }


def compute_cost(m, obj: Objective):
    # --- violações de restrições (cada uma normalizada) ---
    viol = 0.0
    viol += max(0.0, m["max_pressure"] / obj.max_pressure - 1.0)
    viol += max(0.0, obj.kn_range[0] / max(m["kn_min"], 1e-9) - 1.0)
    viol += max(0.0, m["kn_max"] / obj.kn_range[1] - 1.0)
    viol += max(0.0, obj.min_port_throat_ratio / max(m["port_throat_ratio"], 1e-9) - 1.0)
    viol += max(0.0, obj.min_web_thickness / max(m["web"], 1e-9) - 1.0)
    if obj.max_propellant_mass:
        viol += max(0.0, m["propellant_mass"] / obj.max_propellant_mass - 1.0)
    if m["aborted"] or m["hit_time_limit"]:
        viol += 1.0

    # --- objetivos ---
    cost = obj.w_impulse * abs(m["total_impulse"] - obj.target_impulse) / obj.target_impulse
    if obj.target_burn_time:
        cost += obj.w_burn_time * abs(m["burn_time"] - obj.target_burn_time) / obj.target_burn_time
    if obj.target_avg_thrust:
        cost += obj.w_avg_thrust * abs(m["avg_thrust"] - obj.target_avg_thrust) / obj.target_avg_thrust

    m_ref = obj.target_impulse / (G0 * 120.0)  # massa ideal para Isp ~120 s
    cost += obj.w_mass * m["propellant_mass"] / m_ref
    cost += obj.w_expansion * abs(math.log(max(m["exit_pressure_ratio"], 1e-3)))

    if viol > 0:
        cost += obj.penalty_base + obj.penalty_scale * viol
    return cost


def _evaluate(args):
    """Worker top-level (picklable para multiprocessing)."""
    params, obj, dt, max_time = args
    try:
        m = simulate_motor(params, dt=dt, max_time=max_time)
        if m["total_impulse"] <= 0:
            return 1e6, m
        return compute_cost(m, obj), m
    except Exception:
        return 1e6, None


@dataclass
class GAResult:
    best_params: dict
    best_metrics: dict
    best_cost: float
    history: list = field(default_factory=list)  # (geração, melhor, média)

    def summary(self):
        p, m = self.best_params, self.best_metrics
        return (
            "=== MELHOR PROJETO ===\n"
            f"Furo (core):       {p['grain_core']*1000:.2f} mm\n"
            f"Comp. do grão:     {p['grain_length']*1000:.2f} mm\n"
            f"Diâmetro externo:  {p['grain_outer_diameter']*1000:.2f} mm\n"
            f"Nº de grãos:       {p['grain_number']}\n"
            f"Garganta:          {p['throat_diameter']*1000:.2f} mm\n"
            f"Saída:             {p['exit_diameter']*1000:.2f} mm (ε={p['expansion_ratio']:.2f})\n"
            "--- desempenho ---\n"
            f"Impulso total:     {m['total_impulse']:.1f} N·s\n"
            f"Tempo de queima:   {m['burn_time']:.2f} s\n"
            f"Empuxo médio/máx:  {m['avg_thrust']:.1f} / {m['max_thrust']:.1f} N\n"
            f"Pressão máx:       {m['max_pressure']/1e6:.2f} MPa\n"
            f"Kn (mín–máx):      {m['kn_min']:.0f} – {m['kn_max']:.0f}\n"
            f"Massa propelente:  {m['propellant_mass']:.3f} kg\n"
            f"Isp:               {m['isp']:.1f} s\n"
            f"Custo:             {self.best_cost:.4f}"
        )


def _tournament(pop, costs, k, rng):
    idx = rng.sample(range(len(pop)), k)
    return pop[min(idx, key=lambda i: costs[i])]


def _crossover_blx(a, b, alpha, rng):
    child = []
    for x, y in zip(a, b):
        lo, hi = min(x, y), max(x, y)
        d = hi - lo
        v = rng.uniform(lo - alpha * d, hi + alpha * d)
        child.append(min(max(v, 0.0), 1.0))
    return child


def _mutate(ind, rate, sigma, rng):
    out = []
    for g in ind:
        if rng.random() < rate:
            g = min(max(g + rng.gauss(0.0, sigma), 0.0), 1.0)
        out.append(g)
    return out


def run_ga(
    bounds=DEFAULT_BOUNDS,
    objective: Objective | None = None,
    pop_size=40,
    generations=40,
    elite=2,
    tournament_size=3,
    crossover_rate=0.9,
    blx_alpha=0.3,
    mutation_rate=0.25,
    mutation_sigma=0.12,
    sim_dt=0.002,
    sim_max_time=15.0,
    n_jobs=1,
    seed=None,
    verbose=True,
    callback=None,
) -> GAResult:
    """Executa o GA e devolve o melhor projeto encontrado.

    callback (opcional): função chamada a cada geração com
    callback(gen, generations, costs, decoded, metrics) -- usada pelo app Streamlit
    para barra de progresso e para registrar todos os projetos avaliados.
    """
    objective = objective or Objective()
    rng = random.Random(seed)
    n_genes = len(GENE_NAMES)

    pop = [[rng.random() for _ in range(n_genes)] for _ in range(pop_size)]
    cache = {}
    executor = ProcessPoolExecutor(max_workers=n_jobs) if n_jobs > 1 else None

    def evaluate_population(population):
        decoded = [decode(ind, bounds) for ind in population]
        keys = [tuple(round(v, 6) for v in d.values()) for d in decoded]
        todo = [(k, d) for k, d in dict(zip(keys, decoded)).items() if k not in cache]
        jobs = [(d, objective, sim_dt, sim_max_time) for _, d in todo]
        results = executor.map(_evaluate, jobs) if executor else map(_evaluate, jobs)
        for (k, _), res in zip(todo, results):
            cache[k] = res
        return [cache[k][0] for k in keys], decoded, [cache[k][1] for k in keys]

    best = (float("inf"), None, None)
    history = []

    try:
        for gen in range(generations + 1):
            costs, decoded, metrics = evaluate_population(pop)

            order = sorted(range(pop_size), key=lambda i: costs[i])
            if costs[order[0]] < best[0]:
                i = order[0]
                best = (costs[i], decoded[i], metrics[i])

            mean_cost = sum(costs) / pop_size
            history.append((gen, costs[order[0]], mean_cost))
            if verbose:
                print(f"Geração {gen:3d} | melhor={costs[order[0]]:.4f} "
                      f"| média={mean_cost:.4f} | melhor global={best[0]:.4f}")

            if callback is not None:
                callback(gen, generations, costs, decoded, metrics)

            if gen == generations:
                break

            # elitismo + reprodução
            new_pop = [pop[i][:] for i in order[:elite]]
            while len(new_pop) < pop_size:
                pa = _tournament(pop, costs, tournament_size, rng)
                pb = _tournament(pop, costs, tournament_size, rng)
                child = _crossover_blx(pa, pb, blx_alpha, rng) if rng.random() < crossover_rate else pa[:]
                new_pop.append(_mutate(child, mutation_rate, mutation_sigma, rng))
            pop = new_pop
    finally:
        if executor:
            executor.shutdown()

    return GAResult(best_params=best[1], best_metrics=best[2],
                    best_cost=best[0], history=history)


def plot_history(result: GAResult):
    """Gráfico de convergência (requer matplotlib)."""
    import matplotlib.pyplot as plt
    gens, best, mean = zip(*result.history)
    plt.plot(gens, best, label="Melhor")
    plt.plot(gens, mean, label="Média")
    plt.yscale("log")
    plt.xlabel("Geração")
    plt.ylabel("Custo")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.show()


if __name__ == "__main__":  
    obj = Objective(
        target_impulse=1500.0,
        max_pressure=7.0e6,
        kn_range=(150.0, 350.0),
    )
    result = run_ga(DEFAULT_BOUNDS, obj, pop_size=30, generations=30,
                    n_jobs=4, seed=42)
    print(result.summary())
    plot_history(result)
