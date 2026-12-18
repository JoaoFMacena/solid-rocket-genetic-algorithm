# Diagrama de Classes — Motor-Foguete Sólido
 
Documentação da estrutura de classes do projeto, dividida em dois grupos:
 
- **Modelo físico**: `Propellant`, `BatesGrains`, `Nozzle`, `SolidMotor`
- **Otimização** (`ga_optimizer.py`, dataclasses): `Objective`, `GAResult`
 
---
 
## Visão geral (Mermaid)
 
```mermaid
classDiagram
    direction TB
 
    class Propellant {
        +str name
        +list~tuple~ propellant_table
        +float stagnation_temperature
        +float specific_gas_constant
        +float gamma_chamber
        +float gamma_nozzle
        +float c_star
        +get_propellant_data(key) dict
        fábricas: default_apcp(), Nakka_KNSB()
    }
 
    class BatesGrains {
        +float grain_core  (m)
        +float grain_length  (m)
        +float grain_outer_diameter  (m)
        +int grain_number
        +float grain_density  (kg/m³)
        +int inhibited_ends  (0 ou 1)
        +Propellant propellant
        +get_burn_area() float
        +get_port_area() float
        +get_regression_rate(p, table) float
        +regression(dt, rate) None
        +propellant_mass() float
    }
 
    class Nozzle {
        +float throat_diameter
        +float exit_diameter
        +float throat_area
        +float exit_area
        +float expansion_ratio
        +get_mass_flow(p, propellant) float
        +get_exhaust_velocity(...) tuple
        +get_thrust(...) float
        +get_exit_mass(p, propellant, dt)
        -_mach_from_area_ratio(ratio, gamma)
        -_area_mach_ratio(M, gamma)
        -_resolve_propellant(propellant)
    }
 
    class SolidMotor {
        +internal_diameter, length, mass
        +BatesGrains propellant_grain
        +Nozzle nozzle
        +float ambient_pressure  (Pa)
        +float chamber_pressure  (Pa)
        +float stocked_gas_mass  (kg)
        +float time, regression_rate
        +float mass_flow, thrust
        +float R, T0
        +initial_state() tuple
        +get_chamber_stocked_gas_mass()
        +get_chamber_free_volume() float
        +get_pressure_by_density(rho)
        +get_pressure_by_kn(Ab, At, ...)
    }
 
    class Objective {
        <<dataclass>>
        target_impulse, target_burn_time
        target_avg_thrust
        max_pressure, kn_range
        min_port_throat_ratio
        max_propellant_mass, min_web_thickness
        w_impulse, w_burn_time, w_avg_thrust
        w_mass, w_expansion
        penalty_base, penalty_scale
    }
 
    class GAResult {
        <<dataclass>>
        +dict best_params
        +dict best_metrics
        +float best_cost
        +list history  [(gen, melhor, média)]
        +summary() str
    }
 
    BatesGrains --> Propellant
    Nozzle ..> Propellant : usa (dependência)
    SolidMotor --> BatesGrains : propellant_grain
    SolidMotor --> Nozzle
```
 
---
 
## Modelo físico
 
### `Propellant`
 
Propriedades termoquímicas do propelente.
 
| Atributo | Tipo | Descrição |
|---|---|---|
| `name` | `str` | Nome do propelente |
| `propellant_table` | `list[tuple]` | Tabela de queima (pressão × taxa de regressão) |
| `stagnation_temperature` | `float` | Temperatura de estagnação |
| `specific_gas_constant` | `float` | Constante específica dos gases |
| `gamma_chamber`, `gamma_nozzle` | `float` | Razão de calores específicos (câmara e bocal) |
| `c_star` | `float` | Velocidade característica |
 
**Métodos**
 
- `get_propellant_data(key) -> dict`
 
**Fábricas:** `default_apcp()`, `Nakka_KNSB()`
 
---
 
### `BatesGrains`
 
Geometria e regressão dos grãos BATES.
 
| Atributo | Tipo | Descrição |
|---|---|---|
| `grain_core` | `float` (m) | Diâmetro do núcleo |
| `grain_length` | `float` (m) | Comprimento do grão |
| `grain_outer_diameter` | `float` (m) | Diâmetro externo |
| `grain_number` | `int` | Número de grãos |
| `grain_density` | `float` (kg/m³) | Densidade do grão |
| `inhibited_ends` | `int` (0 ou 1) | Extremidades inibidas |
| `propellant` | `Propellant` | Propelente associado |
 
**Métodos**
 
| Método | Retorno |
|---|---|
| `get_burn_area()` | `float` |
| `get_port_area()` | `float` |
| `get_regression_rate(p, table)` | `float` |
| `regression(dt, rate)` | `None` |
| `propellant_mass()` | `float` |
 
---
 
### `Nozzle`
 
Bocal convergente-divergente. Depende de `Propellant` (uso por parâmetro, sem composição).
 
| Atributo | Tipo |
|---|---|
| `throat_diameter` | `float` |
| `exit_diameter` | `float` |
| `throat_area` | `float` |
| `exit_area` | `float` |
| `expansion_ratio` | `float` |
 
**Métodos públicos**
 
| Método | Retorno |
|---|---|
| `get_mass_flow(p, propellant)` | `float` |
| `get_exhaust_velocity(...)` | `tuple` |
| `get_thrust(...)` | `float` |
| `get_exit_mass(p, propellant, dt)` | — |
 
**Métodos privados**
 
- `_mach_from_area_ratio(ratio, gamma)`
- `_area_mach_ratio(M, gamma)`
- `_resolve_propellant(propellant)`
 
---
 
### `SolidMotor`
 
Classe central: integra grãos, bocal e o estado da câmara ao longo do tempo.
 
| Atributo | Tipo | Descrição |
|---|---|---|
| `internal_diameter`, `length`, `mass` | — | Dimensões e massa da câmara |
| `propellant_grain` | `BatesGrains` | Grãos de propelente |
| `nozzle` | `Nozzle` | Bocal |
| `ambient_pressure` | `float` (Pa) | Pressão ambiente |
| `chamber_pressure` | `float` (Pa) | Pressão na câmara |
| `stocked_gas_mass` | `float` (kg) | Massa de gás armazenada |
| `time`, `regression_rate` | `float` | Tempo e taxa de regressão |
| `mass_flow`, `thrust` | `float` | Vazão mássica e empuxo |
| `R`, `T0` | `float` | Constante dos gases e temperatura de estagnação |
 
**Métodos**
 
| Método | Retorno |
|---|---|
| `initial_state()` | `tuple` |
| `get_chamber_stocked_gas_mass()` | — |
| `get_chamber_free_volume()` | `float` |
| `get_pressure_by_density(rho)` | — |
| `get_pressure_by_kn(Ab, At, ...)` | — |
 
---
 
## Otimização — `ga_optimizer.py` (dataclasses)
 
### `Objective`
 
Define metas, restrições e pesos da função de custo.
 
| Grupo | Campos |
|---|---|
| Metas | `target_impulse`, `target_burn_time`, `target_avg_thrust` |
| Restrições | `max_pressure`, `kn_range`, `min_port_throat_ratio`, `max_propellant_mass`, `min_web_thickness` |
| Pesos | `w_impulse`, `w_burn_time`, `w_avg_thrust`, `w_mass`, `w_expansion` |
| Penalidade | `penalty_base`, `penalty_scale` |
 
### `GAResult`
 
Resultado da execução do algoritmo genético.
 
| Campo | Tipo | Descrição |
|---|---|---|
| `best_params` | `dict` | Melhores parâmetros encontrados |
| `best_metrics` | `dict` | Métricas do melhor indivíduo |
| `best_cost` | `float` | Custo do melhor indivíduo |
| `history` | `list[(gen, melhor, média)]` | Evolução por geração |
 
**Métodos:** `summary() -> str`
 
---
 
## Relações entre classes
 
| Origem | Relação | Destino |
|---|---|---|
| `BatesGrains` | associação (`propellant`) | `Propellant` |
| `Nozzle` | dependência (usa) | `Propellant` |
| `SolidMotor` | composição (`propellant_grain`) | `BatesGrains` |
| `SolidMotor` | composição (`nozzle`) | `Nozzle` |
 
