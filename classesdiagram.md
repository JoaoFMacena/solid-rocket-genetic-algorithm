# Diagrama de classes

O diagrama resume as responsabilidades e relações entre as classes, sem detalhar parâmetros físicos ou cálculos do modelo.

```mermaid
classDiagram
    class SolidMotor
    class BatesGrains
    class Nozzle
    class Propellant
    class Objective
    class GAResult

    SolidMotor *-- BatesGrains : usa na simulacao
    SolidMotor *-- Nozzle : usa na simulacao
    BatesGrains --> Propellant : consulta dados do modelo

    note for SolidMotor "Coordena o estado da simulacao"
    note for BatesGrains "Representa um componente simulado"
    note for Nozzle "Representa um componente simulado"
    note for Propellant "Fornece dados ao modelo"
    note for Objective "Entrada do fluxo de otimizacao"
    note for GAResult "Contem o resultado do fluxo"
```

`Objective` e `GAResult` participam do fluxo de otimizacao, mas nao mantem uma associacao direta entre si.
