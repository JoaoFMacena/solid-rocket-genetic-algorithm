# Solid Rocket Genetic Algorithm

Projeto experimental de software para simulação numérica e visualização de modelos de motores-foguete sólidos, com uma interface interativa e um algoritmo genético.

## Estrutura do projeto

```
.
├── app.py                     # Interface interativa
├── ga_optimizer.py            # Rotinas do algoritmo genético
├── simulation.py              # Simulação e geração de histórico
├── main.py                    # Execução e integração dos componentes
├── visualization.py           # Gráficos e métricas
├── requirements.txt           # Dependências Python
└── engine/
    ├── ballistics/            # Componentes do modelo numérico
    ├── grains/                # Modelos usados pela simulação
    └── input_format.txt       # Arquivo-template
```

## Fundamentação teórica: Algoritmo Genético

Algoritmos Genéticos (AGs) são métodos de otimização estocástica inspirados na seleção natural, propostos por Holland (1975) e popularizados por Goldberg (1989). Em vez de avaliar uma única solução por vez, o AG mantém uma **população** de soluções candidatas que evolui ao longo de **gerações**. Isso o torna adequado a problemas não lineares, com muitos mínimos locais e sem gradiente disponível, como o projeto de um motor-foguete sólido, em que cada avaliação exige rodar um modelo de balística interna.

### Como o AG é aplicado neste projeto

O AG (`ga_optimizer.py`) busca os parâmetros de projeto do motor. Cada candidato é avaliado pela simulação (`simulation.py`), que gera o histórico de pressão e empuxo, e a aptidão é calculada a partir dessas curvas.

| Componente | Descrição | No projeto |
|---|---|---|
| **Indivíduo / cromossomo** | Vetor com as variáveis de projeto | [variáveis otimizadas, por exemplo geometria do grão e da garganta] |
| **Função de aptidão** | Mede a qualidade do indivíduo, com penalizações para restrições violadas | [métrica usada, por exemplo impulso total ou erro em relação a uma curva alvo] |
| **Seleção** | Favorece os pais mais aptos (torneio, roleta, ranking). Ver Goldberg e Deb (1991) | [método] |
| **Cruzamento** | Combina dois pais para gerar filhos. Para variáveis contínuas, o SBX é comum (Deb e Agrawal, 1995) | [operador] |
| **Mutação** | Perturba genes para manter a diversidade e evitar convergência prematura | [operador e taxa] |
| **Elitismo** | Preserva os melhores indivíduos entre gerações | [sim/não, quantos] |

### Ciclo do algoritmo

1. Gerar a população inicial aleatoriamente dentro dos limites das variáveis.
2. Avaliar a aptidão de cada indivíduo por meio da simulação.
3. Selecionar os pais.
4. Aplicar cruzamento e mutação.
5. Aplicar elitismo e formar a nova geração.
6. Repetir os passos 2 a 5 até o critério de parada (número de gerações ou estagnação da aptidão).

### Por que funciona

O fundamento clássico é o **teorema dos esquemas** de Holland: padrões curtos e de baixa ordem, com aptidão acima da média, tendem a crescer exponencialmente nas gerações seguintes. Mitchell (1996) e Whitley (1994) discutem os limites dessa explicação e o equilíbrio entre **exploração** (busca global, favorecida por mutação e diversidade) e **explotação** (refinamento local, favorecido por seleção forte e elitismo).

### Otimização multiobjetivo

Quando há objetivos conflitantes (por exemplo, maximizar o impulso e minimizar a massa), usa-se a **fronteira de Pareto**. O NSGA-II (Deb et al., 2002) é a referência mais usada nesse caso.

### Referências

1. HOLLAND, J. H. *Adaptation in Natural and Artificial Systems*. University of Michigan Press, 1975.
2. GOLDBERG, D. E. *Genetic Algorithms in Search, Optimization and Machine Learning*. Addison-Wesley, 1989.
3. GOLDBERG, D. E.; DEB, K. A comparative analysis of selection schemes used in genetic algorithms. In: *Foundations of Genetic Algorithms*, v. 1, p. 69-93, 1991.
4. WHITLEY, D. A genetic algorithm tutorial. *Statistics and Computing*, v. 4, n. 2, p. 65-85, 1994.
5. DEB, K.; AGRAWAL, R. B. Simulated binary crossover for continuous search space. *Complex Systems*, v. 9, n. 2, p. 115-148, 1995.
6. MITCHELL, M. *An Introduction to Genetic Algorithms*. MIT Press, 1996.
7. DEB, K.; PRATAP, A.; AGARWAL, S.; MEYARIVAN, T. A fast and elitist multiobjective genetic algorithm: NSGA-II. *IEEE Transactions on Evolutionary Computation*, v. 6, n. 2, p. 182-197, 2002.
8. KATOCH, S.; CHAUHAN, S. S.; KUMAR, V. A review on genetic algorithm: past, present, and future. *Multimedia Tools and Applications*, v. 80, p. 8091-8126, 2021.

## Tecnologias

- Python
- Streamlit
- NumPy, Pandas, Plotly e Matplotlib

As dependências Python estão listadas em [`requirements.txt`](requirements.txt).

## Escopo e limitações

O código serve para experimentação com software e modelos numéricos. Simulações são aproximações e podem conter erros, simplificações ou hipóteses inadequadas. O projeto não substitui revisão técnica independente, normas aplicáveis ou avaliação profissional de segurança.

O código serve para experimentação com software e modelos numéricos. Simulações são aproximações e podem conter erros, simplificações ou hipóteses inadequadas. O projeto não substitui revisão técnica independente, normas aplicáveis ou avaliação profissional de segurança.
