# CausalGraphs.jl

Suppose we suspect that two observed variables have a common cause but we don’t observe it. In `CausalGraphs.jl` I draw a bidirected edge between them. I use an ordinary arrow for a causal relation. The graph I use here is an ADMG.

I find it convenient to start with the graph. We proceed as follows.

1. Build an ADMG with directed and bidirected edges.
2. Check whether an effect is a-fixable, p-fixable, nested-fixable, identified
   by the general ID algorithm, or not identified.
3. Route to the estimator that matches the identification result.
4. Optionally identify missing-data mechanisms on an mDAG and pass
   inverse-probability weights into the causal estimator.

Suppose we can adjust for a set of observed variables. We can use backdoor TMLE. What if we
can’t? Depending on the graph we can try front-door or NPS TMLE, nested ANIPW or NIPW. We
can fit the nuisance functions parametrically or use MLJ. We also have graph utilities, the
symbolic Pearl-Shpitser ID algorithm for ADMGs, a plug-in estimator for discrete ID
functionals with finite support and missing-data weights for mDAGs.

`CausalGraphs.jl` brings together ideas and workflows from Anna Guo and Razieh
Nabi's R packages [`flexCausal`](https://github.com/annaguo-bios/flexCausal)
and [`flexMissing`](https://github.com/annaguo-bios/flexMissing), rewritten and
adapted for Julia.

## Install/Load Locally

From this directory:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()

using CausalGraphs
```

Run tests:

```julia
using Pkg
Pkg.test()
```

## Vignettes

Full documentation: **https://xiangao.github.io/CausalGraphs.jl/dev/**

| Vignette | Description |
|---|---|
| [Graphs and Identification](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Graphs_and_Identification/) | ADMG construction, graph visualization, graph properties, and `identify()` routing |
| [General ADMG ID Algorithm](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/ADMG_ID_Algorithm/) | Symbolic Pearl-Shpitser ID, finite-support plug-in estimation with EIF CIs, hedge failures, and fixing diagnostics |
| [Real Example: Berkeley Admissions with ID](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Berkeley_Admissions_ID/) | Real-data front-door ADMG, Pearl-Shpitser ID functional, finite-support plug-in estimation with EIF CIs, and non-identification sensitivity |
| [Estimation: Backdoor and Front-Door](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Estimation_Backdoor_Frontdoor/) | Backdoor/a-fixable and front-door/p-fixable estimation workflows |
| [Nested-Fixable Estimation and Missing Data](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Nested_and_Missing_Data/) | Nested-fixable effects, ANIPW/NIPW, and missing-data weighting with mDAGs |
| [Real Example: Smoking Cessation and Weight Change](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Smoking_Cessation_NHEFS/) | End-to-end NHEFS example: hypothesize a graph, identify, estimate, and compare assumptions |
| [Economics Example: Job Training and Earnings](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Job_Training_NSW/) | NSW job-training example: experimental assignment, measured selection, unmeasured selection, identification, and estimation |
| [Economics Example: Job Search Mediation](https://xiangao.github.io/CausalGraphs.jl/dev/vignettes/Job_Search_Mediation_JOBS/) | JOBS II mediation example: DAG, total-effect identification and estimation, natural direct and indirect effects |

The Quarto sources live in [`vignettes/`](vignettes/README.md).

## Quick Start

```julia
using CausalGraphs, DataFrames, Random

Random.seed!(1)
n = 500
X = randn(n)
A = Float64.(rand(n) .< 1 ./ (1 .+ exp.(-X)))
Y = 2 .* A .+ X .+ randn(n)
data = DataFrame(X=X, A=A, Y=Y)

graph = make_graph(
    vertices = [:X, :A, :Y],
    di_edges = [(:X, :A), (:X, :Y), (:A, :Y)],
)

draw_graph(graph)

id = identify(graph, :A, :Y)
id.strategy

result = estimate_causal(
    a = [1, 0],
    data = data,
    graph = graph,
    treatment = :A,
    outcome = :Y,
)

result[:TMLE].ACE
result[:TMLE].lower_ci
result[:TMLE].upper_ci
```

## Features

### Graphs

- `make_graph()` constructor for ADMGs
- Mermaid and Graphviz DOT graph export with `draw_graph()`, `to_mermaid()`,
  and `to_dot()`
- Directed and bidirected edges
- Ancestors, descendants, parents, children
- Districts and all districts
- Markov blankets and Markov pillows
- Subgraphs and fixed graphs
- Reachable closures
- Fixability and primal-fixability checks
- General fixing sequences
- Nonparametric saturation and Markov-blanket shielding checks

### Identification

`identify(graph, treatment, outcome)` returns a named tuple whose `strategy` is
one of:

| Strategy | Meaning |
|---|---|
| `:a_fixable` | Backdoor/a-fixable effect |
| `:p_fixable` | Front-door, primal-fixable, or NPS effect |
| `:nested_fixable` | Identified by a One-Line-ID style nested check |
| `:id_algorithm` | Identified by the general Pearl-Shpitser ID algorithm; routed to finite-support plug-in estimation with EIF CIs for discrete variables |
| `:not_identified` | Not identified by the implemented criteria |

For symbolic identification without estimator routing, use
`ID_algorithm(graph, treatment, outcome)`. For direct finite-support plug-in
estimation of a symbolic ID functional, use `estimate_id(...)`.

### Estimation

The main entry point is `estimate_causal(...)`. It routes automatically based on
the graph:

| Strategy | Returned estimators |
|---|---|
| a-fixable | `:TMLE`, `:Onestep`, `:Gcomp`, `:IPW` |
| p-fixable | `:TMLE`, `:Onestep` |
| nested-fixable | `:ANIPW`, `:NIPW` |
| ID-algorithm | `:IDPlugin` with finite-support EIF CIs for discrete variables |

Why the restriction to discrete variables? For the ID plug-in estimate we go through every
value in the observed support. We don’t get a general TMLE for continuous variables this
way.

If [`NPCausal.jl`](https://github.com/xiangao/NPCausal.jl) is also installed
and loaded, `estimate_causal_npcausal(...)` can use `CausalGraphs.jl` for
identification and route supported effects through the `NPCausal` namespace:

```julia
using Pkg
Pkg.add(url="https://github.com/xiangao/NPCausal.jl")

using CausalGraphs, NPCausal

graph = make_graph(
    vertices = [:A, :M, :Y],
    di_edges = [(:A, :M), (:M, :Y)],
    bi_edges = [(:A, :Y)],
)

res = estimate_causal_npcausal(
    a = [1, 0],
    data = data,
    graph = graph,
    treatment = :A,
    outcome = :Y,
    nsplits = 5,
)

r = x -> round(x, sigdigits=4)
(ACE = r(res[:TMLE].ACE),
 lower_ci = r(res[:TMLE].lower_ci),
 upper_ci = r(res[:TMLE].upper_ci))
```

The bridge covers backdoor/a-fixable effects via `NPCausal.ate`, p-fixable
effects via NPS TMLE, nested-fixable effects via ANIPW, and finite-support
discrete ID-algorithm functionals via `:IDPlugin`.

The argument `a` can be a scalar, such as `a=1`, for `E[Y(a)]`, or a length-two
vector, such as `a=[1,0]`, for an ACE contrast.

Treatments are currently expected to be binary and coded as `0/1`.

### Nuisance Models

Default nuisance fits are implemented directly in Julia for numeric
`DataFrame` columns:

- linear regression for continuous outcomes,
- logistic regression for binary outcomes and propensity scores,
- weighted GLM/ridge-style nuisance fitting when `sample_weights` are supplied.

MLJ-based stacked ensembles are available through:

```julia
superlearner(binary=true)
superlearner(binary=false)
```

With MLJ/SuperLearner we can fit on one part of the sample and predict on another. Can we use `sample_weights` too? For now we can use them with the default or GLM fits. We can’t use them with cross-fitted MLJ models.

### Missing Data

I use `make_mdag()`, `ID_algorithm()`, and `propensity()` in CausalGraphs.jl to see whether we can identify the missingness probabilities and to estimate them. Given the estimates I use `compute_missing_weights()` to get the inverse probability weights for `estimate_causal`.

```julia
using CausalGraphs, DataFrames

mdag = make_mdag(
    obs_variables = ["A", "Y"],
    missing_variables = ["X"],
    missing_indicators = ["Rx"],
    di_edges = [("X", "A"), ("X", "Y"), ("X", "Rx"), ("A", "Y")],
)

ID = ID_algorithm(mdag)
wts = compute_missing_weights(mdag, data_with_missing;
                              ID=ID, complete_cases_only=true)

result = estimate_causal(
    a = [1, 0],
    data = dropmissing(data_with_missing),
    graph = graph,
    treatment = :A,
    outcome = :Y,
    sample_weights = wts,
)
```

## Examples

### Front-Door / NPS

```julia
graph = make_graph(
    vertices = [:X, :A, :M, :Y],
    bi_edges = [(:A, :Y)],
    di_edges = [(:X, :A), (:X, :Y), (:X, :M), (:A, :M), (:M, :Y)],
)

identify(graph, :A, :Y).strategy

result = estimate_causal(
    a = [1, 0],
    data = data,
    graph = graph,
    treatment = :A,
    outcome = :Y,
)

result[:TMLE].ACE
```

### Nested-Fixable Effect

```julia
graph = make_graph(
    vertices = [:ViralLoad, :Income, :Exercise, :T, :Toxicity, :Adherence, :CD4],
    di_edges = [
        (:ViralLoad, :T), (:ViralLoad, :CD4),
        (:Income, :T), (:Exercise, :CD4),
        (:T, :Toxicity), (:T, :CD4),
        (:Toxicity, :Adherence), (:Adherence, :CD4),
    ],
    bi_edges = [
        (:Income, :Toxicity),
        (:Exercise, :Income),
        (:Exercise, :T),
        (:ViralLoad, :Adherence),
        (:ViralLoad, :CD4),
    ],
)

identify(graph, :T, :CD4).strategy

result = estimate_causal(
    a = [1, 0],
    data = data,
    graph = graph,
    treatment = :T,
    outcome = :CD4,
)

result[:ANIPW].ACE
```

## How The Method Works

The graph determines the identification strategy before estimation starts.

For a-fixable effects, the package uses the Markov pillow of the treatment as
the adjustment set. It estimates `E[Y | A, mp(A)]` and `P(A | mp(A))`, then
returns plug-in/G-computation, IPW, one-step/AIPW, and TMLE estimates.

Suppose we have a p-fixable effect. Which variables precede treatment? Which are in the
district of the treatment? We need these two groups and the remaining post-treatment
variables. For NPS we fit the outcome regression and then a sequence of regressions in
topological order. We use density ratios in the observed-data estimating equation. How do we
get the TMLE? We update the propensity, the outcome regression and the successive
regressions until the empirical estimating equation is close to zero or we reach the
iteration limit.

Suppose we have neither of the first two cases. Can we still estimate the effect? For a
nested-fixable effect we find the ancestors of the outcome and the modified districts as in
One-Line-ID. From the intrinsic kernels we get the nested rebalancing weights. We can now
calculate the nested IPW estimate. We can also augment it with the outcome regressions.

Suppose one person has twice the probability of being observed as another. For inverse
probability weighting we want to give that person half as much weight. We use the mDAG tools
in CausalGraphs.jl to identify and estimate the probabilities. We then use the resulting
weights on the rows in estimating the causal effect.

## R-to-Julia Naming

The package follows Julia-style snake_case names:

| Concept | Julia |
|---|---|
| ADMG constructor | `make_graph` |
| One-Line ID style routing | `identify` |
| Causal effect estimation | `estimate_causal` |
| Markov blanket | `markov_blanket` |
| Markov pillow | `markov_pillow` |
| mDAG constructor | `make_mdag` |
| Missing-data identification | `ID_algorithm` |
| Missing-data IPW | `compute_missing_weights` |
| SuperLearner stack | `superlearner` |

## Current Limitations

- Treatments are currently binary and coded as `0/1`.
- Kernel `densratio` is not implemented.
- `sample_weights` are supported for default/GLM nuisance fits, but not for
  cross-fitted MLJ/SuperLearner nuisance fits.

## References

The implementation is based on ideas from:

- Bhattacharya, Nabi, and Shpitser. *Semiparametric Inference for Causal Effects
  in Graphical Models with Hidden Variables*.
- Shpitser and Pearl. *Identification of Joint Interventional Distributions in
  Recursive Semi-Markovian Causal Models*.
- Richardson, Robins, and Shpitser. *Nested Markov Properties for Acyclic
  Directed Mixed Graphs*.
- Guo and Nabi. *Average Causal Effect Estimation in DAGs with Hidden
  Variables: Extensions of Back-Door and Front-Door Criteria*.
- Guo and Nabi. *Weighting-Based Identification and Estimation in Graphical
  Models of Missing Data*.
- Anna Guo and Razieh Nabi's R package
  [`flexCausal`](https://github.com/annaguo-bios/flexCausal), for causal effect
  estimation in ADMGs with hidden variables.
- Anna Guo and Razieh Nabi's R package
  [`flexMissing`](https://github.com/annaguo-bios/flexMissing), for
  weighting-based identification and estimation in graphical models of missing
  data.
