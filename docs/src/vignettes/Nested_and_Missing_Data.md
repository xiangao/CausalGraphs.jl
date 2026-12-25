# Nested-Fixable Estimation and Missing Data

```@meta
CurrentModule = CausalGraphs
```

This vignette shows the two pieces that go beyond standard backdoor/front-door
workflows: nested-fixable effects and missing-data weighting. All datasets are
simulated.

Before fitting a regression or calculating a weight, what do we have to check? We use the
graph to see whether we can write the distribution we want in terms of the distribution of
what we observe.

## Nested-Fixable Effects

Say we fail both the a-fixability and the p-fixability checks. We can’t use the ordinary
backdoor or front-door/NPS arguments with the hidden confounding we have in this ADMG. What
if we can identify the effect by a sequence of fixing operations as in One-Line ID? We call
treatment nested-fixable in this case.

Why do we call it “nested”? In a nested Markov model for an ADMG we can move one variable at
a time from the random variables to the fixed ones. Each time we have to change the kernel
for those still random. If we can get the counterfactual distribution we want by a valid
sequence of these operations we have identification.

```@example nested_missing
using CausalGraphs, DataFrames, Random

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
```

```@example nested_missing
(district_T = district(graph, :T),
 children_T = children(graph, :T),
 p_fixable = is_p_fix(graph, :T))
```

```@example nested_missing
draw_graph(graph; direction="TB")
```

For nested-fixable effects, `estimate_causal()` returns augmented nested IPW
(ANIPW) and nested IPW (NIPW) estimates.

Recall that with IPW we balance the measured confounders. Here we have to balance the parts
of the observed distribution entering the nested formula. We use the nested rebalancing
weights. For ANIPW we add outcome regression terms much as we did when we went from IPW to
AIPW.

In this example, `Toxicity` is both a child of `T` and in the same district as
`T`, so p-fixability fails. The nested route is needed because the effect is
identified by a fixing sequence rather than by one adjustment set or one
front-door mediator formula.

```@example nested_missing
Random.seed!(42)
n = 500
U_EI = randn(n); U_ET = randn(n); U_ITox = randn(n)
U_VA = randn(n); U_VCD4 = randn(n)
ViralLoad = randn(n)
Exercise  = randn(n) .+ 0.5 .* U_EI .+ 0.5 .* U_ET
Income    = randn(n) .+ 0.4 .* ViralLoad .+ 0.4 .* U_EI .+ 0.4 .* U_ITox
T         = Float64.(rand(n) .< 1 ./(1 .+ exp.(-(0.5 .* ViralLoad .+ 0.3 .* Income .+ 0.4 .* U_ET))))
Toxicity  = randn(n) .+ 0.6 .* T .+ 0.3 .* U_ITox
Adherence = randn(n) .+ 0.5 .* Toxicity .+ 0.3 .* U_VA
CD4       = randn(n) .+ 0.4 .* T .+ 0.3 .* Adherence .+
            0.2 .* Exercise .+ 0.3 .* ViralLoad .+ 0.3 .* U_VCD4 .+ 0.2 .* U_VA
df = DataFrame(ViralLoad=ViralLoad, Income=Income, Exercise=Exercise,
               T=T, Toxicity=Toxicity, Adherence=Adherence, CD4=CD4)

res = estimate_causal(a=[1, 0], data=df, graph=graph, treatment=:T, outcome=:CD4)
r = x -> round(x, sigdigits=4)
(ACE=r(res[:ANIPW].ACE), lower_ci=r(res[:ANIPW].lower_ci), upper_ci=r(res[:ANIPW].upper_ci))
```

## Missing-Data Weighting

An mDAG extends a causal graph with missingness indicators. A variable such as
`X` has an indicator `Rx` showing whether `X` is observed. Edges into `Rx`
encode the missingness mechanism.

The key identification question is whether the target full-data law can be
recovered from the observed-data law. If it can, the package estimates
observation probabilities and forms inverse-probability weights. Those weights
can be passed to `estimate_causal(...; sample_weights=wts)` so complete cases
are weighted back toward the target population.

We draw two graphs. We put our assumptions about the covariates, treatment and outcome in
the ADMG. How did we come to observe some values and miss others? We put these assumptions
in the mDAG.

For a simple MAR graph, if the probability of observing `X` depends only on
fully observed variables, complete cases can be weighted by the inverse
observation probability. If missingness depends directly on the unobserved
value of `X`, the target law may not be recoverable without additional graph
structure.

```@example nested_missing
mdag = make_mdag(
    obs_variables = ["A", "Y"],
    missing_variables = ["X"],
    missing_indicators = ["Rx"],
    di_edges = [("X", "A"), ("X", "Y"), ("X", "Rx"), ("A", "Y")],
)

ID = ID_algorithm(mdag)
ID.target.id_status
```

```@example nested_missing
draw_graph(mdag)
```

`compute_missing_weights()` estimates the identified missingness propensities
and returns inverse-probability weights that can be passed to
`estimate_causal(...; sample_weights=wts)`.
