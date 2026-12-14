# EquilibriumFramework

A small Julia framework for writing **mixed complementarity problems (MCP)** — such as market equilibrium models — and solving them as **mixed-integer linear programs (MIP)** with [JuMP](https://github.com/jump-dev/JuMP.jl).

Each complementarity pair `0 ≤ F(x) ⊥ y ≥ 0` is reformulated with the Fortuny-Amat & McCarl (big-M) linearization: a binary variable decides which side of the pair is binding, so any MIP solver (HiGHS by default) can find the equilibrium.

## Why

Equilibrium models of energy and commodity markets are usually written as the KKT conditions of each agent (firms, consumers, market operator) plus market-clearing conditions. Instead of writing the big-M constraints by hand for every pair, you describe each condition once and the framework generates the MIP constraints for you.

## Requirements

- Julia 1.10 or later (tested with 1.13.5)
- [JuMP](https://github.com/jump-dev/JuMP.jl) 1.x
- [HiGHS](https://github.com/jump-dev/HiGHS.jl) (default LP/MIP solver)

The comparison examples also use [Ipopt](https://github.com/jump-dev/Ipopt.jl), [Complementarity.jl](https://github.com/chkwon/Complementarity.jl) and [Plots](https://github.com/JuliaPlots/Plots.jl).

All dependencies are declared in `Project.toml`, with the exact tested versions pinned in `Manifest.toml`.

## Getting started

The framework is not a registered package. Clone the repository and install the dependencies into the project environment:

```bash
git clone https://github.com/GuilhermePFM/EquilibriumFramework
cd EquilibriumFramework
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Then `include` the framework from a script or REPL started with `--project=.`:

```julia
using JuMP, HiGHS
include("marketEquilibrium.jl")
```

The example scripts run the same way:

```bash
julia --project=. examples_pancho.jl
julia --project=. examples_contract.jl
julia --project=. teste_kkt.jl
julia --project=. modeloIterativo.jl
julia --project=. fixedPoint.jl
```

### Example: two firms and a consumer

Inverse demand `p = 100 − d`, firm 1 with marginal cost `2·q1` and firm 2 with marginal cost `q2` (adapted from `example_1` in `examples_pancho.jl`):

```julia
using JuMP, HiGHS
include("marketEquilibrium.jl")

m = Model(HiGHS.Optimizer)

@variable(m, q1 >= 0)
@variable(m, q2 >= 0)
@variable(m, d  >= 0)
@variable(m, p)

# Consumer:  100 - d - p ≤ 0  ⊥  d ≥ 0
c     = LowerOrEqualThanEquilibriumConstraint([d, p], [-1, -1], 100)
cdual = GreaterOrEqualThanEquilibriumConstraint([d], [1], 0)
add_equilibrium_constraint(m, ComplementarityEquilibriumConstraint(c, cdual))

# Firm 1:  p - 2 q1 ≤ 0  ⊥  q1 ≥ 0
f1     = LowerOrEqualThanEquilibriumConstraint([p, q1], [1, -2], 0)
f1dual = GreaterOrEqualThanEquilibriumConstraint([q1], [1], 0)
add_equilibrium_constraint(m, ComplementarityEquilibriumConstraint(f1, f1dual))

# Firm 2:  p - q2 ≤ 0  ⊥  q2 ≥ 0
f2     = LowerOrEqualThanEquilibriumConstraint([p, q2], [1, -1], 0)
f2dual = GreaterOrEqualThanEquilibriumConstraint([q2], [1], 0)
add_equilibrium_constraint(m, ComplementarityEquilibriumConstraint(f2, f2dual))

# Market clearing:  d - q1 - q2 = 0  ⊥  p free
cl     = EqualEquilibriumConstraint([d, q1, q2], [1, -1, -1], 0)
cldual = FreeEquilibriumConstraint([p], [1], 0)
add_equilibrium_constraint(m, ComplementarityEquilibriumConstraint(cl, cldual))

optimize!(m)
println("p = ", value(p), ", d = ", value(d),
        ", q1 = ", value(q1), ", q2 = ", value(q2))
```

Solving by hand, the equilibrium is `p = 40`, `d = 60`, `q1 = 20`, `q2 = 40`.

## API

### Constraints

Every constraint takes a vector of JuMP variables, a vector of coefficients and a constant. They represent an affine expression `coef' * vars + rhs`:

| Type | Meaning |
| --- | --- |
| `GreaterOrEqualThanEquilibriumConstraint(vars, coef, rhs)` | `coef' * vars + rhs ≥ 0` |
| `LowerOrEqualThanEquilibriumConstraint(vars, coef, rhs)` | `coef' * vars + rhs ≤ 0` |
| `EqualEquilibriumConstraint(vars, coef, rhs)` | equality (see [limitations](#known-limitations)) |
| `FreeEquilibriumConstraint(vars, coef, rhs)` | free expression, typically the price paired with an equality |
| `IntervalEquilibriumConstraint(vars, coef, rhs, LB, UB)` | `coef' * vars` within `[LB, UB]` |

### Complementarity pairs

```julia
ComplementarityEquilibriumConstraint(cstr1, cstr2)
```

Pairs two constraints: in any solution, one of them is binding. The big-M constant `M` defaults to `1e8`; it must exceed any value the expressions can reach, and very large values can hurt solver accuracy.

### Adding pairs to a model

```julia
add_equilibrium_constraint(m::JuMP.Model, c::ComplementarityEquilibriumConstraint)
```

Creates the binary variable and the big-M constraints of the pair in `m`.

### Printing the equilibrium model

`marketEquilibriumModel()` wraps a JuMP model (with `HiGHS.Optimizer`) together with the list of complementarity pairs, so the model can be printed in complementarity form. Adding a pair to the wrapper only records it; add it to the inner JuMP model `m.m` as well:

```julia
m = marketEquilibriumModel()
@variable(m.m, x >= 0)
# ...
add_equilibrium_constraint(m.m, pair)  # builds the MIP constraints
add_equilibrium_constraint(m, pair)    # records the pair for printing
optimize!(m.m)
print(m)  # one line per pair, e.g. "0 >= -x + 10 _|_ x >= 0"
```

## Repository contents

| File | Contents |
| --- | --- |
| `Project.toml`, `Manifest.toml` | Julia environment: dependencies and their pinned versions |
| `marketEquilibrium.jl` | Entry point; includes the two files below |
| `MCPtypes.jl` | Constraint types and their MIP (big-M) reformulation |
| `MCPstring.jl` | Printing of constraints and equilibrium models |
| `examples_pancho.jl` | Small market equilibrium examples |
| `examples_contract.jl` | Energy and capacity-contract market model, solved four ways: optimization (social welfare), this framework, Complementarity.jl and a nonlinear formulation |
| `teste_kkt.jl` | KKT formulations of operation, expansion and contract models with Ipopt |
| `modeloIterativo.jl` | Iterative (price-adjustment and bisection) equilibrium search with Ipopt |
| `fixedPoint.jl` | Fixed-point iteration on firms' best-response functions |

## Known limitations

- `EqualEquilibriumConstraint` builds `coef' * vars = rhs`, while printing shows `0 = coef' * vars + rhs`. Use `rhs = 0` (move constants into a variable term) until the sign is unified.
- `FreeEquilibriumConstraint` and `IntervalEquilibriumConstraint` ignore `rhs` in the MIP reformulation.
- `examples_contract.jl` and `examples_pancho.jl` write model files (`debug.nl`, `lp`) next to the scripts.
- Several nonlinear KKT models in `teste_kkt.jl` and `examples_contract.jl` end with Ipopt reporting local infeasibility; the formulations need review.
- `iterativo_co2` in `modeloIterativo.jl` refers to `qt` outside the loop where it is defined and fails when it reaches the stopping check.

## References

- J. Fortuny-Amat and B. McCarl, "A Representation and Economic Interpretation of a Two-Level Programming Problem", *Journal of the Operational Research Society*, 32(9), 1981.
- S. A. Gabriel, A. J. Conejo, J. D. Fuller, B. F. Hobbs and C. Ruiz, *Complementarity Modeling in Energy Markets*, Springer, 2013.
- W. E. Hart, J. D. Siirola, "Modeling Mathematical Programs with Equilibrium Constraints in Pyomo", Sandia National Laboratories report, 2015.
