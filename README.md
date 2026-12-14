# EquilibriumFramework
Framework for building complementarity problems(MCP) as MIP problems in Julia language and solving with JuMP.

## Requisitos

- Julia 1.10 ou superior (testado com 1.13.5)
- Dependências declaradas em `Project.toml` (versões exatas em `Manifest.toml`):
  JuMP, HiGHS (LP/MIP), Ipopt (NLP), Complementarity e Plots

## Instalação

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Uso

Rode os scripts sempre com o ambiente do projeto ativo:

```bash
julia --project=. examples_pancho.jl
julia --project=. examples_contract.jl
julia --project=. modeloIterativo.jl
julia --project=. fixedPoint.jl
```

O framework (`marketEquilibrium.jl`) usa o HiGHS como solver MIP no lugar do Cbc.
