# Monetary control of r*

Computational Macro · University of Mannheim · HWS 2026  
Lorenzo Orsenigo

## Project

The project solves a stationary heterogeneous-household economy with public money,
bank deposits, bonds and bank credit. Banks choose deposit and lending spreads
and can finance loans with wholesale debt. Nominal money remuneration varies from
0% to 4% in one-percentage-point increments, holding inflation and other
parameters fixed. The solution uses the endogenous grid method (EGM), Young's
forward iteration and Newton's method. The annual parametrization is illustrative
rather than an empirical calibration.

## Run

The project uses Julia 1.12.x, standard libraries and Plots. From the project root:

```sh
julia --project=. run_all.jl
```

The script instantiates the project environment and computes all five stationary
equilibria from scratch. Exact package versions and the Julia version are
recorded in `Manifest.toml`. Use the recorded Julia version for reproduction.
Allow approximately two hours or more on a laptop; runtime depends on hardware
and convergence.

## Output

| File | Content |
| --- | --- |
| `output/figures/figure_interest_rate.pdf` | Steady-state real interest rate by money remuneration |
| `output/figures/figure_bank_spreads.pdf` | Deposit and lending spreads (basis points) |
| `output/tables/table_results.tex` | Baseline aggregate levels and percentage changes relative to the baseline |

All figures and tables are generated automatically. Tables are booktabs tabular
fragments; no LaTeX compilation is required. Percentage changes with a zero
baseline are undefined and displayed as `--`. The terminal reports Newton
convergence and all numerical accuracy and ex-post validation checks; these are
not exported. Failed ex-post checks produce warnings without discarding the
computed equilibrium.

## Code

- `src/model.jl`: model parameters and shock process.
- `src/household.jl`: endogenous grid method.
- `src/aggregation.jl`: Young's forward iteration and aggregation.
- `src/equilibrium.jl`: bank pricing conditions and Newton's method.
- `src/output.jl`: equilibrium results and numerical accuracy checks.
- `src/figures.jl`: PDF figures and LaTeX tables.

The computation is deterministic. The launch script sets `Random.seed!(2026)`.

Euler equation errors are evaluated across the entire grid wherever the
nonmonetary saving or borrowing Euler equation holds with equality and the
numerical payoff constraints are nonbinding. The maximum absolute error and the
unweighted mean log10 absolute error (floor 1e-16) are reported. This tests the
interior saving and borrowing equations, not the liquidity-only regime or binding
payoff constraints.

Other validation checks cover EGM, Young and GE residuals, goods-market clearing,
household budget and payoff identities, and stationary probability at the
numerical payoff boundaries. Bank profits are compared at the eight surrounding
log-spread points for each of the step sizes 0.01 and 0.05, holding other prices
and transfers fixed. The gross loan return ceiling of 1.10 restricts the numerical
search domain; it is not a theoretical bound. The bank check provides local
evidence, not proof of global profit maximization. An unsuccessful admissible
evaluation is reported as incomplete.

## Smoke test

```sh
julia --project=. test/runtests.jl
```

The test compares the baseline equilibrium gross real interest rate with the
reference value 1.03077979 (absolute tolerance 2e-6).

## AI use

OpenAI ChatGPT-6.2 assisted with Julia implementation, debugging,
repository organization, code documentation, writing and editing
of the report, LaTeX formatting, and general research assistance.