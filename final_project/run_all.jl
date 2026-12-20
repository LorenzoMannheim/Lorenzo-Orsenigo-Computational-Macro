using Pkg: Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using LinearAlgebra
using Printf
using Random
using SparseArrays
using Plots

Random.seed!(2026)

include("src/model.jl")
include("src/household.jl")
include("src/aggregation.jl")
include("src/equilibrium.jl")
include("src/output.jl")
include("src/figures.jl")

function main()
    rows = NamedTuple[]
    policies = (0.0, 0.01, 0.02, 0.03, 0.04)
    seed = initial_prices()
    out = joinpath(@__DIR__, "output")
    mkpath(joinpath(out, "figures"))
    mkpath(joinpath(out, "tables"))
    for (k, im) in enumerate(policies)
        p = Parameters(; iM=im)
        @printf("\nECONOMY %d/%d | iM = %.0f%% | RM = %.6f\n\n", k, length(policies), 100 * im, p.RM)
        started = time()
        sol = stationary_equilibrium(p, seed)
        seconds = time() - started
        a = sol.a
        println("\nEquilibrium converged")
        @printf("R = %.6f | r* = %.4f%%\n", a.R, 100 * (a.R - 1))
        @printf("sD = %.6f | sL = %.6f\n", a.sD, a.sL)
        @printf("W = %.6f | GB = %.6f\n", a.W, a.GB)
        push!(rows, result_row(p, sol))
        diagnostics(p, sol, seconds)
        if k < length(policies)
            seed = next_prices(a, Parameters(; iM=policies[k + 1]))
        end
    end
    return make_outputs(out, rows)
end

main()
