using Test
using LinearAlgebra
using Printf
using SparseArrays

const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "model.jl"))
include(joinpath(SRC, "household.jl"))
include(joinpath(SRC, "aggregation.jl"))
include(joinpath(SRC, "equilibrium.jl"))

@testset "Baseline equilibrium" begin
    p = Parameters()
    sol = stationary_equilibrium(p, initial_prices())
    @test isapprox(sol.a.R, 1.03077979; atol=2e-6, rtol=0)
end
