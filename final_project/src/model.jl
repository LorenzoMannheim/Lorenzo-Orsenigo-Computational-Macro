# Annual economic parameters and numerical settings.
Base.@kwdef struct Parameters
    beta::Float64 = 0.955
    gamma::Float64 = 4.0
    eta::Float64 = 2.0
    epsilon::Float64 = 5.0
    omega::Float64 = 0.51
    chi::Float64 = 0.007
    kappa::Float64 = 0.02
    alpha::Float64 = 0.85
    A::Float64 = 2.5
    phi::Float64 = 220.0
    nu::Float64 = 4.0
    BG::Float64 = 0.8
    rho::Float64 = 0.85
    income_e::NTuple{4,Float64} = (0.60, 0.85, 1.10, 1.45)
    income_pi::NTuple{4,Float64} = (0.25, 0.25, 0.25, 0.25)
    pH::Float64 = 0.5
    H::Float64 = 0.15
    inflation::Float64 = 1.04
    iM::Float64 = 0.0
    RM::Float64 = (1 + iM) / inflation

    nneg::Int = 540
    npos::Int = 960
    qmax::Float64 = 60.0
    debt_buffer::Float64 = 0.002
    hh_tol::Float64 = 1e-10
    dist_tol::Float64 = 2e-13
    ge_tol::Float64 = 1e-6
    bank_h::Float64 = 0.005
    newton_h::Float64 = 0.005
    RLmax::Float64 = 1.10
    goods_tol::Float64 = 1e-6
    budget_tol::Float64 = 1e-10
    payoff_tol::Float64 = 1e-10
    boundary_tol::Float64 = 1e-6
    profit_tol::Float64 = 1e-8
    max_hh::Int = 6000
    max_dist::Int = 30000
    max_newton::Int = 30
end

# Joint Markov process: persistent labor efficiency and i.i.d. expenditure shocks.
function shocks(p)
    levels = collect(p.income_e)
    pi = collect(p.income_pi)
    Py = p.rho * Matrix{Float64}(I, 4, 4) + (1 - p.rho) * ones(4) * pi'
    e = repeat(levels; inner=2)
    T = repeat([p.pH * p.H, -(1 - p.pH) * p.H], length(levels))
    P = kron(Py, ones(2) * [1 - p.pH, p.pH]')
    return e, T, P
end

# Admissibility restrictions for the numerical search.
function admissible(R, w, tau, sD, sL, p)
    RD, RL = R - sD, R + sL
    return all(isfinite, (R, w, tau, sD, sL)) &&
           w > 0 &&
           0 < p.RM < R < 1 / p.beta &&
           0 < RD < R < RL &&
           1 < RL <= p.RLmax &&
           w * minimum(p.income_e) + tau - (1 - p.pH) * p.H > 0
end
