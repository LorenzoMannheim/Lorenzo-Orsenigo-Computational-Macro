# Endogenous grid method for the three portfolio regimes.

hours(c, v, p) = min(1.0, (v / (p.phi * c^p.gamma))^(1 / p.nu))

function payoff_grid(z, v, transfer, p)
    ymin = minimum(v .+ transfer)
    ymin > 0 || error("Worst-state maximum disposable income must be positive")
    natural = -z.RL * ymin / (z.RL - 1)
    lo = natural + p.debt_buffer
    lo < 0 || error("Numerical debt buffer exceeds negative interval")
    neg = [lo * (1 + cospi(t)) / 2 for t in range(0, 1; length=p.nneg + 1)]
    pos = [p.qmax * t^2 for t in range(0, 1; length=p.npos + 1)]
    return vcat(neg[1:(end - 1)], pos)
end

# CES liquidity demands at unit marginal continuation value, evaluated in logs.
function ces(kd, km, p)
    kd > 0 && km > 0 || error("Nonpositive liquidity opportunity cost")
    e = p.epsilon
    wd, wm = 1 - p.omega, p.omega
    a = e * log(wd) + (1 - e) * log(kd)
    b = e * log(wm) + (1 - e) * log(km)
    lp = (max(a, b) + log1p(exp(-abs(a - b)))) / (1 - e)
    l = exp((log(p.chi) - lp) / p.eta)
    d = l * exp(e * (log(wd) + lp - log(kd)))
    m = l * exp(e * (log(wm) + lp - log(km)))
    all(isfinite, (d, m)) && d > 0 && m > 0 || error("Invalid CES demands")
    return d, m
end

# Liquidity demands in the borrowing and nonmonetary saving regimes.
function quotes(R, sD, sL, p)
    RD, RL, RM = R - sD, R + sL, p.RM
    dB, mB = ces(RL - RD, RL - RM, p)
    dF, mF = ces(R - RD, R - RM, p)
    return (; R, RD, RL, RM, dB, mB, dF, mF, qB=RD * dB + RM * mB, qF=RD * dF + RM * mF)
end

liquid_payoff(d, m, z) = z.RD * d + z.RM * m
resources(a, v, p) = a[1] + a[2] + a[3] + a[4] - a[5] - v * hours(a[1], v, p)

# Invert the household optimality conditions at a given future payoff and marginal continuation value.
# The five entries of a portfolio are consumption, deposits, money, bonds, loans.
function portfolio(qp, g, z, p)
    g > 0 && isfinite(g) || error("Invalid continuation value")
    scale = g^(-1 / p.eta)
    qb, qf = z.qB * scale, z.qF * scale
    if qp <= qb
        return ((z.RL * g)^(-1 / p.gamma), z.dB * scale, z.mB * scale, 0.0, (qb - qp) / z.RL)
    elseif qp >= qf
        return ((z.R * g)^(-1 / p.gamma), z.dF * scale, z.mF * scale, (qp - qf) / z.R, 0.0)
    end

    # Liquidity-only regime: solve for the auxiliary return by bisection on [R, RL].
    lo, hi = z.R, z.RL
    for _ in 1:40
        a = (lo + hi) / 2
        d, m = ces(a - z.RD, a - z.RM, p)
        if liquid_payoff(d, m, z) * scale > qp
            lo = a
        else
            hi = a
        end
    end
    a = (lo + hi) / 2
    d, m = ces(a - z.RD, a - z.RM, p)
    return ((a * g)^(-1 / p.gamma), d * scale, m * scale, 0.0, 0.0)
end

# Binding numerical payoff constraint: solve the budget using the adjusted marginal continuation value.
function constrained(qp, x, G, v, z, p, lower)
    lo = hi = log(G)
    res(t) = resources(portfolio(qp, exp(t), z, p), v, p) - x
    if lower
        for _ in 1:100
            res(hi) <= 0 && break
            hi += log(2)
        end
    else
        for _ in 1:100
            res(lo) >= 0 && break
            lo -= log(2)
        end
    end
    res(lo) >= -1e-10 && res(hi) <= 1e-10 || error("Endpoint root not bracketed")
    for _ in 1:52
        mid = (lo + hi) / 2
        if res(mid) > 0
            lo = mid
        else
            hi = mid
        end
    end
    return portfolio(qp, exp((lo + hi) / 2), z, p)
end

# Adjacent grid nodes and linear interpolation weight.
function bracket(grid, x)
    j = clamp(searchsortedlast(grid, x), 1, length(grid) - 1)
    t = clamp((x - grid[j]) / (grid[j + 1] - grid[j]), 0.0, 1.0)
    return j, t
end

# Recover consumption from the budget constraint using Newton with a bisection safeguard.
function budget_consumption(a, v, p, guess)
    hi = a + v
    hi > 0 && isfinite(hi) || error("No positive consumption feasible")
    ccap = (v / p.phi)^(1 / p.gamma)
    hi <= ccap && return hi
    lo = ccap
    c = clamp(guess, lo, hi)
    for _ in 1:50
        n = hours(c, v, p)
        r = c - v * n - a
        abs(r) <= 2e-13 * max(1.0, abs(a), v) && return c
        if r > 0
            hi = c
        else
            lo = c
        end
        step = c - r / (1 + v * n * p.gamma / (p.nu * c))
        c = lo < step < hi ? step : (lo + hi) / 2
    end
    abs(c - v * hours(c, v, p) - a) <= 1e-10 * max(1.0, abs(a), v) ||
        error("Labor-budget reconstruction failed")
    return c
end

# One EGM iteration on the consumption policy.
# Policy columns: c, d, m, f, b, qprime, n.
function egm_step!(pol, c, q, v, transfer, P, z, p)
    G = p.beta * (c .^ (-p.gamma) * P')
    nq, ns = size(c)
    xendo = Vector{Float64}(undef, nq)
    actions = Vector{NTuple{5,Float64}}(undef, nq)
    for s in 1:ns
        # Invert the first-order conditions on the grid for tomorrow's payoff.
        for k in 1:nq
            a = portfolio(q[k], G[k, s], z, p)
            actions[k] = a
            xendo[k] = resources(a, v[s], p)
        end
        all(isfinite, xendo) && all(>(0.0), diff(xendo)) ||
            error("Nonmonotone endogenous grid in shock state $s")

        # Interpolate onto the original payoff grid and enforce the budget and payoff identities.
        for i in 1:nq
            x = q[i] + transfer[s]
            if x < xendo[1]
                a = constrained(q[1], x, G[1, s], v[s], z, p, true)
                qp = q[1]
            elseif x > xendo[end]
                a = constrained(q[end], x, G[end, s], v[s], z, p, false)
                qp = q[end]
            else
                j, t = bracket(xendo, x)
                a = ntuple(k -> (1 - t) * actions[j][k] + t * actions[j + 1][k], 5)
                qp = (1 - t) * q[j] + t * q[j + 1]
            end
            d, m = a[2], a[3]
            net = qp - liquid_payoff(d, m, z)
            f, b = max(net, 0.0) / z.R, max(-net, 0.0) / z.RL
            cc = budget_consumption(x - d - m - f + b, v[s], p, a[1])
            pol[i, s, 1] = cc
            pol[i, s, 2] = d
            pol[i, s, 3] = m
            pol[i, s, 4] = f
            pol[i, s, 5] = b
            pol[i, s, 6] = qp
            pol[i, s, 7] = hours(cc, v[s], p)
        end
    end
    all(isfinite, pol) && minimum(view(pol, :, :, 1)) > 0 || error("Invalid policy")
    return nothing
end

# Initial consumption policy based on maintaining the inherited net financial payoff.
function initial_consumption(q, v, transfer, z, p)
    return [
        budget_consumption(transfer[s] + qi * (qi < 0 ? 1 - 1 / z.RL : max(1 - 1 / z.R, 0.01)), v[s], p, 1.0)
        for qi in q, s in eachindex(v)
    ]
end

function solve_household(R, w, tau, sD, sL, p)
    admissible(R, w, tau, sD, sL, p) || error("Prices outside the EGM domain")
    z = quotes(R, sD, sL, p)
    e, T, P = shocks(p)
    v, transfer = w .* e, tau .+ T
    q = payoff_grid(z, v, transfer, p)
    c = initial_consumption(q, v, transfer, z, p)
    pol = zeros(length(q), length(e), 7)
    err = Inf
    for _ in 1:p.max_hh
        egm_step!(pol, c, q, v, transfer, P, z, p)
        cn = view(pol, :, :, 1)
        err = maximum(abs.(log.(cn) .- log.(c)))
        c .= cn
        if err < p.hh_tol
            return (; q, pol, z, e, P, hh_error=err)
        end
    end
    return error("EGM did not converge: residual = $err")
end
