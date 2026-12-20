# Young's method: columns of T correspond to current states, rows to next states.
function transition_matrix(q, qp, P)
    n, ns = size(qp)
    rows, cols, vals = Int[], Int[], Float64[]
    for s in 1:ns, i in 1:n
        l, w = bracket(q, qp[i, s])
        source = i + (s - 1) * n
        for sp in 1:ns
            for (dest, v) in ((l + (sp - 1) * n, (1 - w) * P[s, sp]), (l + 1 + (sp - 1) * n, w * P[s, sp]))
                if v > 0
                    push!(rows, dest)
                    push!(cols, source)
                    push!(vals, v)
                end
            end
        end
    end
    T = sparse(rows, cols, vals, n * ns, n * ns)
    maximum(abs.(vec(sum(T; dims=1)) .- 1)) <= 1e-12 ||
        error("Young transition matrix is not column-stochastic")
    return T
end

function stationary_dist(h, p)
    qp = view(h.pol, :, :, 6)
    T = transition_matrix(h.q, qp, h.P)
    N = size(T, 1)
    m = fill(1 / N, N)
    next = similar(m)
    err = Inf
    for _ in 1:p.max_dist
        mul!(next, T, m)
        err = sum(abs(next[k] - m[k]) for k in eachindex(m))
        if err < p.dist_tol
            next ./= sum(next)
            residual = norm(T * next - next, 1)
            if residual < p.dist_tol
                minimum(next) >= 0 || error("Negative stationary mass")
                return reshape(next, size(qp)), residual
            end
        end
        m, next = next, m
    end
    return error("Young iteration did not converge: residual = $err")
end

# Aggregate household policies over the stationary distribution.
function economy(R, w, tau, sD, sL, p)
    h = solve_household(R, w, tau, sD, sL, p)
    mass, dist_error = stationary_dist(h, p)
    h = merge(h, (; mass, dist_error))
    C, D, M, F, B = (sum(mass .* view(h.pol, :, :, k)) for k in 1:5)
    n = view(h.pol, :, :, 7)
    N = sum(mass .* n)
    Ls = sum(mass .* n .* reshape(h.e, 1, :))
    Ld = (p.alpha * p.A / w)^(1 / (1 - p.alpha))
    Y = p.A * Ld^p.alpha
    PF = Y - w * Ld

    # Optimal bank balance-sheet composition.
    W, GB = max(B - D, 0.0), max(D - B, 0.0)
    cost = p.kappa * W^2 / 2
    PB = sD * D + sL * B - cost
    tau_target = PB + PF + (1 - p.RM) * M - (R - 1) * p.BG

    # Aggregate equilibrium residuals and goods-market clearing.
    market = D + F - B - p.BG
    fiscal = tau_target - tau
    labor = Ls - Ld
    goods = C + cost - Y
    return (;
        R, w, tau, sD, sL, h, C, D, M, F, B, W, GB, N, Ls, Y, PF, PB, cost, market, fiscal, labor, goods
    )
end
