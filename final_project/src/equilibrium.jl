# Transformed equilibrium variables on comparable numerical scales.
pack(R, w, t, d, l) = [(R - 1) / 0.01, log(w), t / 0.1, log(d), log(l)]

# Five-point central differences in log spreads, holding R, w, tau and RM fixed.
function bank_gradient(a, y, p)
    profit(y) = economy(a.R, a.w, a.tau, exp(y[1]), exp(y[2]), p).PB
    g = zeros(2)
    for k in 1:2
        dy = zeros(2)
        dy[k] = p.bank_h
        g[k] =
            (8 * (profit(y + dy) - profit(y - dy)) - (profit(y + 2 * dy) - profit(y - 2 * dy))) /
            (12 * p.bank_h)
    end
    return g
end

function residual(x, p)
    R, w, tau = 1 + 0.01 * x[1], exp(x[2]), 0.1 * x[3]
    y = x[4:5]
    sD, sL = exp.(y)
    a = economy(R, w, tau, sD, sL, p)
    g = bank_gradient(a, y, p)
    r = [a.market, a.fiscal, a.labor, 100 * g[1], 100 * g[2]]
    all(isfinite, r) || error("Nonfinite equilibrium residual")
    return (; a, r)
end

# Central-difference Jacobian of the five equilibrium equations.
function jacobian(x, p)
    J = zeros(5, 5)
    for k in 1:5
        dx = zeros(5)
        dx[k] = p.newton_h
        rp = residual(x + dx, p).r
        rm = residual(x - dx, p).r
        J[:, k] = (rp - rm) / (2 * p.newton_h)
    end
    return J
end

# Newton's method with backtracking on the Euclidean norm of the equilibrium residual.
function stationary_equilibrium(p, seed)
    x = pack(seed...)
    s = residual(x, p)
    for it in 0:p.max_newton
        err = norm(s.r, Inf)
        @printf("Newton %2d | residual = %.3e\n", it, err)
        err <= p.ge_tol && return s
        it == p.max_newton && break
        step = -(jacobian(x, p) \ s.r)
        accepted = false
        for back in 0:7
            xt = x + step * 2.0^(-back)
            st = try
                residual(xt, p)
            catch ex
                ex isa ErrorException ||
                    ex isa DomainError ||
                    ex isa OverflowError ||
                    ex isa SingularException ||
                    rethrow()
                nothing
            end
            if st !== nothing && (norm(st.r) < norm(s.r) || norm(st.r, Inf) <= p.ge_tol)
                x, s = xt, st
                accepted = true
                break
            end
        end
        accepted || error("Newton line search stalled at residual $(norm(s.r, Inf))")
    end
    return error("Newton did not converge: residual = $(norm(s.r, Inf))")
end

initial_prices() = (1.031, 2.50, 0.17, 0.032, 0.023)

# Initialize at the preceding equilibrium, adjusting the deposit spread for the change in R - RM.
function next_prices(a, p)
    sD = a.sD * (a.R - p.RM) / (a.R - a.h.z.RM)
    return (a.R, a.w, a.tau, sD, a.sL)
end

# Ex-post bank optimality: local profit comparisons at fixed R, w, tau and RM.
function bank_check(a, p)
    gain = 0.0
    evaluated, failed = 0, 0
    for h in (0.01, 0.05), dD in (-h, 0.0, h), dL in (-h, 0.0, h)
        iszero(dD) && iszero(dL) && continue
        sD = a.sD * exp(dD)
        sL = min(a.sL * exp(dL), p.RLmax - a.R)
        admissible(a.R, a.w, a.tau, sD, sL, p) || continue
        sD == a.sD && sL == a.sL && continue
        try
            candidate = economy(a.R, a.w, a.tau, sD, sL, p)
            isfinite(candidate.PB) || error("Nonfinite bank profit")
            gain = max(gain, candidate.PB - a.PB)
            evaluated += 1
        catch ex
            ex isa ErrorException ||
                ex isa DomainError ||
                ex isa OverflowError ||
                ex isa SingularException ||
                rethrow()
            failed += 1
        end
    end
    complete = failed == 0 && evaluated > 0
    status = if !complete
        "INCOMPLETE"
    elseif gain <= p.profit_tol
        "PASS"
    else
        "FAIL"
    end
    return (; gain=evaluated == 0 ? NaN : gain, status, evaluated, failed)
end
