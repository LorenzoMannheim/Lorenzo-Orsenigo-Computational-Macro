# Consumption-equivalent Euler errors for interior borrowing or nonmonetary saving.
function euler_accuracy(h, p)
    q, pol, P = h.q, h.pol, h.P
    errors = Float64[]
    for s in axes(pol, 2), i in axes(pol, 1)
        qp = pol[i, s, 6]
        q[1] + 1e-8 < qp < q[end] - 1e-8 || continue
        Rj = if pol[i, s, 4] > 1e-8
            h.z.R
        elseif pol[i, s, 5] > 1e-8
            h.z.RL
        else
            continue
        end
        j, t = bracket(q, qp)
        expected_uc = 0.0
        for sp in axes(pol, 2)
            cp = (1 - t) * pol[j, sp, 1] + t * pol[j + 1, sp, 1]
            expected_uc += P[s, sp] * cp^(-p.gamma)
        end
        implied_c = (p.beta * Rj * expected_uc)^(-1 / p.gamma)
        push!(errors, abs(1 - implied_c / pol[i, s, 1]))
    end
    isempty(errors) && return (NaN, NaN)
    return maximum(errors), sum(log10(max(e, 1e-16)) for e in errors) / length(errors)
end

# Maximum absolute budget and payoff identity residuals across all grid states.
function identity_errors(a, p)
    h = a.h
    _, T, _ = shocks(p)
    budget, payoff = 0.0, 0.0
    for s in axes(h.pol, 2), i in axes(h.pol, 1)
        c, d, m, f, b, qp, n = h.pol[i, s, :]
        budget = max(budget, abs(c + d + m + f - b - (h.q[i] + a.w * h.e[s] * n + a.tau + T[s])))
        payoff = max(payoff, abs(qp - (h.z.RD * d + h.z.RM * m + h.z.R * f - h.z.RL * b)))
    end
    return budget, payoff
end

function boundary_mass(h)
    qp = view(h.pol, :, :, 6)
    lo = sum(h.mass .* (qp .<= h.q[1] + 1e-8))
    hi = sum(h.mass .* (qp .>= h.q[end] - 1e-8))
    return lo, hi
end

function result_row(p, sol)
    a = sol.a
    return (;
        iM=p.iM,
        R=a.R,
        sD=a.sD,
        sL=a.sL,
        D=a.D,
        M=a.M,
        F=a.F,
        B=a.B,
        W=a.W,
        GB=a.GB,
        C=a.C,
        N=a.N,
        L=a.Ls,
        Y=a.Y,
        PB=a.PB,
    )
end

function diagnostics(p, sol, seconds)
    started = time()
    a = sol.a
    euler_max, euler_log = euler_accuracy(a.h, p)
    budget, payoff = identity_errors(a, p)
    lo, hi = boundary_mass(a.h)
    bank = bank_check(a, p)
    checks = (
        ("EGM residual", a.h.hh_error, p.hh_tol),
        ("Young residual", a.h.dist_error, p.dist_tol),
        ("GE residual", norm(sol.r, Inf), p.ge_tol),
        ("Goods residual", abs(a.goods), p.goods_tol),
        ("Budget error", budget, p.budget_tol),
        ("Payoff error", payoff, p.payoff_tol),
        ("Lower boundary mass", lo, p.boundary_tol),
        ("Upper boundary mass", hi, p.boundary_tol),
    )
    verification = time() - started
    passed = all(c[2] <= c[3] for c in checks) && bank.status == "PASS"
    println("\nNUMERICAL VALIDATION")
    for (label, value, tol) in checks
        ok = value <= tol
        @printf("%-22s %.3e   %s\n", label, value, ok ? "PASS" : "FAIL")
        if !ok
            @warn "$label exceeds tolerance" value tol
        end
    end
    @printf("%-22s %.3e\n", "Max Euler error", euler_max)
    @printf("%-22s %.3f\n", "Mean log Euler error", euler_log)
    @printf("%-22s %.3e   %s\n", "Local profit gain", bank.gain, bank.status)
    if bank.status != "PASS"
        @warn "Local bank profit check $(bank.status)" evaluated=bank.evaluated failed=bank.failed gain=bank.gain
    end
    @printf("Equilibrium time:  %.1f s\n", seconds)
    @printf("Verification time: %.1f s\n", verification)
    @printf("Total time:        %.1f s\n", seconds + verification)
    println("Validation: ", passed ? "PASS" : "FAIL")
    return nothing
end
