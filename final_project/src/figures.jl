function rate_figure(rows, path)
    im = [100 * r.iM for r in rows]
    rstar = [100 * (r.R - 1) for r in rows]
    fig = plot(
        im,
        rstar;
        marker=:circle,
        linewidth=2,
        legend=false,
        xticks=im,
        xlabel="Nominal money remuneration (%)",
        ylabel="Steady-state real interest rate (%)",
        size=(600, 360),
    )
    savefig(fig, path)
    return nothing
end

function spread_figure(rows, path)
    im = [100 * r.iM for r in rows]
    fig = plot(
        im,
        [10000 * r.sD for r in rows];
        marker=:circle,
        linewidth=2,
        label="Deposit spread",
        xticks=im,
        xlabel="Nominal money remuneration (%)",
        ylabel="Spread (basis points)",
        size=(600, 360),
    )
    plot!(fig, im, [10000 * r.sL for r in rows]; marker=:square, linewidth=2, label="Lending spread")
    savefig(fig, path)
    return nothing
end

# Write LaTeX tabular fragments.
function tex_table(path, headers, rows; alignment="l" * repeat("r", length(headers) - 1))
    open(path, "w") do io
        println(io, "\\begin{tabular}{" * alignment * "}")
        println(io, "\\toprule")
        println(io, join(headers, " & "), " \\\\")
        println(io, "\\midrule")
        for row in rows
            println(io, join(row, " & "), " \\\\")
        end
        println(io, "\\bottomrule")
        return println(io, "\\end{tabular}")
    end
    return nothing
end

# Percentage changes are undefined when the baseline level is zero.
percentage_change(x, x0) = iszero(x0) ? "--" : @sprintf("%.2f", 100 * (x / x0 - 1))
policy_header(r) = @sprintf("%.0f", 100 * r.iM) * raw"\%"

function aggregate_table(rows, path)
    measures = (
        ("Deposits", :D),
        ("Public money", :M),
        ("Household bonds", :F),
        ("Bank loans", :B),
        ("Wholesale funding", :W),
        ("Bank bonds", :GB),
        ("Consumption", :C),
        ("Hours", :N),
        ("Effective labor", :L),
        ("Output", :Y),
        ("Bank profits", :PB),
    )
    headers = ["Aggregate", "Baseline", policy_header.(rows[2:end])...]
    data = map(measures) do (label, key)
        x0 = getproperty(first(rows), key)
        changes = [percentage_change(getproperty(r, key), x0) for r in rows[2:end]]
        return [label, @sprintf("%.4f", x0), changes...]
    end
    tex_table(path, headers, data)
    return nothing
end

function make_outputs(out, rows)
    rate_figure(rows, joinpath(out, "figures", "figure_interest_rate.pdf"))
    spread_figure(rows, joinpath(out, "figures", "figure_bank_spreads.pdf"))
    aggregate_table(rows, joinpath(out, "tables", "table_results.tex"))
    return nothing
end
