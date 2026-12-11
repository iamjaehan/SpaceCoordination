# Run: julia --project=. scripts/ce_sweep_R.jl   (from SpaceCoordination/)
# Deterministic setting (σ = 0, costs known exactly): sweep the collision sensitivity
# R = λ·P̄ (symmetric) and compare the safe CE with the pure Nash equilibria (PNE) of the
# operator-cost game (no coordinator, no safety restriction). Coordinator cost = E[J_1 + J_2]. Raw units.
# NE: min and max coordinator cost over all PNE; "!" marks an unsafe PNE (P_c > P̄).

include(joinpath(@__DIR__, "..", "src", "spacegame.jl"))
using Printf

const c = load_case(joinpath(@__DIR__, "..", "data", "case9.json"))
const P̄ = c.risk_limit
const R_GRID = [0, 50, 100, 150, 175, 179, 180, 200, 250, 300, 400, 500, 600, 750,
                1000, 1500, 2000, 3000, 5000, 10000]

include(joinpath(@__DIR__, "ne_helpers.jl"))

rows = NamedTuple[]
@printf("%6s | %5s %11s %11s | %9s %8s %8s %6s | %s\n", "R", "#PNE", "NE min", "NE max", "safe CE", "E[J1]", "E[J2]", "|supp|", "distribution")
for R in R_GRID
    ne = ne_summary(c, [R, R] ./ P̄)
    ce = solve_safe_ce(c, [R, R] ./ P̄)
    ok = isoptimal(ce.sol) && check_equilibrium(ce.game, ce.sol)
    ok && check_no_deviation(c, [R, R] ./ P̄, ce.x)
    if ok
        m = metrics(c, ce.x; ptol = 1e-6)
        dist = join(["($a, $b)=$(round(p; digits=3))" for (a, b, p) in m.support], " ")
        @printf("%6d | %5s %11s %11s | %9.1f %8.1f %8.1f %6d | %s\n", R, ne.count, ne.minstr, ne.maxstr,
                m.sum_cost, m.cost1, m.cost2, length(m.support), dist)
        push!(rows, merge(ne.row, (R = R, status = "optimal", safe_ce = m.sum_cost, J1 = m.cost1, J2 = m.cost2,
                     support = length(m.support), distribution = dist)))
    else
        @printf("%6d | %5s %11s %11s | %9s\n", R, ne.count, ne.minstr, ne.maxstr, string(ce.sol.status))
        push!(rows, merge(ne.row, (R = R, status = string(ce.sol.status), safe_ce = NaN, J1 = NaN, J2 = NaN,
                     support = 0, distribution = "")))
    end
end

open(joinpath(@__DIR__, "..", "results", "ce_sweep_R.csv"), "w") do io
    ks = keys(first(rows)); println(io, join(ks, ","))
    for r in rows
        println(io, join((v isa AbstractString ? "\"$v\"" : v isa AbstractFloat ? @sprintf("%.10g", v) : string(v)
                          for v in values(r)), ","))
    end
end
println("wrote results/ce_sweep_R.csv")
