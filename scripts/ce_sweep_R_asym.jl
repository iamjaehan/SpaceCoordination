# Run: julia --project=. scripts/ce_sweep_R_asym.jl   (from SpaceCoordination/)
# Deterministic setting (σ = 0, costs known exactly): safe CE over a grid of
# asymmetric collision sensitivities (R1, R2), R_i = λ_i·P̄, compared with the pure Nash
# equilibria (PNE) of the operator-cost game. Coordinator cost = E[J_1 + J_2]. Raw units.
# NE: min and max coordinator cost over all PNE; "!" marks an unsafe PNE (P_c > P̄).

include(joinpath(@__DIR__, "..", "src", "spacegame.jl"))
using Printf

const c = load_case(joinpath(@__DIR__, "..", "data", "case9.json"))
const P̄ = c.risk_limit
const GRID = [100, 180, 300, 500, 750, 1000, 2000, 5000, 10000]

include(joinpath(@__DIR__, "ne_helpers.jl"))

rows = NamedTuple[]
res = Dict{Tuple{Int,Int},Any}()
nes = Dict{Tuple{Int,Int},Any}()
for R1 in GRID, R2 in GRID
    ne = ne_summary(c, [R1, R2] ./ P̄)
    nes[(R1, R2)] = ne
    ce = solve_safe_ce(c, [R1, R2] ./ P̄)
    ok = isoptimal(ce.sol) && check_equilibrium(ce.game, ce.sol)
    ok && check_no_deviation(c, [R1, R2] ./ P̄, ce.x)
    m = ok ? metrics(c, ce.x; ptol = 1e-6) : nothing
    res[(R1, R2)] = m
    dist = ok ? join(["($a, $b)=$(round(p; digits=3))" for (a, b, p) in m.support], " ") : ""
    push!(rows, merge(ne.row, (R1 = R1, R2 = R2, status = ok ? "optimal" : string(ce.sol.status),
                 safe_ce = ok ? m.sum_cost : NaN, J1 = ok ? m.cost1 : NaN, J2 = ok ? m.cost2 : NaN,
                 support = ok ? length(m.support) : 0, distribution = dist)))
end

function table(title, f)
    println("\n", title, "   (rows: R1 = SC1, columns: R2 = SC2; '-' = infeasible)")
    @printf("%7s", "R1\\R2"); foreach(R2 -> @printf("%8d", R2), GRID); println()
    for R1 in GRID
        @printf("%7d", R1)
        for R2 in GRID
            m = res[(R1, R2)]
            m === nothing ? @printf("%8s", "-") : @printf("%8.1f", f(m))
        end
        println()
    end
end
function netable(title, key)
    println("\n", title, "   (rows: R1 = SC1, columns: R2 = SC2; '!' = unsafe PNE, 'none' = no PNE)")
    @printf("%7s", "R1\\R2"); foreach(R2 -> @printf("%9d", R2), GRID); println()
    for R1 in GRID
        @printf("%7d", R1)
        foreach(R2 -> @printf("%9s", getfield(nes[(R1, R2)], key)), GRID)
        println()
    end
end
netable("NE min coordinator cost", :minstr)
netable("NE max coordinator cost", :maxstr)
table("safe CE coordinator cost E[J1+J2]", m -> m.sum_cost)
table("E[J1] (SC1 cost)", m -> m.cost1)
table("E[J2] (SC2 cost)", m -> m.cost2)

open(joinpath(@__DIR__, "..", "results", "ce_sweep_R_asym.csv"), "w") do io
    ks = keys(first(rows)); println(io, join(ks, ","))
    for r in rows
        println(io, join((v isa AbstractString ? "\"$v\"" : v isa AbstractFloat ? @sprintf("%.10g", v) : string(v)
                          for v in values(r)), ","))
    end
end
println("\nwrote results/ce_sweep_R_asym.csv")
