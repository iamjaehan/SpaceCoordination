# Run: julia --project=. scripts/ce_sweep_R_asym_Pbar.jl   (from SpaceCoordination/)
# Experiment 2 repeated for several safety limits P̄ (σ = 0, costs known exactly).
# Operator preferences are held fixed: R_i = λ_i · 1e-6 (the reference limit), so only the
# mediator's safety restriction changes with P̄. NE do not depend on P̄; only their safe/unsafe label does.

include(joinpath(@__DIR__, "..", "src", "spacegame.jl"))
using Printf
include(joinpath(@__DIR__, "ne_helpers.jl"))

const base = load_case(joinpath(@__DIR__, "..", "data", "case9.json"))
const PREF = 1e-6                                  # reference limit defining R = λ·PREF
const PBARS = [1e-7, 1e-6, 1e-5]
const GRID = [100, 180, 300, 500, 750, 1000, 2000, 5000, 10000]

with_limit(c, Pbar) = SpaceCase(c.labels, c.kappa, c.Jown, c.P, c.Pse, Pbar, c.scale)

rows = NamedTuple[]
for Pbar in PBARS
    c = with_limit(base, Pbar)
    nsafe = count(safe_mask(c))
    nfeas = 0
    for R1 in GRID, R2 in GRID
        λ = [R1, R2] ./ PREF
        ne = ne_summary(c, λ)
        ce = solve_safe_ce(c, λ)
        ok = isoptimal(ce.sol) && check_equilibrium(ce.game, ce.sol)
        ok && check_no_deviation(c, λ, ce.x)
        nfeas += ok
        m = ok ? metrics(c, ce.x; ptol = 1e-6) : nothing
        dist = ok ? join(["($a, $b)=$(round(p; digits=3))" for (a, b, p) in m.support], " ") : ""
        push!(rows, merge(ne.row, (Pbar = Pbar, R1 = R1, R2 = R2, status = ok ? "optimal" : string(ce.sol.status),
                     safe_ce = ok ? m.sum_cost : NaN, J1 = ok ? m.cost1 : NaN, J2 = ok ? m.cost2 : NaN,
                     support = ok ? length(m.support) : 0, distribution = dist)))
    end
    cen = centralized_safe(c)
    println("P̄ = $Pbar: safe joint actions $nsafe/121, CE feasible $nfeas/$(length(GRID)^2) cells, ",
            "centralized safe optimum $(round(cen.cost; digits=1)) at ($(c.labels[cen.profile[1]]), $(c.labels[cen.profile[2]]))")
end

open(joinpath(@__DIR__, "..", "results", "ce_sweep_R_asym_Pbar.csv"), "w") do io
    ks = keys(first(rows)); println(io, join(ks, ","))
    for r in rows
        println(io, join((v isa AbstractString ? "\"$v\"" : v isa AbstractFloat ? @sprintf("%.10g", v) : string(v)
                          for v in values(r)), ","))
    end
end
println("wrote results/ce_sweep_R_asym_Pbar.csv")
