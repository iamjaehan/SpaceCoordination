# Run: julia --project=. scripts/check_coordination.jl   (from SpaceCoordination/)
# Sanity check of the coordination layer (implementation notes §7, milestones 1, 3-5).
# Risk weights are given as R = λ · P̄ (risk cost at the safety limit), raw cost units.

include(joinpath(@__DIR__, "..", "src", "spacegame.jl"))

const c = load_case(joinpath(@__DIR__, "..", "data", "case9.json"))   # raw units (scale = 1)
const P̄ = c.risk_limit
const PT = 1e-6            # support tolerance for reporting / live incentive rows
L = c.labels
fmt(m) = [(a, b, round(p; digits = 3)) for (a, b, p) in m.support]
J = individual_tables(c); Js = J[1] .+ J[2]

println("== data ==")
println("labels       : ", L)
println("safe joint   : ", count(safe_mask(c)), " / ", length(c.P), "  (safe ⇔ sc1 index ≥ sc2 index)")
println("cells within 2·SE of P̄: ", count(abs.(c.P .- P̄) .< 2 .* c.Pse))
cs = centralized_safe(c)
println("centralized safe optimum: ", (L[cs.profile[1]], L[cs.profile[2]]), "  sum = ", round(cs.cost; digits = 1))

println("\n== symmetric risk weight R: PNE vs safe CE ==")
for R in [0, 10, 100, 200, 300, 1000, 3000]
    λ = [R / P̄, R / P̄]
    ne = pure_nash(c, λ)
    best_safe_ne = minimum((Js[a...] for a in ne if c.P[a...] <= P̄); init = Inf)
    ce = solve_safe_ce(c, λ)
    print("R=$(lpad(R,5)): #PNE=$(length(ne)) (safe $(count(a -> c.P[a...] <= P̄, ne))), best safe PNE sum=$(round(best_safe_ne; digits=1)); safe CE: ")
    if isoptimal(ce.sol)
        m = metrics(c, ce.x; ptol = PT)
        println("sum=$(round(m.sum_cost; digits=1)) verified=$(check_equilibrium(ce.game, ce.sol)) supp=$(fmt(m))")
    else
        println(ce.sol.status)
    end
end

# feasibility threshold of the safe CE in R
let lo = 100.0, hi = 200.0
    for _ in 1:40
        mid = (lo + hi) / 2
        isoptimal(solve_safe_ce(c, [mid / P̄, mid / P̄]).sol) ? (hi = mid) : (lo = mid)
    end
    println("safe-CE feasibility threshold: R* ≈ $(round(hi; digits=1))  (λ* ≈ $(round(hi / P̄; sigdigits=4)))")
end

println("\n== heterogeneous risk weights (R1, R2) ==")
for (R1, R2) in [(300, 100), (1000, 30), (3000, 100)]
    ce = solve_safe_ce(c, [R1 / P̄, R2 / P̄])
    if isoptimal(ce.sol)
        m = metrics(c, ce.x; ptol = PT)
        println("R=($R1,$R2): sum=$(round(m.sum_cost; digits=1)) c1=$(round(m.cost1; digits=1)) c2=$(round(m.cost2; digits=1)) supp=$(fmt(m))")
    else
        println("R=($R1,$R2): ", ce.sol.status)
    end
end

println("\n== Gaussian CCCE (exact SOCP) vs package LP surrogate ==")
for R in [300.0, 1000.0, 3000.0], σ in [0.0, 30.0, 100.0], α in [0.05, 0.2]
    λ = [R / P̄, R / P̄]
    r = solve_ccce_socp(c, λ, [σ, σ], [α, α])
    tag = "R=$R σ=$σ α=$α"
    if r.status !== :optimal
        println(tag, ": ", r.status); continue
    end
    m = metrics(c, r.x; ptol = PT)
    live = filter(q -> q.p > PT, r.rows)
    mc = monte_carlo(MersenneTwister(1), c, λ, [σ, σ], r.x; ntrials = 20_000, ptol = PT)
    lp = solve_safe_ce(c, λ; concept = σ > 0 ? CCCE(alpha = 1 - α, sigma = sqrt(2) * σ) : CE())
    lps = isoptimal(lp.sol) ? round(metrics(c, lp.x).sum_cost; digits = 1) : lp.sol.status
    println(tag, ": sum=$(round(m.sum_cost; digits=1)) unsafe=$(round(m.unsafe_mass; sigdigits=2)) ",
            "maxPviol=$(round(maximum(q.pviol for q in live); digits=4)) MCmax=$(round(maximum(mc.rates); digits=4)) ",
            "MC P(any|i)=$(mc.any_rate) LP=$lps supp=$(fmt(m))")
end
