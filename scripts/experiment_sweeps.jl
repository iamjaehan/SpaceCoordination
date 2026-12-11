# Run: julia --project=. scripts/experiment_sweeps.jl [--quick]   (from SpaceCoordination/)
#
# Naive-CE vs CCCE (α = 0.99) following the CCCE paper's protocol (Im et al., L-CSS 2026, Fig. 3):
#   σ_i ~ U(0, σ_max) per player and trial; noise on the deviation cost difference ΔJ;
#   agents respond to their noisy incentives (Eqs. 5–7); realized metrics are the exact
#   expectation over recommendations and noise (expected_play), validated against simulate_space.
# Sweep 1: collision sensitivity R = λ·P̄ (symmetric), σ_max fixed.
# Sweep 2: noise level σ_max, R fixed.
# Costs in raw units. Coordinator cost = Σ_i J_i (individual maneuver cost).

include(joinpath(@__DIR__, "..", "src", "spacegame.jl"))
using Printf

const QUICK = "--quick" in ARGS
const ALPHA = 0.99
const TRIALS = QUICK ? 10 : 100
const R_GRID = [200.0, 300.0, 500.0, 750.0, 1000.0, 1500.0, 2000.0, 3000.0, 5000.0]
const SIGMA_FIXED = 50.0
const SIGMA_GRID = [0.0, 10.0, 25.0, 50.0, 75.0, 100.0, 150.0, 200.0]
const R_FIXED = 1000.0
const OUT = joinpath(@__DIR__, "..", "results")

const c = load_case(joinpath(@__DIR__, "..", "data", "case9.json"))
const P̄ = c.risk_limit

function run_one(rng, sweep, R, σmax, trial)
    λ = [R, R] ./ P̄
    σ = σmax .* rand(rng, 2)
    rows = NamedTuple[]
    for (name, concept) in (("Naive-CE", CE()), ("CCCE", CCCE(alpha = ALPHA, sigma = σ)))
        ce = solve_safe_ce(c, λ; concept = concept)
        base = (sweep = sweep, R = R, sigma_max = σmax, trial = trial, sigma1 = σ[1], sigma2 = σ[2], method = name)
        if !isoptimal(ce.sol)
            push!(rows, merge(base, (solved = 0, nominal = NaN, nominal1 = NaN, nominal2 = NaN,
                  realized = NaN, realized1 = NaN, realized2 = NaN, deviation_rate = NaN,
                  unsafe_rate = NaN, mean_P = NaN, support = 0)))
            continue
        end
        check_equilibrium(ce.game, ce.sol) || error("solution failed verification: $base")
        mt = metrics(c, ce.x; ptol = 1e-6)
        ev = expected_play(c, λ, σ, ce.x)          # exact expectation of simulate_space
        push!(rows, merge(base, (solved = 1, nominal = mt.sum_cost, nominal1 = mt.cost1, nominal2 = mt.cost2,
              realized = ev.realized, realized1 = ev.realized1, realized2 = ev.realized2,
              deviation_rate = ev.deviation_rate, unsafe_rate = ev.unsafe_rate, mean_P = ev.mean_P,
              support = length(mt.support))))
    end
    return rows
end

function write_csv(path, rows)
    ks = keys(first(rows))
    open(path, "w") do io
        println(io, join(ks, ","))
        for r in rows
            println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x) for x in values(r)), ","))
        end
    end
    println("wrote ", path)
end

function main()
    rng = MersenneTwister(42)
    mkpath(OUT)
    rows = NamedTuple[]
    for R in R_GRID, t in 1:TRIALS
        append!(rows, run_one(rng, "R", R, SIGMA_FIXED, t))
    end
    for s in SIGMA_GRID, t in 1:TRIALS
        append!(rows, run_one(rng, "sigma", R_FIXED, s, t))
    end
    write_csv(joinpath(OUT, QUICK ? "sweeps_quick.csv" : "sweeps.csv"), rows)

    for (sw, grid, key) in (("R", R_GRID, :R), ("sigma", SIGMA_GRID, :sigma_max))
        println("\n== sweep $sw (α=$ALPHA) ==")
        @printf("%8s %-9s %7s %9s %9s %8s %8s %8s %8s\n", string(key), "method", "solved", "nominal", "realized", "gapNom", "gapReal", "devRate", "unsafe")
        for v in grid, name in ("Naive-CE", "CCCE")
            ok = [r for r in rows if r.sweep == sw && getfield(r, key) == v && r.method == name && r.solved == 1]
            mean(f) = isempty(ok) ? NaN : sum(f, ok) / length(ok)
            @printf("%8.0f %-9s %4d/%-3d %9.1f %9.1f %8.1f %8.1f %8.3f %8.3f\n", v, name, length(ok), TRIALS,
                    mean(r -> r.nominal), mean(r -> r.realized), mean(r -> abs(r.nominal1 - r.nominal2)),
                    mean(r -> abs(r.realized1 - r.realized2)), mean(r -> r.deviation_rate), mean(r -> r.unsafe_rate))
        end
    end
end

main()
