# =============================================================================
# Spacecraft collision-avoidance coordination game (finite, 11 x 11)
#
# Conventions (all 1-based, Julia):
#   r = spacecraft 1 action (row), s = spacecraft 2 action (column)
#   J[i][r,s]  individual cost J_i(a_i) (control + terminal), no risk
#   C[i][r,s]  nominal operator cost  ĉ_i(a) = J_i(a_i) + λ_i P_c(a)
#   x[r,s]     recommendation distribution μ(a)
# Costs are in raw units divided by `scale` (scale = 1 raw, 1e4 normalized);
# λ and σ are given in the same units as the scaled costs. P_c is never scaled.
# =============================================================================

using JSON
using JuMP
import Clarabel
using CorrelatedCoordination
using SpecialFunctions: erf
using Random

normcdf(x) = 0.5 * (1 + erf(x / sqrt(2)))

struct SpaceCase
    labels::Vector{String}
    kappa::Vector{Float64}
    Jown::Matrix{Float64}      # 2 x m, Jown[i, a_i]
    P::Matrix{Float64}         # m x m, rows sc1, cols sc2
    Pse::Matrix{Float64}
    risk_limit::Float64
    scale::Float64
end

function load_case(path; scale = 1.0)
    d = JSON.parsefile(path)
    m = length(d["labels"])
    Jown = [Float64(d["total_cost"][i][a]) for i in 1:2, a in 1:m] ./ scale
    P = [Float64(d["probability"][r][s]) for r in 1:m, s in 1:m]
    Pse = [Float64(d["replicate_se"][r][s]) for r in 1:m, s in 1:m]
    return SpaceCase(String.(d["labels"]), Float64.(d["kappa"]), Jown, P, Pse,
                     Float64(d["risk_limit"]), Float64(scale))
end

nactions(c::SpaceCase) = length(c.labels)

"Individual (risk-free) cost tables J[i][r,s]."
individual_tables(c::SpaceCase) =
    (let m = nactions(c); [[c.Jown[1, r] for r in 1:m, s in 1:m], [c.Jown[2, s] for r in 1:m, s in 1:m]] end)

"Nominal operator cost tables ĉ_i = J_i + λ_i P."
function operator_tables(c::SpaceCase, λ)
    J = individual_tables(c)
    return [J[1] .+ λ[1] .* c.P, J[2] .+ λ[2] .* c.P]
end

safe_mask(c::SpaceCase; limit = c.risk_limit) = c.P .<= limit
safe_support(c::SpaceCase; kw...) = [Tuple(I) for I in findall(safe_mask(c; kw...))]

# -----------------------------------------------------------------------------
# Baselines
# -----------------------------------------------------------------------------

"Centralized safe optimum: argmin_{safe a} J_1 + J_2 (lower bound for CE/CCCE)."
function centralized_safe(c::SpaceCase)
    J = individual_tables(c)
    Js = J[1] .+ J[2]
    Js[.!safe_mask(c)] .= Inf
    v, I = findmin(Js)
    return (profile = Tuple(I), cost = v)
end

"All pure NE of the full operator-cost game (no safety restriction)."
function pure_nash(c::SpaceCase, λ)
    C = operator_tables(c, λ)
    g = bimatrix_game(C[1], C[2])
    return pure_equilibria(g)
end

# -----------------------------------------------------------------------------
# Deterministic safe CE (via CorrelatedCoordination.jl)
#   z restricted to the safe support; deviations range over ALL actions;
#   objective = Σ μ(a) (J_1 + J_2)   (individual costs, not operator costs)
# -----------------------------------------------------------------------------
function individual_objective(c::SpaceCase, S)
    J = individual_tables(c)
    w = [J[1][a...] + J[2][a...] for a in S]
    return CustomObjective((model, cexpr, z) -> sum(w[k] * z[k] for k in eachindex(S)))
end

function solve_safe_ce(c::SpaceCase, λ; concept = CE())
    C = operator_tables(c, λ)
    g = bimatrix_game(C[1], C[2]; labels = [c.labels, c.labels])
    S = safe_support(c)
    sol = solve_ce(g, concept; support = S, objective = individual_objective(c, S))
    return (game = g, sol = sol, x = to_matrix(c, sol))
end

function to_matrix(c::SpaceCase, sol)
    m = nactions(c)
    x = zeros(m, m)
    isoptimal(sol) || return fill(NaN, m, m)
    for (a, p) in zip(sol.profiles, sol.probs)
        x[a...] += p
    end
    return x
end

# -----------------------------------------------------------------------------
# Exact Gaussian CCCE (implementation notes §6), SOCP
#
#   ε_i ~ N(0, diag(σ_i(a)^2)), independent over joint actions.
#   Player 1, recommended r, deviation t ≠ r:
#     mean  = Σ_s x[r,s] (ĉ1[r,s] − ĉ1[t,s])
#     std   = || ( σ1[r,s] x[r,s] , σ1[t,s] x[r,s] )_s ||_2
#     mean + z_α std ≤ 0,   z_α = Φ⁻¹(1 − α)
#   Player 2 symmetric over columns.
# σ[i] is an m x m matrix (or scalar, broadcast).
# -----------------------------------------------------------------------------
_σmat(σ::Real, m) = fill(Float64(σ), m, m)
_σmat(σ::AbstractMatrix, m) = Matrix{Float64}(σ)

"""
    solve_ccce_socp(c, λ, σ, α; safe_only = true)

Returns (status, x, objective, rows) where rows lists every incentive row with
its mean, std, and exact violation probability at the solution.
"""
function solve_ccce_socp(c::SpaceCase, λ, σ, α; safe_only = true, silent = true)
    m = nactions(c)
    C = operator_tables(c, λ)
    J = individual_tables(c)
    Σ = [_σmat(σ[1], m), _σmat(σ[2], m)]
    zα = [alpha_to_z(1 - α[i]) for i in 1:2]
    all(zα .>= 0) || throw(ArgumentError("need 0 < α ≤ 0.5"))

    model = Model(Clarabel.Optimizer)
    silent && set_silent(model)
    @variable(model, x[1:m, 1:m] >= 0)
    @constraint(model, sum(x) == 1)
    if safe_only
        for I in findall(.!safe_mask(c))
            fix(x[I], 0.0; force = true)
        end
    end

    for ra in 1:m, t in 1:m
        ra == t && continue
        # player 1: rows
        mean1 = @expression(model, sum(x[ra, s] * (C[1][ra, s] - C[1][t, s]) for s in 1:m))
        v1 = vcat([Σ[1][ra, s] * x[ra, s] for s in 1:m], [Σ[1][t, s] * x[ra, s] for s in 1:m])
        _cc!(model, mean1, v1, zα[1])
        # player 2: columns
        mean2 = @expression(model, sum(x[r, ra] * (C[2][r, ra] - C[2][r, t]) for r in 1:m))
        v2 = vcat([Σ[2][r, ra] * x[r, ra] for r in 1:m], [Σ[2][r, t] * x[r, ra] for r in 1:m])
        _cc!(model, mean2, v2, zα[2])
    end

    @objective(model, Min, sum((J[1][r, s] + J[2][r, s]) * x[r, s] for r in 1:m, s in 1:m))
    optimize!(model)
    st = termination_status(model)
    ok = st == MOI.OPTIMAL || (st == MOI.ALMOST_OPTIMAL && primal_status(model) == MOI.FEASIBLE_POINT)
    if !ok
        return (status = Symbol(st), x = fill(NaN, m, m), objective = NaN, rows = nothing)
    end
    xv = max.(value.(x), 0.0); xv ./= sum(xv)
    return (status = :optimal, x = xv, objective = sum((J[1] .+ J[2]) .* xv),
            rows = incentive_rows(c, λ, Σ, xv))
end

function _cc!(model, mean, v, zα)
    if zα == 0 || all(iszero, v)
        @constraint(model, mean <= 0)
    else
        @constraint(model, vcat(-mean / zα, v) in SecondOrderCone())
    end
end

"Relative tolerance for a residual Σ w·d: interior-point solutions satisfy binding rows only to ~1e-8 relative."
_tol(w, d) = 1e-6 * max(1.0, sum(abs.(w .* d)))

"""
    incentive_rows(c, λ, Σ, x) -> Vector{NamedTuple}

Every (i, rec, dev) row at distribution x: marginal p, mean residual
(≤ 0 means obedient in expectation), std, and exact Gaussian violation probability.
"""
function incentive_rows(c::SpaceCase, λ, Σ, x)
    m = nactions(c)
    C = operator_tables(c, λ)
    rows = NamedTuple{(:i, :rec, :dev, :p, :mean, :std, :pviol),Tuple{Int,Int,Int,Float64,Float64,Float64,Float64}}[]
    for i in 1:2, ra in 1:m, t in 1:m
        ra == t && continue
        if i == 1
            w = x[ra, :]; d = C[1][ra, :] .- C[1][t, :]
            sd = sqrt(sum((Σ[1][ra, :] .* w) .^ 2) + sum((Σ[1][t, :] .* w) .^ 2))
        else
            w = x[:, ra]; d = C[2][:, ra] .- C[2][:, t]
            sd = sqrt(sum((Σ[2][:, ra] .* w) .^ 2) + sum((Σ[2][:, t] .* w) .^ 2))
        end
        p = sum(w)
        μ = sum(w .* d)
        pv = sd > 0 ? normcdf(μ / sd) : (μ > _tol(w, d) ? 1.0 : 0.0)   # binding rows sit at solver tolerance
        push!(rows, (i = i, rec = ra, dev = t, p = p, mean = μ, std = sd, pviol = pv))
    end
    return rows
end

"""
    monte_carlo(rng, c, λ, Σ, x; ntrials, ptol)

One full cost table per player per trial (fixed across all that player's rows).
Returns per-row empirical violation rates for non-vacuous rows (p > ptol).
"""
function monte_carlo(rng, c::SpaceCase, λ, σ, x; ntrials = 20_000, ptol = 1e-8)
    m = nactions(c)
    C = operator_tables(c, λ)
    Σ = [_σmat(σ[1], m), _σmat(σ[2], m)]
    keys = [(i, ra, t) for i in 1:2 for ra in 1:m for t in 1:m
            if ra != t && (i == 1 ? sum(x[ra, :]) : sum(x[:, ra])) > ptol]
    hits = zeros(Int, length(keys))
    any_hits = zeros(Int, 2)
    for _ in 1:ntrials
        Ct = [C[1] .+ Σ[1] .* randn(rng, m, m), C[2] .+ Σ[2] .* randn(rng, m, m)]
        anyv = falses(2)
        for (k, (i, ra, t)) in enumerate(keys)
            w, d = i == 1 ? (x[ra, :], Ct[1][ra, :] .- Ct[1][t, :]) : (x[:, ra], Ct[2][:, ra] .- Ct[2][:, t])
            μ = sum(w .* d)
            if μ > _tol(w, d)     # same tolerance as incentive_rows
                hits[k] += 1; anyv[i] = true
            end
        end
        any_hits .+= anyv
    end
    return (keys = keys, rates = hits ./ ntrials, any_rate = any_hits ./ ntrials)
end

# -----------------------------------------------------------------------------
# Reporting helpers
# -----------------------------------------------------------------------------
function metrics(c::SpaceCase, x; ptol = 1e-8)
    J = individual_tables(c)
    supp = findall(x .> ptol)
    return (sum_cost = sum((J[1] .+ J[2]) .* x),
            cost1 = sum(J[1] .* x), cost2 = sum(J[2] .* x),
            mass = sum(x), minprob = minimum(x),
            unsafe_mass = sum(x[.!safe_mask(c)]),
            E_P = sum(c.P .* x),
            max_P_support = isempty(supp) ? NaN : maximum(c.P[supp]),
            support = [(c.labels[I[1]], c.labels[I[2]], x[I]) for I in supp])
end

# -----------------------------------------------------------------------------
# CCCE with a single scalar noise on the risk weight (unknown risk aversion)
#
#   c_i(a) = J_i(a_i) + (λ̂_i + ε_i) P(a),   ε_i ~ N(0, σλ_i²)  (one scalar per player)
#
# Residual of row (i, r → t) is affine in ε_i:
#   m_i(x; λ̂_i) + ε_i b(x),   b(x) = Σ_{a_-i} x(r, a_-i) [P(r, a_-i) − P(t, a_-i)]
# so P(obey) ≥ 1−α  ⇔  m + zσ|b| ≤ 0  ⇔  the deterministic CE row holds at BOTH
# λ_i = λ̂_i − zσλ_i and λ_i = λ̂_i + zσλ_i  (an LP). Because one ε_i is shared by
# all of player i's rows, every row then holds jointly for |ε_i| ≤ zσλ_i,
# i.e. with probability ≥ 1 − 2α (a joint, not only per-row, guarantee).
#
# Implemented with CorrelatedCoordination.solve_ce: the game at λ̂ + zσ gives the
# obedience rows; the rows at λ̂ − zσ are added through CustomObjective.
# -----------------------------------------------------------------------------
function solve_ccce_lambda(c::SpaceCase, λ̂, σλ, α)
    z = [alpha_to_z(1 - α[i]) for i in 1:2]
    λhi = λ̂ .+ z .* σλ
    λlo = λ̂ .- z .* σλ
    Chi = operator_tables(c, λhi)
    Clo = operator_tables(c, λlo)
    g = bimatrix_game(Chi[1], Chi[2]; labels = [c.labels, c.labels])
    glo = bimatrix_game(Clo[1], Clo[2])
    S = safe_support(c)
    J = individual_tables(c)
    w = [J[1][a...] + J[2][a...] for a in S]
    m = nactions(c)
    function obj(model, cexpr, zv)
        for i in 1:2, ra in 1:m
            ks = [k for k in eachindex(S) if S[k][i] == ra]
            isempty(ks) && continue
            for t in 1:m
                t == ra && continue
                @constraint(model, sum((cost(glo, i, Base.setindex(S[k], t, i)) - cost(glo, i, S[k])) * zv[k]
                                       for k in ks) >= 0)
            end
        end
        return sum(w[k] * zv[k] for k in eachindex(S))
    end
    sol = solve_ce(g, CE(); support = S, objective = CustomObjective(obj))
    x = to_matrix(c, sol)
    ok = isoptimal(sol) && check_equilibrium(g, sol) &&
         equilibrium_slack(glo, sol.profiles, sol.probs).slack >= -1e-7
    return (sol = sol, x = x, verified = ok, λlo = λlo, λhi = λhi)
end

"Monte Carlo for the scalar risk-weight model: one ε_i per player per trial."
function monte_carlo_lambda(rng, c::SpaceCase, λ̂, σλ, x; ntrials = 20_000, ptol = 1e-6)
    m = nactions(c)
    rowhits = Dict{Tuple{Int,Int,Int},Int}()
    any_hits = zeros(Int, 2)
    for _ in 1:ntrials
        λ = λ̂ .+ σλ .* randn(rng, 2)
        C = operator_tables(c, λ)
        anyv = falses(2)
        for i in 1:2, ra in 1:m
            wv = i == 1 ? x[ra, :] : x[:, ra]
            sum(wv) > ptol || continue
            for t in 1:m
                t == ra && continue
                d = i == 1 ? C[1][ra, :] .- C[1][t, :] : C[2][:, ra] .- C[2][:, t]
                if sum(wv .* d) > _tol(wv, d)
                    rowhits[(i, ra, t)] = get(rowhits, (i, ra, t), 0) + 1; anyv[i] = true
                end
            end
        end
        any_hits .+= anyv
    end
    return (max_row_rate = isempty(rowhits) ? 0.0 : maximum(values(rowhits)) / ntrials,
            any_rate = any_hits ./ ntrials)
end

# -----------------------------------------------------------------------------
# Agent-level play under ΔJ noise (CCCE paper, Eqs. 5–7; same rule as
# CorrelatedCoordination.simulate_play), but reporting the COORDINATOR's cost
# Σ_i J_i (individual, risk-free) and the realized collision risk.
#
#   a ~ μ;  each operator i draws η_i ~ N(0, σ_i²) and deviates to its best
#   alternative a_i' = argmin gain(a_i → a_i') iff η_i p_i(a_i) − gain > tol,
#   where gain is the expected deviation gain under μ and the nominal operator
#   costs ĉ_i = J_i + λ_i P. Decisions are simultaneous.
# -----------------------------------------------------------------------------
function best_deviation(c::SpaceCase, λ, x)
    m = nactions(c)
    C = operator_tables(c, λ)
    best = [fill((0, Inf, 0.0), m) for _ in 1:2]           # best[i][a_i] = (a_i', gain, p)
    for i in 1:2, ra in 1:m
        w = i == 1 ? x[ra, :] : x[:, ra]
        p = sum(w)
        p > 0 || continue
        for t in 1:m
            t == ra && continue
            d = i == 1 ? C[1][t, :] .- C[1][ra, :] : C[2][:, t] .- C[2][:, ra]
            gain = sum(w .* d)
            gain < best[i][ra][2] && (best[i][ra] = (t, gain, p))
        end
    end
    return best
end

function simulate_space(rng, c::SpaceCase, λ, σ, x; nsamples = 1000, tol = 1e-8)
    m = nactions(c)
    J = individual_tables(c)
    best = best_deviation(c, λ, x)
    cw = cumsum(vec(x)); cw ./= cw[end]
    JR = zeros(2); dev_any = 0; ndev = 0; unsafe = 0; Psum = 0.0
    for _ in 1:nsamples
        k = searchsortedfirst(cw, rand(rng)); k = min(k, m * m)
        r, s = Tuple(CartesianIndices((m, m))[k])
        a = [r, s]; areal = copy(a); nd = 0
        for i in 1:2
            t, gain, p = best[i][a[i]]
            t == 0 && continue
            if σ[i] * randn(rng) * p - gain > tol
                areal[i] = t; nd += 1
            end
        end
        JR[1] += J[1][areal...]; JR[2] += J[2][areal...]
        dev_any += nd > 0; ndev += nd
        Pr = c.P[areal...]; Psum += Pr; unsafe += Pr > c.risk_limit
    end
    JR ./= nsamples
    return (realized1 = JR[1], realized2 = JR[2], realized = sum(JR),
            deviation_rate = dev_any / nsamples, mean_deviators = ndev / nsamples,
            unsafe_rate = unsafe / nsamples, mean_P = Psum / nsamples)
end

"""
    expected_play(c, λ, σ, x; tol = 1e-8)

Exact expectation of `simulate_space` (no sampling noise): operator i, recommended
a_i, deviates to its best alternative with probability
q_i(a_i) = P(η_i p − gain > tol) = 1 − Φ((gain + tol) / (σ_i p)); players decide independently.
"""
function expected_play(c::SpaceCase, λ, σ, x; tol = 1e-8)
    m = nactions(c)
    J = individual_tables(c)
    best = best_deviation(c, λ, x)
    q = [zeros(m) for _ in 1:2]; dst = [collect(1:m) for _ in 1:2]
    for i in 1:2, a in 1:m
        t, gain, p = best[i][a]
        t == 0 && continue
        dst[i][a] = t
        q[i][a] = σ[i] > 0 ? 1 - normcdf((gain + tol) / (σ[i] * p)) : (gain < -tol ? 1.0 : 0.0)
    end
    JR = zeros(2); nodev = 0.0; unsafe = 0.0; EP = 0.0; ndev = 0.0
    for r in 1:m, s in 1:m
        x[r, s] > 0 || continue
        for (dr, pr) in ((false, 1 - q[1][r]), (true, q[1][r])), (ds, ps) in ((false, 1 - q[2][s]), (true, q[2][s]))
            w = x[r, s] * pr * ps
            w > 0 || continue
            rr = dr ? dst[1][r] : r; ss = ds ? dst[2][s] : s
            JR[1] += w * J[1][rr, ss]; JR[2] += w * J[2][rr, ss]
            EP += w * c.P[rr, ss]; unsafe += w * (c.P[rr, ss] > c.risk_limit)
            nodev += (!dr && !ds) * w; ndev += w * (dr + ds)
        end
    end
    return (realized1 = JR[1], realized2 = JR[2], realized = sum(JR), deviation_rate = 1 - nodev,
            mean_deviators = ndev, unsafe_rate = unsafe, mean_P = EP)
end
