# Helpers shared by the deterministic sweep scripts (included after src/spacegame.jl).

"""
    ne_summary(c, λ)

Pure NE of the operator-cost game (J_i + λ_i P, all 121 joint actions, no safety restriction).
Returns mean (uniform over PNE) / min / max coordinator cost E[J1+J2] over the PNE, with "!" appended when that PNE is unsafe.
"""
function ne_summary(c::SpaceCase, λ)
    J = individual_tables(c); Js = J[1] .+ J[2]
    ne = pure_nash(c, λ)
    if isempty(ne)
        return (count = "0", minstr = "none", maxstr = "none",
                row = (n_pne = 0, n_unsafe_pne = 0, ne_mean = NaN, ne_mean_J1 = NaN, ne_mean_J2 = NaN, ne_min = NaN, ne_min_unsafe = false,
                       ne_max = NaN, ne_max_unsafe = false, pne = ""))
    end
    costs = [Js[a...] for a in ne]
    unsafe = [c.P[a...] > c.risk_limit for a in ne]
    imin, imax = argmin(costs), argmax(costs)
    s(i) = string(round(costs[i]; digits = 1), unsafe[i] ? "!" : "")
    nu = count(unsafe)
    lab(a) = "($(c.labels[a[1]]), $(c.labels[a[2]]))" * (c.P[a...] > c.risk_limit ? "!" : "")
    return (count = nu > 0 ? "$(length(ne))($(nu)!)" : string(length(ne)), minstr = s(imin), maxstr = s(imax),
            row = (n_pne = length(ne), n_unsafe_pne = nu, ne_mean = sum(costs) / length(costs),
                   ne_mean_J1 = sum(J[1][a...] for a in ne) / length(ne),     # per-operator cost, uniform over PNE
                   ne_mean_J2 = sum(J[2][a...] for a in ne) / length(ne), ne_min = costs[imin], ne_min_unsafe = unsafe[imin],
                   ne_max = costs[imax], ne_max_unsafe = unsafe[imax], pne = join(lab.(ne), " ")))
end

"σ = 0 sanity check: following the CE recommendation must never be strictly worse (deviation rate 0 up to float round-off)."
function check_no_deviation(c::SpaceCase, λ, x)
    ev = expected_play(c, λ, [0.0, 0.0], x; tol = 1e-6)
    ev.deviation_rate <= 1e-12 || error("deviation rate $(ev.deviation_rate) > 0 at σ = 0: CE computation is wrong")
    return true
end
