"""
    TransportChecks

Scalar-chart (saddle-node F = p + θ₁u + θ₂u³) machinery for the bounded
fixed-quadrature vs moving-mesh gradient-transport discrimination experiment.

Design, post-reference amendment and reviewed gates:
results/01-equilibria/gradient-transport/README.md.

Conventions
-----------
* `θ` is a 2-vector; the equilibrium curve is z(u,θ) = (u, -θ₁u - θ₂u³).
* The per-point released measure (Objectives.jl) on this chart reduces to
  m(z,θ) = w_erf(z.p)·2|B|/(2|B|+|sinh(2D)|),  D = θ₁+3θ₂u²,  B = dλ/ds =
  6θ₂u/ν,  ν = √(1+D²); validated pointwise against the package to ≤2.2e-16
  by audit v2 (results/01-equilibria/gradient-audit-v2/reference.toml).
* Weight rules are labeled explicitly. Baseline meshes keep the released
  predictor-step arclength weights ds_i = norm(τ)·|state.ds| (Structures.jl
  49-51) verbatim; `recomputed-nu-ratio` is OUR transport rule, not a
  package rule (the package never transports nodes).
* All object functions are generic in the number type so ForwardDiff duals
  flow through them (AD is obtained via `BifurcationInference`'s own
  ForwardDiff bindings: BI.gradient / BI.derivative / BI.jacobian).

Scalar-chart identity (owner-provided, asserted numerically by gate G5):
with b = u^(2k-1), material (fixed-u) velocity U = (0,-b), min-norm (normal)
deformation V = -b(D,1)/(1+D²), U − V = a·τ, a = bD/ν, τ = (1,−D)/ν, and
material_k − normal_k = d_s(m·a) pointwise.
"""
module TransportChecks

import BifurcationInference as BI  # direct project dep; re-exports ForwardDiff bindings
using ..EquilibriaProbes          # include contract: transport_checks.jl /
# transport_tests.jl must include src/EquilibriaProbes.jl BEFORE
# src/TransportChecks.jl (same pattern as gradient_checks.jl).
using LinearAlgebra
using SpecialFunctions: erf

export p_curve, D_curve, nu_curve, B_slope, phi_sinh, window_full, m_point,
    m_point_z, tangent_vec, a_drift, V_field, fold_us,
    simpson_nodes_weights, A_erf, S_frozen, S_recomp, mesh_from_branch,
    fd_central, fd_forward, fd_backward, fd_table, roundoff_proxy,
    continuum_edges, continuum_M, leibniz_boundary, kink_straddle_flags,
    node_decomp, released_normal, boundary_flux, drift_sum, min_lambda_records,
    fd_budget, plateau_ok, theta_shift, label_for, gate_ok_effective,
    onesided_suspect_effective, reviewed_status, ranking_counterexample

# ------------------------------------------------------------- scalar chart --
p_curve(u, θ) = -θ[1]*u - θ[2]*u^3
D_curve(u, θ) = θ[1] + 3θ[2]*u^2
nu_curve(u, θ) = sqrt(1 + D_curve(u, θ)^2)
# dλ/ds along the unit tangent (sign is irrelevant inside the abs of the
# released measure; B=0 only at u=0 in this chart, where both forms give 0).
B_slope(u, θ) = 6θ[2]*u / nu_curve(u, θ)
phi_sinh(u, θ) = 2abs(B_slope(u, θ)) / (2abs(B_slope(u, θ)) + abs(sinh(2*D_curve(u, θ))))

"Released erf window (Objectives.jl window_function, β=10, exact erf)."
function window_full(p, pmin, pmax)
    return (1 + erf((10*(p - pmin) - 3)/sqrt(2)))/2 *
           (1 - (1 + erf((10*(p - pmax) + 3)/sqrt(2)))/2)
end

"Released per-point measure of the on-curve point u (material/fixed-u form:
p moves with θ along the family)."
m_point(u, θ, pmin, pmax) =
    window_full(p_curve(u, θ), pmin, pmax) * phi_sinh(u, θ)

"Released per-point measure of a fixed point z = (u, p) (released call form:
z frozen, θ varies)."
m_point_z(z, θ, pmin, pmax) = window_full(z[2], pmin, pmax) * phi_sinh(z[1], θ)

"Unit tangent τ = (1,−D)/ν at curve parameter u."
tangent_vec(u, θ) = [1.0, -D_curve(u, θ)] / nu_curve(u, θ)

"Tangential drift coefficient a = bD/ν with b = u^(2k-1) (owner identity)."
a_drift(u, θ, k) = u^(2k-1) * D_curve(u, θ) / nu_curve(u, θ)

"Min-norm (normal) deformation field V_k as a function of z = (u,p)."
function V_field(z, θ, k)
    u, D, ν = z[1], D_curve(z[1], θ), nu_curve(z[1], θ)
    b = u^(2k-1)
    return -b .* [D, 1.0] ./ ν^2
end

"Fold curve parameters u* = ±sqrt(-θ1/(3θ2)) (measure-kink locations)."
fold_us(θ) = θ[2] == 0 ? Float64[] : sort!([-sqrt(-θ[1]/(3θ[2])), sqrt(-θ[1]/(3θ[2]))])

# ------------------------------------------------------------- quadrature ----
"Fixed uniform composite-Simpson nodes and weights on [a,b] (n even)."
function simpson_nodes_weights(a, b, n::Int)
    n % 2 == 1 && (n += 1)
    h = (b - a) / n
    us = [a + i*h for i in 0:n]
    ws = [i == 0 || i == n ? h/3 : (i % 2 == 0 ? 2h/3 : 4h/3) for i in 0:n]
    return us, ws
end

"""
    A_erf(θ, us, ws, pmin, pmax)

Fixed reference-coordinate quadrature of the exact continuum integrand
m·ν over the fixed u-range spanned by `us` (erf-window form of the physical
window; no hard truncation). Identical nodes/weights for every θ.
"""
A_erf(θ, us, ws, pmin, pmax) =
    sum(w * m_point(u, θ, pmin, pmax) * nu_curve(u, θ) for (u, w) in zip(us, ws))

"""
    S_frozen(θ, us, dss, pmin, pmax)

Transported-node branch sum with FROZEN stored weights (rule
`frozen-stored`): Σ m(z(u_i,θ))·ds_i.
"""
S_frozen(θ, us, dss, pmin, pmax) =
    sum(m_point(u, θ, pmin, pmax) * ds for (u, ds) in zip(us, dss))

"""
    S_recomp(θ, us, dss, pmin, pmax, θref)

Transported-node branch sum with RECOMPUTED weights (rule
`recomputed-nu-ratio`): Σ m(z(u_i,θ))·ds_i·ν(u_i,θ)/ν(u_i,θref).
At θ=θref it equals S_frozen exactly.
"""
S_recomp(θ, us, dss, pmin, pmax, θref) =
    sum(m_point(u, θ, pmin, pmax) * ds * nu_curve(u, θ) / nu_curve(u, θref)
        for (u, ds) in zip(us, dss))

# ------------------------------------------------------------ mesh handling --
"""
    mesh_from_branch(branches, θ)

Extract (us, ps, dss, bifs) from released `Branch` vectors, preserving point
order, plus one per-branch record with endpoints, counts, stored-weight sums,
bifurcation flags and |det| at the flagged nodes (θ needed only for the
bif-node records).
"""
function mesh_from_branch(branches, θ)
    us = Float64[]; ps = Float64[]; dss = Float64[]; bifs = Bool[]
    per = Vector{Dict{String,Any}}(undef, length(branches))
    for (j, br) in enumerate(branches)
        n = length(br)
        bu = [s.z.u[1] for s in br]
        bp = [s.z.p for s in br]
        bd = [s.ds for s in br]
        bb = [s.bif for s in br]
        append!(us, bu); append!(ps, bp); append!(dss, bd); append!(bifs, bb)
        per[j] = Dict("points" => n, "first_u" => bu[1], "last_u" => bu[n],
            "first_p" => bp[1], "last_p" => bp[n], "sum_ds" => sum(bd),
            "bif_flags" => count(bb),
            "bif_us" => bu[findall(bb)],
            "bif_absdet" => [abs(D_curve(u, θ)) for u in bu[findall(bb)]])
    end
    return us, ps, dss, bifs, per
end

# --------------------------------------------------------- FD helpers --------
_shift(θ, k, h) = (t = copy(θ); t[k] += h; t)
fd_central(f, θ, k, h) = (f(_shift(θ, k, h)) - f(_shift(θ, k, -h))) / (2h)
fd_forward(f, θ, k, h) = (f(_shift(θ, k, h)) - f(θ)) / h
fd_backward(f, θ, k, h) = (f(θ) - f(_shift(θ, k, -h))) / h

"Central/forward/backward FD table for both components over the given steps.
`nterms` is the number of summed terms in the objective (node count for mesh
sums, node count for quadratures) — used only by the roundoff proxy."
function fd_table(f, θ, hs, nterms)
    rows = Dict{String,Any}[]
    for k in 1:2, h in hs
        push!(rows, Dict("k" => k, "h" => h,
            "central" => fd_central(f, θ, k, h),
            "forward" => fd_forward(f, θ, k, h),
            "backward" => fd_backward(f, θ, k, h),
            "roundoff_proxy" => roundoff_proxy(f, θ, k, h, nterms)))
    end
    return rows
end

"""
    roundoff_proxy(f, θ, k, h)

Conservative arithmetic cancellation proxy (audit v2 formula): 64·eps·n·
(|V+|+|V−|)/(2h) with n the number of summed terms (here: node count, or 1
for scalar objectives). A proxy, NOT a solver-error bound; never used to
widen any gate.
"""
function roundoff_proxy(f, θ, k, h)
    vp, vm = f(_shift(θ, k, h)), f(_shift(θ, k, -h))
    n = 1.0  # caller overrides with the real term count when relevant
    return 64 * eps(Float64) * n * (abs(vp) + abs(vm)) / (2h)
end
roundoff_proxy(f, θ, k, h, n::Real) =
    64 * eps(Float64) * n * (abs(f(_shift(θ, k, h))) + abs(f(_shift(θ, k, -h)))) / (2h)

# ------------------------------------------------------- continuum reference -
"""
    continuum_edges(θ, pmin, pmax)

Exact u-intersections of the physical window (cubic roots), with the audit's
transversality requirement: exactly two roots, none tangent (|det| > 1e-8).
"""
function continuum_edges(θ, pmin, pmax)
    rs = sort(vcat(EquilibriaProbes.sn_edge_roots(θ, pmin),
                   EquilibriaProbes.sn_edge_roots(θ, pmax)))
    length(rs) == 2 || error("physical window must have two transverse intersections")
    all(abs(EquilibriaProbes.sn_det_curve(u, θ)) > 1e-8 for u in rs) ||
        error("tangent window edge")
    return rs[1], rs[2]
end

"""
    continuum_M(θ, n; pmin, pmax, trunc, radius)

Kink-split Simpson quadrature of ∫ m·ν du — the continuum counterpart of the
released branch measure. `trunc=true` restricts to the physical window
(moving edges recomputed per θ); `trunc=false` integrates the erf-windowed
integrand over the fixed u-range [-radius,radius]. Exact kink knots (folds,
u=0) are recomputed per θ.
"""
function continuum_M(θ, n; pmin, pmax, trunc=true, radius=4.0)
    a, b = trunc ? continuum_edges(θ, pmin, pmax) : (-radius, radius)
    f = u -> m_point(u, θ, pmin, pmax) * nu_curve(u, θ)
    inside = u -> a < u < b
    knots = sort(vcat([a, b], filter(inside, vcat(fold_us(θ), [0.0]))))
    return sum(EquilibriaProbes.simpson(f, x, y, n)
               for (x, y) in zip(knots[1:end-1], knots[2:end]))
end

"""
    leibniz_boundary(θ, pmin, pmax)

Explicit moving-endpoint Leibniz boundary terms of the hard-truncated
continuum integral: [f(b)·b' − f(a)·a'] per component, with u_edge' from the
exact implicit root derivative (audit reference form).
"""
function leibniz_boundary(θ, pmin, pmax)
    a, b = continuum_edges(θ, pmin, pmax)
    f = u -> m_point(u, θ, pmin, pmax) * nu_curve(u, θ)
    fa, fb = f(a), f(b)
    out = Float64[]
    for k in 1:2
        dudθ = u -> -u^(2k-1) / EquilibriaProbes.sn_det_curve(u, θ)
        push!(out, fb * dudθ(b) - fa * dudθ(a))
    end
    return out
end

# --------------------------------------------------------- FD gate helpers --
"Public θ-shift helper: copy of θ with component k perturbed by h."
theta_shift(θ, k, h) = _shift(θ, k, h)

"""
    fd_budget(centrals, proxies)

Predeclared FD resolution budget over the plateau tail: adjacent-difference
truncation spread + 10× the arithmetic roundoff proxy. A conservative proxy
combination, never widened by an observed mismatch.
"""
fd_budget(centrals, proxies) =
    (length(centrals) >= 2 ? maximum(abs.(diff(centrals))) : 0.0) +
    10 * (isempty(proxies) ? 0.0 : maximum(proxies))

"Plateau within a predeclared budget (>= 3 tail values, spread <= budget)."
function plateau_ok(centrals, budget)
    length(centrals) >= 3 || return false
    all(isfinite, centrals) || return false
    return maximum(centrals) - minimum(centrals) <= budget
end

# --------------------------------------------------------- kink diagnostics --
"""
    kink_straddle_flags(us, θ, k, h)

Predeclared straddle diagnostic: which fixed nodes u_i lie strictly inside
the fold's own h-motion window (between the fold position at θ−h and at θ+h).
Returns (flagged_indices, min_absD_at_theta0, min_absD_over_theta_pm_h).
"""
function kink_straddle_flags(us, θ, k, h)
    f0, fp, fm = fold_us(θ), fold_us(_shift(θ, k, h)), fold_us(_shift(θ, k, -h))
    flagged = Int[]
    for (i, u) in enumerate(us), (u0, up, um) in zip(f0, fp, fm)
        lo, hi = minmax(up, um)
        lo < u < hi && push!(flagged, i)
    end
    minabsD(t) = minimum(abs(D_curve(u, t)) for u in us)
    return flagged, minabsD(θ), min(minabsD(_shift(θ, k, h)), minabsD(_shift(θ, k, -h)))
end

# --------------------------------------------------- per-node decomposition --
"""
    released_normal(z, θ, k, pmin, pmax)

Analytic reconstruction of the released per-point gradient
(Gradients.jl ∇measure at a single point) at z = (u, p):

    minnorm_k + m·region_k,   minnorm_k = m_θ|z − b(D m_u + m_p)/ν²,
    region_k = τ'(∂V_k/∂z)τ,  b = u^(2k−1).

The scalar-chart closed form of the region term is
`region_k = −b·(6θ₂u)/(1+D²)²` (owner-verified; tested independently in
transport_tests.jl). Exact derivatives only (ForwardDiff via the package's
own bindings); no nested finite differences.
"""
function released_normal(z, θ, k, pmin, pmax)
    u = z[1]
    D, ν = D_curve(u, θ), nu_curve(u, θ)
    b = u^(2k-1)
    m = m_point_z(z, θ, pmin, pmax)
    g = BI.gradient(zz -> m_point_z(zz, θ, pmin, pmax), z)
    m_θ = BI.gradient(tt -> m_point_z(z, tt, pmin, pmax), θ)[k]
    minnorm = m_θ - b * (D*g[1] + g[2]) / ν^2
    Jv = BI.jacobian(zz -> V_field(zz, θ, k), z)
    t = [1.0, -D] / ν
    region = t' * Jv * t
    return minnorm + m * region
end

"""
    node_decomp(u, θ, k, pmin, pmax)

Analytic per-node decomposition of the θ_k derivative at curve parameter u
(on the exact family point). Returns a named tuple with

* `m`        released per-point measure at the family point,
* `normal`   released per-point gradient (minnorm + m·region),
* `lnnu`     material weight rate    ∂lnν/∂θ_k at fixed u = D·b_u/(1+D²),
* `material` per-node derivative of the recomputed-weight object,
* `a`        tangential drift coefficient bD/ν,
* `ds_ma`    d(m·a)/ds,
* `identity_residual`  material − normal − ds_ma  (gate G5 target; equals
  zero by the owner-verified identity I_U − I_V = d_s(m·a)),
* `absD`     |λ| = |D| at the node (kink proximity record).

The released-vs-material term mismatch is expected by this identity (it is
the tangential-drift/weight-law difference), NOT a formula bug in either.
"""
function node_decomp(u, θ, k, pmin, pmax)
    z = [u, p_curve(u, θ)]
    ν = nu_curve(u, θ)
    m = m_point(u, θ, pmin, pmax)
    normal = released_normal(z, θ, k, pmin, pmax)
    m_θu = BI.gradient(tt -> m_point(u, tt, pmin, pmax), θ)[k]
    lnnu = D_curve(u, θ) * (k == 1 ? 1.0 : 3u^2) / ν^2
    material = m_θu + m * lnnu
    a = a_drift(u, θ, k)
    ds_ma = BI.derivative(x -> m_point(x, θ, pmin, pmax) * a_drift(x, θ, k), u) / ν
    return (m = m, normal = normal, lnnu = lnnu, material = material, a = a,
        ds_ma = ds_ma, identity_residual = material - normal - ds_ma,
        absD = abs(D_curve(u, θ)))
end

"""
    boundary_flux(us, θ, k, pmin, pmax)

Exact continuum boundary flux [m·a] evaluated between the first and last
mesh nodes (the discrete sum's natural boundary).
"""
boundary_flux(us, θ, k, pmin, pmax) =
    m_point(us[end], θ, pmin, pmax) * a_drift(us[end], θ, k) -
    m_point(us[1], θ, pmin, pmax) * a_drift(us[1], θ, k)

"""
    drift_sum(us, dss, θ, k, pmin, pmax)

Discrete drift sum Σ_i d_s(m·a)_i·ds_i (the finite-node non-cancelling part
of the material-vs-normal difference).
"""
function drift_sum(us, dss, θ, k, pmin, pmax)
    s = 0.0
    for (u, ds) in zip(us, dss)
        s += BI.derivative(x -> m_point(x, θ, pmin, pmax) * a_drift(x, θ, k), u) /
             nu_curve(u, θ) * ds
    end
    return s
end

"""
    min_lambda_records(us, θ, hs)

min|λ| = min|D| over fixed nodes at θ and at every θ±h sample, plus the
argmin node index (kink-proximity records required by the owner guard).
"""
function min_lambda_records(us, θ, hs)
    rec = Dict{String,Any}[]
    for k in 1:2, h in hs
        for sgn in (1, -1)
            t = _shift(θ, k, sgn*h)
            i = argmin([abs(D_curve(u, t)) for u in us])
            push!(rec, Dict("k" => k, "h" => h, "sign" => sgn,
                "min_absD" => abs(D_curve(us[i], t)), "argmin_index" => i,
                "node_u" => us[i]))
        end
    end
    i0 = argmin([abs(D_curve(u, θ)) for u in us])
    push!(rec, Dict("k" => 0, "h" => 0.0, "sign" => 0,
        "min_absD" => abs(D_curve(us[i0], θ)), "argmin_index" => i0,
        "node_u" => us[i0]))
    return rec
end

# --------------------------------------------- reviewed attribution semantics --
# Added in the 2026-12-03 corrective pass after the Astra static review.
# The review established: audit_gap = released - FD_fresh = rs - rd EXACTLY
# (qb cancels), so ranking the magnitudes |qb|, |rs|, |rd| against each other
# cannot causally attribute the audit gap. The historical labels below are
# retained as a DESCRIPTIVE magnitude ranking only.

"""
    label_for(qb, rs, rd, tol)

HISTORICAL descriptive magnitude-ranking label (predeclared scheme,
retained for comparability with the original verdict.toml). NOT a causal
attribution: the audit gap satisfies audit_gap = rs − rd exactly and qb
does not enter it, so a "dominant" label explains nothing by itself (see
`ranking_counterexample`). No tolerance in this scheme was ever widened by
observed data.
"""
function label_for(qb, rs, rd, tol)
    aqb, ars, ard = abs(qb), abs(rs), abs(rd)
    if aqb <= 5tol && ars <= 5tol && ard <= 5tol
        return "NO_GAP"
    end
    pairs = sort(collect([("qb", aqb), ("rs", ars), ("rd", ard)]); by = x -> x[2], rev = true)
    (n1, v1), (n2, v2) = pairs[1], pairs[2]
    if v1 >= 5tol && v1 >= 5 * v2
        return n1 == "qb" ? "QUADRATURE_BIAS_DOMINANT" :
               n1 == "rs" ? "RELEASED_SEMANTICS_DOMINANT" : "REDISCRETIZATION_DOMINANT"
    end
    if v1 >= 5tol && v2 >= 5tol
        return "COMPOUND"
    end
    return "AMBIGUOUS"   # largest above threshold but no factor-5 dominance
end

"""
    gate_ok_effective(plateau, ad_ok, onesided_suspect)

Reviewed generation gate: the one-sided suspect flag is ENFORCED (it was
recorded but ignored by the original gate_ok). Thresholds are unchanged;
a suspect record fails the gate even when the plateau and the central
FD-vs-AD agreement hold.
"""
gate_ok_effective(plateau, ad_ok, onesided_suspect::Bool) =
    plateau && ad_ok && !onesided_suspect

"One-sided check for computed values; invalid arithmetic must not silently pass."
function onesided_suspect_effective(forward::Real, backward::Real, budget::Real)
    all(isfinite, (forward, backward, budget)) && budget >= 0 || return true
    return abs(forward - backward) > 3 * max(budget, eps())
end

"""
    onesided_suspect_effective(rec)

One-sided enforcement from a STORED gate record (assessment of historical
artifacts): the record is treated as suspect when the stored flag is true,
when the flag or the gap field is missing, when the flag is not a Bool, or
when the gap is non-finite (TOML round-trips NaN as the string "NaN").
Clean records (false flag, finite gap) pass.
"""
function onesided_suspect_effective(rec::AbstractDict)
    haskey(rec, "onesided_suspect") || return true
    flag = rec["onesided_suspect"]
    (flag isa Bool && !flag) || return true
    haskey(rec, "onesided_gap") || return true
    gap = rec["onesided_gap"]
    return !(gap isa Real && isfinite(gap))
end

# Controlled causal tests that could license a scientific mechanism verdict.
# NONE is implemented: in particular the perturbed NORMAL-transport
# same-object FD control (comparing the released per-point gradient terms
# against a same-object FD under a normal-transport specification) was NOT
# performed in this experiment and is explicitly retained as missing.
const CONTROLLED_CAUSAL_TESTS = String[]

"""
    reviewed_status(diagnostic_consistency_ok)

Reviewed assessment status. A scientific DISCRIMINATED verdict requires a
controlled causal test; magnitude ranking can never produce one (see
`ranking_counterexample`). While `CONTROLLED_CAUSAL_TESTS` is empty the
attribution outcome is INCONCLUSIVE_OR_FAILED regardless of how consistent
the diagnostic machinery is — diagnostic consistency (machinery validation)
and an established mechanism are different claims.
"""
function reviewed_status(diagnostic_consistency_ok::Bool)
    isempty(CONTROLLED_CAUSAL_TESTS) && return "INCONCLUSIVE_OR_FAILED"
    return diagnostic_consistency_ok ? "DISCRIMINATED" : "INCONCLUSIVE_OR_FAILED"
end

"""
    ranking_counterexample()

Regression counterexample (required by the 2026-12-03 review): a large
fixed-mesh quadrature bias qb (the historical ds=0.02, k=1 value) together
with released == fresh (rs = rd = 0) leaves NO audit gap to attribute,
because audit_gap = rs − rd exactly — yet the historical magnitude-ranking
scheme still labels qb "dominant". Demonstrates that ranking labels cannot
causally attribute the audit gap.
"""
function ranking_counterexample()
    qb = 0.002810897886299582   # historical ds=0.02, k=1 fixed-mesh bias
    tol = 1.4920109996657539e-5
    return Dict{String,Any}("qb" => qb, "rs" => 0.0, "rd" => 0.0,
        "tolerance" => tol,
        "ranking_label" => label_for(qb, 0.0, 0.0, tol),
        "audit_gap" => 0.0,   # = rs - rd exactly: no gap to attribute
        "note" => "large qb with released == fresh: ranking says qb dominant while the audit gap is exactly zero")
end

end # module
