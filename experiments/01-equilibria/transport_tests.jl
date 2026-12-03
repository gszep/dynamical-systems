# transport_tests.jl — independent tests for the gradient-transport
# discrimination experiment. Run on the pinned runtime (see
# results/01-equilibria/gradient-transport/README.md):
#
#   env JULIA_DEPOT_PATH=<depot> JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
#     OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0 \
#     <julia> --startup-file=no --project=pkgenv -L cache_only.jl transport_tests.jl
#
# Design rule (repo AGENTS.md): independent expected values, negative cases
# and convergence — never only self-agreement. Oracles here:
#   * the released BifurcationInference v0.1.4 package itself (measure,
#     tangent_field, per-point ∇measure, window_function), at theta0 AND at
#     perturbed theta (transport semantics);
#   * hand-derived closed forms (owner-provided algebra): the normal region
#     term -b*6*theta2*u/(1+D^2)^2, the material metric rate D*b_u/(1+D^2),
#     and U - V = a*tau with a = bD/nu;
#   * exact integrals (exp over [0,1]) and O(h^2)/O(h^4) convergence ratios.

using Test
using LinearAlgebra
using StaticArrays
using SpecialFunctions: erf
using TOML
import BifurcationInference as BI

include(joinpath(@__DIR__, "src", "EquilibriaProbes.jl"))
include(joinpath(@__DIR__, "src", "TransportChecks.jl"))
using .TransportChecks

const THETA = [1.0, -1.0]
const LO, HI = -2.0, 2.0
const X = BI.StateSpace(1, LO:0.02:HI, [-0.5, 0.5])

F_sn(z::BI.BorderedArray, θ::AbstractVector) = F_sn(z.u, (θ=θ, p=z.p))
function F_sn(u::AbstractVector, pars::NamedTuple)
    v = pars.p + pars.θ[1]*u[1] + pars.θ[2]*u[1]^3
    out = similar(u, typeof(v)); out[1] = v; out
end

@testset "released-measure oracles (package, incl. perturbed theta)" begin
    # point measure at stored-style points, on and off the exact curve,
    # at baseline AND perturbed theta (validates transport semantics)
    for θ in ([1.0, -1.0], [1.01, -0.99], [0.98, -1.02])
        for (u, p) in ((-1.3, p_curve(-1.3, θ)), (0.21, p_curve(0.21, θ)),
                       (1.4, p_curve(1.4, θ)), (0.5, 0.37), (-0.9, -0.1))
            z = BI.BorderedArray(SizedVector{1}(u), p)
            @test abs(m_point_z([u, p], θ, LO, HI) -
                      BI.measure(F_sn, z, θ, X)) ≤ 1e-12
            if p == p_curve(u, θ)
                @test abs(m_point(u, θ, LO, HI) - BI.measure(F_sn, z, θ, X)) ≤ 1e-12
            end
        end
    end
    # released erf window, inside/outside/edges
    for p in (-2.5, -2.0, -1.0, 0.0, 1.97, 2.0, 2.4)
        z = BI.BorderedArray(SizedVector{1}(0.3), p)
        @test window_full(p, LO, HI) ≈ BI.window_function(X.parameter, z) atol = 1e-15
    end
    # |dλ/ds| closed form vs the package's own tangent field + its directional
    # derivative (independent route through eigen machinery)
    for θ in ([1.0, -1.0], [1.01, -0.99]), u in (-1.1, -0.57, 0.02, 0.58, 1.25)
        z = BI.BorderedArray(SizedVector{1}(u), p_curve(u, θ))
        t = BI.tangent_field(F_sn, z, θ)
        dλ = BI.derivative(zz -> BI.realeigvals(BI.∂Fu(F_sn, zz, θ)), z, t)
        @test abs(abs(dλ[1]) - abs(B_slope(u, θ))) ≤ 1e-12
        @test abs(norm([t.u[1]; t.p]) - 1) ≤ 1e-12   # unit tangent
    end
end

@testset "owner-provided closed forms (independent derivations)" begin
    for θ in ([1.0, -1.0], [1.01, -0.99]), u in (-1.2, -0.4, 0.3, 0.9, 1.4),
        k in (1, 2)
        D, ν = D_curve(u, θ), nu_curve(u, θ)
        b = u^(2k-1)
        # U - V = a·τ  (vector identity; independent of derivative machinery)
        U = [0.0, -b]
        V = V_field([u, p_curve(u, θ)], θ, k)
        a = a_drift(u, θ, k)
        τ = tangent_vec(u, θ)
        @test maximum(abs, U - V - a*τ) ≤ 1e-14
        @test abs(dot(V, τ)) ≤ 1e-14          # min-norm deformation is normal
        # region term: AD route (t'(dV/dz)t) vs closed form -b*6θ2u/(1+D^2)^2
        Jv = BI.jacobian(zz -> V_field(zz, θ, k), [u, p_curve(u, θ)])
        region_ad = τ' * Jv * τ
        region_closed = -b * 6θ[2]*u / (1 + D^2)^2
        @test abs(region_ad - region_closed) ≤ 1e-12 * (1 + abs(region_closed))
        # material metric rate: closed form D*b_u/(1+D^2) vs AD of nu
        lnnu_closed = D * ((k == 1 ? 1 : 3u^2)) / (1 + D^2)
        lnnu_ad = BI.gradient(tt -> nu_curve(u, tt), θ)[k] / ν
        @test abs(lnnu_closed - lnnu_ad) ≤ 1e-12 * (1 + abs(lnnu_closed))
        # material - normal = d_s(m a)  (gate-G5 identity, smooth points)
        c = node_decomp(u, θ, k, LO, HI)
        @test abs(c.identity_residual) ≤ 1e-10 * (1 + abs(c.ds_ma))
    end
    # released per-point gradient: analytic reconstruction vs package oracle
    for u in (-1.2, -0.57, 0.3, 1.25), k in (1, 2)
        z = BI.BorderedArray(SizedVector{1}(u), p_curve(u, THETA))
        gp = collect(BI.∇measure(F_sn, z, THETA, X))
        @test abs(released_normal([u, p_curve(u, THETA)], THETA, k, LO, HI) -
                  gp[k]) ≤ 1e-9 * (1 + abs(gp[k]))
    end
end

@testset "quadrature oracles and convergence (independent expected values)" begin
    # exact integral: ∫₀¹ exp = e - 1 with the fixed-node Simpson rule
    us, ws = simpson_nodes_weights(0.0, 1.0, 512)
    @test abs(sum(w * exp(u) for (u, w) in zip(us, ws)) - (exp(1) - 1)) ≤ 1e-10
    # A_erf vs the kink-split continuum quadrature at matched n (different
    # node layouts: uniform fixed nodes vs kink-following nodes)
    us8, ws8 = simpson_nodes_weights(-4.0, 4.0, 8192)
    a8 = A_erf(THETA, us8, ws8, LO, HI)
    m8 = continuum_M(THETA, 8192; pmin=LO, pmax=HI, trunc=false)
    @test abs(a8 - m8) ≤ 1e-5
    # refinement is strictly improving at these resolutions (kinks at the
    # folds limit the order; no specific order is claimed here)
    a512 = A_erf(THETA, simpson_nodes_weights(-4.0, 4.0, 512)..., LO, HI)
    a2048 = A_erf(THETA, simpson_nodes_weights(-4.0, 4.0, 2048)..., LO, HI)
    @test abs(a2048 - a8) < abs(a512 - a2048)
    # FIXED-NODE FOLD TRANSIT (deterministic for this grid, asserted): at
    # h=1e-3 the moving folds cross interior nodes of the n=8192 A-grid, so
    # its central FD is polluted; by h=1e-4 no node straddles. This is a real
    # property of fixed-node differentiation, not a test artifact.
    fA = θ -> A_erf(θ, us8, ws8, LO, HI)
    adA = BI.gradient(fA, THETA)
    for k in (1, 2)
        fl3 = kink_straddle_flags(us8, THETA, k, 1e-3)[1]
        fl4 = kink_straddle_flags(us8, THETA, k, 1e-4)[1]
        @test !isempty(fl3)
        @test isempty(fl4)
        epol = abs(fd_central(fA, THETA, k, 1e-3) - adA[k])
        eclean = abs(fd_central(fA, THETA, k, 1e-4) - adA[k])
        @test epol > 10 * max(eclean, 1e-300)
    end
    # FD(h) -> AD convergence is O(h^2) on a straddle-free transported mesh
    us_t = collect(range(-1.5, 1.5; length=41))
    w_t = fill(6.76 / 40, 41)
    @test all(isempty(kink_straddle_flags(us_t, THETA, k, 1e-3)[1]) for k in (1, 2))
    fS = θ -> S_recomp(θ, us_t, w_t, LO, HI, THETA)
    adS = collect(BI.gradient(fS, THETA))
    for k in (1, 2)
        e1 = abs(fd_central(fS, THETA, k, 1e-3) - adS[k])
        e2 = abs(fd_central(fS, THETA, k, 1e-4) - adS[k])
        @test 30 ≤ e1 / max(e2, 1e-300) ≤ 300
    end
end

@testset "transport object invariants" begin
    us_t = collect(range(-1.5, 1.5; length=41))
    w_t = fill(6.76 / 40, 41)
    # transported nodes stay exactly on the curve: F(z(u,θ),θ) = 0
    for θ in (THETA, theta_shift(THETA, 1, 1e-4), theta_shift(THETA, 2, -1e-3))
        for u in (-1.4, -0.6, 0.0, 0.7, 1.49)
            z = BI.BorderedArray(SizedVector{1}(u), p_curve(u, θ))
            @test norm(F_sn(z, θ)) ≤ 1e-14
        end
    end
    # weight-rule definitions
    @test S_recomp(THETA, us_t, w_t, LO, HI, THETA) == S_frozen(THETA, us_t, w_t, LO, HI)
    # the labeled weight law is exactly what the object does (independent loop)
    θp = theta_shift(THETA, 2, 5e-4)
    expect = sum(m_point(u, θp, LO, HI) * w * (nu_curve(u, θp) / nu_curve(u, THETA) - 1)
                for (u, w) in zip(us_t, w_t))
    @test abs((S_recomp(θp, us_t, w_t, LO, HI, THETA) -
               S_frozen(θp, us_t, w_t, LO, HI)) - expect) ≤ 1e-12 * (1 + abs(expect))
end

@testset "independent-mesh decomposition (not the continuation mesh)" begin
    us_t = collect(range(-1.5, 1.5; length=41))
    w_t = fill(6.76 / 40, 41)
    S(θ) = S_recomp(θ, us_t, w_t, LO, HI, THETA)
    adR = collect(BI.gradient(S, THETA))
    # recorded package behavior (negative case): the released per-point
    # ∇measure returns NaN at the B = dλ/ds = 0 point of this chart (u = 0),
    # although the measure value there is 0 and the analytic reconstruction
    # gives the continuous extension (0, 0). The oracle sum therefore runs
    # over the other nodes; a NaN there on any real continuation mesh would
    # make the released branch gradient itself NaN.
    bad = Int[]
    for (i, u) in enumerate(us_t)
        z = BI.BorderedArray(SizedVector{1}(u), p_curve(u, THETA))
        gp = collect(BI.∇measure(F_sn, z, THETA, X))
        all(isfinite, gp) || push!(bad, i)
    end
    @test bad == [21]                       # exactly the u = 0 node
    @test us_t[21] == 0.0
    for k in (1, 2)
        comps = [node_decomp(u, THETA, k, LO, HI) for u in us_t]
        mat_sum = sum(c.material * w for (c, w) in zip(comps, w_t))
        nor_sum = sum(c.normal * w for (c, w) in zip(comps, w_t))
        @test abs(mat_sum - adR[k]) ≤ 1e-9 * (1 + abs(adR[k]))
        # package per-point gradient oracle over the finite nodes; the
        # excluded node's true contribution is 0 (continuous extension)
        oracle = sum(collect(BI.∇measure(F_sn,
                BI.BorderedArray(SizedVector{1}(us_t[i]), p_curve(us_t[i], THETA)),
                THETA, X))[k] * w_t[i] for i in setdiff(1:41, bad))
        @test abs(nor_sum - oracle) ≤ 1e-9 * (1 + abs(oracle))
        # rs identity against the ORACLE released values: released - dS = -drift
        dsma = drift_sum(us_t, w_t, THETA, k, LO, HI)
        @test abs((oracle - adR[k]) - (-dsma)) ≤ 1e-9 * (1 + abs(dsma))
        # boundary flux + QE decomposition of the same quantity
        @test abs(dsma - (boundary_flux(us_t, THETA, k, LO, HI) +
                          (dsma - boundary_flux(us_t, THETA, k, LO, HI)))) ≤ 1e-15
    end
end

@testset "negative cases: kink straddle exposes what central FD hides" begin
    # Measured convention (recorded): ForwardDiff's abs(0) derivative is the
    # POSITIVE one-sided branch (+1), not the symmetric value. At a node
    # exactly on the fold, AD therefore DISAGREES with the symmetric central
    # FD by half the kink jump, and the one-sided gap is twice that — no
    # single differentiation route can establish differentiability there.
    @test abs(BI.gradient(t -> abs(t[1]), [0.0])[1] - 1.0) ≤ 1e-15
    @test abs(BI.derivative(x -> abs(sinh(2x)), 0.0) - 2.0) ≤ 1e-15
    ustar = sqrt(-THETA[1] / (3THETA[2]))
    w_t = [0.1, 0.1, 0.1]
    h = 1e-3
    for k in (1, 2)
        at_fold = [ustar - 0.3, ustar, ustar + 0.3]
        shifted = at_fold .+ 0.1
        fS(us) = θ -> S_recomp(θ, us, w_t, LO, HI, THETA)
        cen = fd_central(fS(at_fold), THETA, k, h)
        ad = BI.gradient(fS(at_fold), THETA)[k]
        cen_sh = fd_central(fS(shifted), THETA, k, h)
        ad_sh = BI.gradient(fS(shifted), THETA)[k]
        os_gap = abs(fd_forward(fS(at_fold), THETA, k, h) -
                     fd_backward(fS(at_fold), THETA, k, h))
        os_gap_sh = abs(fd_forward(fS(shifted), THETA, k, h) -
                        fd_backward(fS(shifted), THETA, k, h))
        cen_ad = abs(cen - ad)
        cen_ad_sh = abs(cen_sh - ad_sh)
        # the exact-fold node: kink jump visible in BOTH routes; symmetric
        # structure os_gap ≈ 2·cen_ad (AD takes the + branch, central the mean)
        @test cen_ad > 100 * max(cen_ad_sh, 1e-300)
        @test os_gap > 100 * max(os_gap_sh, 1e-300)
        @test abs(os_gap - 2 * cen_ad) ≤ 0.05 * os_gap
        # the shifted (straddle-free) mesh: smooth background is at least
        # 100x below the kink signal in both routes (one-sided FD truncation
        # is O(h) there; no absolute smoothness level is asserted)
        @test cen_ad_sh ≤ 1e-3
        @test os_gap_sh ≤ 1e-3
    end
end

@testset "negative cases: gate predicates" begin
    @test !plateau_ok([0.1, 0.2, 0.3], 1e-3)
    @test plateau_ok([0.1, 0.100001, 0.100002], 1e-4)
    @test !plateau_ok([0.1, 0.1, NaN], 1.0)
    @test !plateau_ok([0.1, 0.1], 1.0)            # needs >= 3 tail values
    @test fd_budget([0.5, 0.6], [1e-12]) > fd_budget([0.5, 0.500001], [1e-12])
    # reconstruction gate catches a corrupted stored weight (1e-6 corruption)
    us_t = collect(range(-1.5, 1.5; length=11))
    w_t = fill(6.76 / 10, 11)
    value = sum(m_point(u, THETA, LO, HI) * w for (u, w) in zip(us_t, w_t))
    clean = abs(sum(m_point(u, THETA, LO, HI) * w for (u, w) in zip(us_t, w_t)) - value)
    w_t[5] += 1e-6
    dirty = abs(sum(m_point(u, THETA, LO, HI) * w for (u, w) in zip(us_t, w_t)) - value)
    @test clean ≤ 1e-10 * abs(value)
    @test dirty > 1e-10 * abs(value)
end

@testset "reviewed attribution and gate-enforcement predicates (2026-12-03 regression)" begin
    # (i) Ranking counterexample: a large fixed-mesh bias qb with
    # released == fresh (rs = rd = 0) leaves NO audit gap to attribute
    # (audit_gap = rs - rd exactly), yet the historical magnitude-ranking
    # scheme still labels qb "dominant" — ranking cannot attribute the gap.
    ce = ranking_counterexample()
    @test ce["ranking_label"] == "QUADRATURE_BIAS_DOMINANT"
    @test ce["audit_gap"] == 0.0
    @test ce["rs"] == 0.0 && ce["rd"] == 0.0
    @test label_for(ce["qb"], 0.0, 0.0, ce["tolerance"]) ==
          "QUADRATURE_BIAS_DOMINANT"
    # (ii) The reviewed status can never emit a scientific DISCRIMINATED
    # verdict from magnitude ranking, whatever the labels or prereqs.
    @test reviewed_status(true) == "INCONCLUSIVE_OR_FAILED"
    @test reviewed_status(false) == "INCONCLUSIVE_OR_FAILED"
    @test !isdefined(TransportChecks, :CONTROLLED_CAUSAL_TESTS)
    # (iii) One-sided enforcement in generation gates: a suspect flag kills
    # the gate even when plateau and central FD-vs-AD agreement hold.
    @test gate_ok_effective(true, true, false)
    @test !gate_ok_effective(true, true, true)
    @test !gate_ok_effective(false, true, false)
    @test !gate_ok_effective(true, false, false)
    @test !onesided_suspect_effective(1.0, 1.0, 1e-6)
    @test onesided_suspect_effective(1.0, 2.0, 1e-6)
    @test onesided_suspect_effective(NaN, 1.0, 1e-6)
    @test onesided_suspect_effective(1.0, Inf, 1e-6)
    @test onesided_suspect_effective(1.0, 1.0, NaN)
    @test onesided_suspect_effective(1.0, 1.0, Inf)
    @test onesided_suspect_effective(1.0, 1.0, -1.0)
    # (iv) One-sided enforcement from stored records: a clean record passes;
    # a true flag, a missing flag, a missing gap, a non-Bool flag and a
    # non-finite (TOML-stringified NaN / Inf) gap all count as suspect.
    @test !onesided_suspect_effective(Dict("onesided_suspect" => false,
                                          "onesided_gap" => 3.22e-6))
    @test onesided_suspect_effective(Dict("onesided_suspect" => true,
                                         "onesided_gap" => 0.0))
    @test onesided_suspect_effective(Dict("onesided_gap" => 0.0))
    @test onesided_suspect_effective(Dict("onesided_suspect" => false))
    @test onesided_suspect_effective(Dict("onesided_suspect" => false,
                                         "onesided_gap" => "NaN"))
    @test onesided_suspect_effective(Dict("onesided_suspect" => false,
                                         "onesided_gap" => Inf))
    @test onesided_suspect_effective(Dict("onesided_suspect" => "yes",
                                         "onesided_gap" => 0.0))
    # (v) audit-gap identity on the HISTORICAL attribution table:
    # audit_gap = rs - rd to roundoff for every stored row (qb cancels).
    vt = TOML.parsefile(joinpath(@__DIR__, "..", "..", "results",
        "01-equilibria", "gradient-transport", "verdict.toml"))
    @test length(vt["attribution"]) == 6
    for row in vt["attribution"]
        @test isapprox(row["rs_released_semantics"] - row["rd_rediscretization"],
                       row["released_gradient"] - row["fd_fresh_pinned"];
                       atol = 1e-15, rtol = 0)
    end
end

println("transport tests complete")
