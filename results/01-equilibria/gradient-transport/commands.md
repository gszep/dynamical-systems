# Actual commands and outcomes — gradient-transport discrimination

All invocations are foreground, tool-supervised, one numerical process at a
time, on the pinned read-only runtime (README "Pinned runtime"). Queue time is
zero (no launcher queue; direct foreground calls). `setup` = Julia + package
import wall time inside each command; `execution` = the artifact's recorded
`execution_seconds_since_imports`; `total` = tool-reported wall time.

Environment used for every command (explicit, no ambient state):

    JULIA=/Users/gszep/Documents/repos/dynamical-systems-research-20261019/.tools/julia-1.10.11/bin/julia
    JULIA_DEPOT_PATH=/Users/gszep/Documents/repos/dynamical-systems-exp01/.julia-depot
    JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    JULIA_PKG_PRECOMPILE_AUTO=0
    cd experiments/01-equilibria
    $JULIA --startup-file=no --project=pkgenv -L cache_only.jl <script> [args]

| # | command (mode) | total wall | raw exit | outcome |
|---|---|---|---|---|
| 1 | transport_tests.jl (parse check only, `Meta.parseall`, no package load) | <1 s | 0 | PARSE OK ×3 (TransportChecks.jl, transport_checks.jl, transport_tests.jl) |
| 2 | transport_tests.jl (full env) | 68.3 s | 1 | first run: 159 pass, 1 error (module-scope import slip in TransportChecks.jl) — fixed |
| 3 | transport_tests.jl (full env) | 72.0 s | 1 | 188 pass; grid-straddle assertion caught my wrong hand-computation (nodes 4687/3505 of the n=8192 A-grid straddle at h=1e-3) — testset restructured to assert the straddle |
| 4 | transport_tests.jl (full env) | 80.0 s | 1 | 188 pass; package per-point ∇measure returns NaN at the chart point u=0 (B=dλ/ds=0, measure value 0 there) — recorded as negative case; reconstruct mode guarded |
| 5 | transport_tests.jl (full env) | 88.8 s | 1 | 198 pass; my absolute smooth-background bound was wrong (one-sided FD is O(h)) — made relative |
| 6 | transport_tests.jl (full env) | 82.7 s | 0 | **217/217 pass** (51 oracle + 108 closed-form + 12 quadrature/convergence + 17 invariants + 10 decomposition + 12 kink + 7 gate-predicate tests) |
| 7 | transport_checks.jl --mode reconstruct | 80.6 s | 0 | 3 meshes (239/478/957 pts); G0 pointwise ≤1.3e-15, sums ≤2.7e-16; G1 **bit-exact** pinned value+gradient reproduction (3/3 ds); G4 per-point ≤1.6e-15; no NaN oracle nodes |
| 8 | transport_checks.jl --mode reference (first) | 17.0 s | 0 | G6 **bit-exact** vs pinned (max abs delta 0.0); A-object FD-vs-AD self-consistent (~1.5e-9) but AD sits ~5.19e-4 from continuum in both components → scenario-A amendment recorded in README before transport/fresh/assess |
| 9 | transport_checks.jl --mode reference (rerun after amendment) | 17.1 s | 0 | identical values (execution 7.18 s inside imports); G2 prereq = self-consistency only; A-bias recorded per n |
| 10 | transport_checks.jl --mode transport | 15.1 s | 0 | G3 all green (plateaus; AD-vs-FD ≤1.1e-9; one-sided gaps ≤3.2e-6; zero straddles, min\|D\|=0.0069); G5 identities ≤1.3e-15; Σnormal·ds = released to 2.7e-16; rs ≡ −(QE+flux) to 3.6e-16 |
| 11 | transport_checks.jl --mode fresh --ds 0.005 | 27.3 s | 0 | 4 continuations; **bit-exact** pinned ±h value reproduction (4/4); counts/sum_ds unchanged; node drift ≤1.4e-4; value gap ±1e-6 with θ-slope = rd |
| 12 | transport_checks.jl --mode fresh --ds 0.02 | 34.8 s | 0 | 4 continuations; **bit-exact** pinned ±h value reproduction (4/4); same structure |
| 13 | transport_checks.jl --mode assess | ~18 s wall (execution 3.12 s) | 1 | **predeclared verdict: INCONCLUSIVE_OR_FAILED** — all 8 prereqs green; labels k=1: COMPOUND/COMPOUND/REDISCRETIZATION_DOMINANT; k=2: COMPOUND/AMBIGUOUS/REDISCRETIZATION_DOMINANT (see Results) |

## Measured outcome (2026-12-02/03 UTC, all on the pinned runtime)

Per the predeclared rules the overall verdict is **INCONCLUSIVE_OR_FAILED**:
no single candidate mechanism dominates at every tested mesh resolution, so
no single cause is claimed. The controlled decomposition (verdict.toml,
tol = 1e-8 + 1e-3|continuum|):

| ds | k | continuum | released ∇measure | dS (transported AD) | qb (fixed-mesh bias) | rs (released − dS ≡ −QE−flux) | rd (fresh FD − dS) | label |
|---|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.0149101 | 0.0138201 | 0.0177210 | +0.0028109 | −0.0039009 | +0.0095188 | COMPOUND |
| 0.02 | 2 | 0.5067572 | 0.5075190 | 0.5095755 | +0.0028183 | −0.0020565 | +0.0076710 | COMPOUND |
| 0.01 | 1 | 0.0149101 | 0.0169060 | 0.0180808 | +0.0031707 | −0.0011748 | +0.0034636 | COMPOUND |
| 0.01 | 2 | 0.5067572 | 0.5094126 | 0.5099760 | +0.0032188 | −0.0005634 | +0.0015519 | AMBIGUOUS |
| 0.005 | 1 | 0.0149101 | 0.0139348 | 0.0142247 | −0.0006854 | −0.0002899 | −0.0143925 | REDISCRETIZATION_DOMINANT |
| 0.005 | 2 | 0.5067572 | 0.5059286 | 0.5060719 | −0.0006854 | −0.0001433 | −0.0084165 | REDISCRETIZATION_DOMINANT |

Machine-verified sub-findings (each independently controlled):

1. **Reconstruction and reproduction are exact**: my closed-form per-point
   measure and per-point gradient reproduce the released package to
   ~1e-15 on every node, and all three baseline meshes reproduce the pinned
   audit artifacts bit-exactly (values, gradients, and the fresh ±h values).
2. **The released formula is internally consistent and correctly read**
   (G4/G5): `released − dS = −(QE + boundary flux)` holds to ~4e-16, where
   QE is the finite-node non-cancellation of d_s(m·a) and the boundary flux is
   negligible (2e-7…7e-7, erf-suppressed edges). The released-vs-transported
   gap is a discrete quadrature discrepancy of the transport specification,
   not a formula bug.
3. **qb has the fold-jump fingerprint**: the a.e. θ-derivative integrand is
   discontinuous at the moving folds (jump 2·∂D/∂θ_k/|B|, k-independent since
   3u*² = 1). Measured qb is component-independent to <5e-7 at every ds, and
   the controlled A-object shows the same law: biases +1.12e-2, +6.08e-4,
   −5.19e-4 at n = 512/2048/8192, component gaps equal to ~2e-9 — an
   O(h_sample)·(panel phase) error with erratic sign, absent in the value
   quadrature (continuous integrand; A-value gap ≤ 1e-5).
4. **rd is systematic node movement, not noise**: fresh continuations move
   nodes smoothly (drift ≤ 1.4e-4 in u, counts and Σds unchanged), the
   fresh-vs-transported value gap is only ±1e-6, and its θ-slope equals rd
   (e.g. ds=0.005, k=1: (−1.43e-6 − 1.45e-6)/2e-4 = −0.0144 = rd). The
   continuation re-anchors the sampling phase as θ changes; the phase
   matters only through the same fold discontinuity.
5. **Differentiability of each well-specified object is established**
   (G3): central FD == one-sided FD == AD to ≤1e-9 on all transported
   objects at all tested steps; zero kink straddles (min|λ| = 0.0069 vs fold
   motion ≤ 2.9e-4). The fresh-mesh object's one-sided FDs differ by
   1.5–2.4e-4 at h = 1e-4 — recorded; the returned-sum instability is a
   property of the re-discretized object, not of FD noise.

Bounded interpretation (no cause claimed beyond the controlled evidence):
the audit's ds-unstable "released gradient vs FD of the returned sum"
discrepancy is the derivative-level manifestation of the fold discontinuity
— every finite sampling phase of the a.e. derivative (fixed nodes, fixed-u
vs normal transport, continuation-anchored nodes) commits O(sample
spacing)·jump errors whose signs vary with the phase, while value-level
quadratures stay accurate. The three scenarios A/B/C are all live, with
relative weights that shift with resolution (labels above).

Recorded package/tool behaviors (negative results, retained): the released
per-point `∇measure` returns NaN at the chart point B = dλ/ds = 0 (u = 0,
measure value 0 there); ForwardDiff's `abs(0)` convention is the +1
one-sided branch; the n=8192 fixed A-grid transits folds at h = 1e-3.

Next discriminating check: predict rd analytically by modeling the fresh
continuation as arclength-anchored transport (nodes at fixed arclength from
the moving start root) and testing whether rd equals that transport law's
own boundary-flux + QE term — unifying rd with the same verified identity;
and measure the |qb| envelope across more ds values to test the
O(h_sample)·phase law directly.
