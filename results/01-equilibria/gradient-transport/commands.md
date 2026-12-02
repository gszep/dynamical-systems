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
| 13 | transport_checks.jl --mode assess (original predeclared semantics) | ~18 s wall (execution 3.12 s) | 1 | **predeclared verdict: INCONCLUSIVE_OR_FAILED** — all 8 prereqs green; labels k=1: COMPOUND/COMPOUND/REDISCRETIZATION_DOMINANT; k=2: COMPOUND/AMBIGUOUS/REDISCRETIZATION_DOMINANT (see Results) |
| 14 | smoke: reference rerun to temp dir + field-by-field diff vs committed artifact | ~17 s | 0 | all fields IDENTICAL (deterministic reproduction) |
| 15 | **2026-12-03 corrective pass**: parse checks (Meta.parseall) on TransportChecks.jl / transport_checks.jl / transport_tests.jl + pure-logic probe of the new predicates (module load only; NO experiment data, no continuations, no FD; the historical 217-test result was not rerun) | <1 s + ~8 s | 0 | PARSE OK ×3; ranking counterexample, reviewed-status pin, gate/one-sided-enforcement predicates ALL PASS; historical audit-gap identity max residual = 0.0 |
| 16 | transport_checks.jl --mode assess (REVIEWED semantics; reads stored artifacts only, no new numerical data; emits the NEW filename reviewed-verdict.toml) | ~10 s | 1 | reviewed-verdict.toml: status INCONCLUSIVE_OR_FAILED, causal_attribution incomplete, diagnostic_consistency_ok true (all 8 prereqs green incl. one-sided enforcement on stored records); ranking counterexample recorded; G2 amendment labeled post-reference/data-informed with the original criterion's failed outcome retained; missing normal-transport control recorded. Historical verdict.toml and failure-assess.toml untouched. |

## Corrective pass note (2026-12-03, Astra static review)

The review found reporting/acceptance defects in the post-run claims above.
No new experiment, transport scheme, fresh continuation, sweep, or numerical
data was produced in the corrective pass; all raw measurements and the
original verdict/failure records are preserved untouched as historical
evidence. Corrections applied (details in the README "Corrections"):
causal-claim weakening (rd is a difference of already-measured derivatives;
the fold discontinuity is a candidate, not a proven sole cause or a generic
O(spacing) law); numeric corrections (qb component gaps 7.37e-6 / 4.81e-5 /
5.06e-8 by ds; A-bias component gaps 1.30e-7 / 4.76e-9 / 2.34e-9 by n;
transported-object central-vs-AD ≤1.13e-9 with one-sided gaps up to
3.22e-6); attribution semantics (audit_gap = rs − rd exactly, qb cancels;
ranking is descriptive only; the reviewed assessment can never emit
scientific DISCRIMINATED from ranking and preserves INCONCLUSIVE_OR_FAILED
with a nonzero exit); one-sided suspect enforcement in generation and
assessment with focused negative predicate tests added; G2 amendment
relabeled post-reference/data-informed; 'not a formula bug' and
'differentiability established' claims withdrawn with the missing
normal-transport same-object FD control explicitly retained. The historical
217-test result stands until owner verification (not rerun here).

## Measured outcome (2026-12-02/03 UTC, all on the pinned runtime; corrected 2026-12-03)

Per the predeclared rules the overall verdict is **INCONCLUSIVE_OR_FAILED**:
no single candidate mechanism dominates at every tested mesh resolution, so
no single cause is claimed. The reviewed assessment (2026-12-03,
`reviewed-verdict.toml`) additionally records that causal attribution is
incomplete for a structural reason: audit_gap = rs − rd exactly (qb cancels),
so magnitude ranking cannot attribute the gap. Historical predeclared
decomposition table (descriptive magnitudes only; tol = 1e-8 + 1e-3|continuum|):

| ds | k | continuum | released ∇measure | dS (transported AD) | qb (fixed-mesh bias, descriptive) | rs (released − dS) | rd (fresh FD − dS) | magnitude rank (historical) |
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
2. **Formula reading and algebra (G4/G5; NOT a semantics validation)**:
   my analytic reconstruction matches the released per-point gradient to
   ~1.6e-15 on every node, and `released − dS = −(QE + boundary flux)`
   holds to ~4e-16 GIVEN that reading of the released formula (QE =
   finite-node non-cancellation of d_s(m·a); boundary flux 2e-7…7e-7,
   erf-suppressed edges). This establishes formula reading and scalar-chart
   algebra only; no perturbed normal-transport same-object FD control was
   performed, so no claim is made about the released formula's semantics
   or correctness as a derivative.
3. **qb descriptive magnitudes**: qb component gaps |qb₁−qb₂| are 7.37e-6
   (ds=0.02), 4.81e-5 (ds=0.01), 5.06e-8 (ds=0.005); the controlled A-object
   shows biases +1.12e-2, +6.08e-4, −5.19e-4 at n = 512/2048/8192 with
   bias component gaps 1.30e-7, 4.76e-9, 2.34e-9. These near-equal
   component gaps and phase-erratic signs are CONSISTENT WITH the candidate
   fold-discontinuity mechanism (a jump of the a.e. θ-derivative integrand
   at the moving folds); they do not prove it, and no generic O(spacing)
   law is established. Value-level quadrature stays accurate (A-value gap
   ≤ 1e-5).
4. **rd descriptive consistency (not a movement-law claim)**: rd is a
   difference of already-measured derivatives (fresh-mesh central FD minus
   transported-mesh AD). The fresh-vs-transported value differences (±1e-6
   at h*=1e-4) have central-difference slopes equal to rd to roundoff (e.g.
   ds=0.005, k=1: (−1.43e-6 − 1.45e-6)/2e-4 = −0.0144) — the same
   measurements rearranged, not independent evidence. Node drift records
   (≤ 1.4e-4 in u, counts and Σds unchanged) are consistent with smooth
   movement but do not prove a specific re-anchoring law or the absence of
   noise.
5. **Route consistency at tested steps (G3; diagnostic, not a
   differentiability proof)**: on the transported objects, central FD
   matches AD to ≤1.13e-9 and one-sided gaps at the smallest tested step
   (h=1e-6) reach 3.22e-6 — all within the predeclared 3×budget, zero kink
   straddles (min|λ| = 0.0069 vs fold motion ≤ 2.9e-4). The fresh-mesh
   object's one-sided FDs differ by 1.5–2.4e-4 at h = 1e-4 (recorded).
   Consistency of differentiation routes at the tested steps is diagnostic
   evidence only; differentiability is not claimed.

Bounded interpretation (corrected 2026-12-03; no cause claimed beyond the
controlled evidence): the audit gap satisfies audit_gap = rs − rd exactly —
qb cancels and is not part of it — so the magnitude table above is
descriptive only and cannot causally attribute the gap (a ranking
counterexample with large qb and released = fresh, where the audit gap is
exactly zero, is recorded in reviewed-verdict.toml). The fold discontinuity
of the a.e. θ-derivative integrand is a CANDIDATE mechanism consistent with
the component-near-equality and phase-erratic signs of the recorded gaps; it
is not a proven sole cause. Causal attribution remains incomplete (see
reviewed-verdict.toml and the README "Corrections").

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
