# Gradient-transport diagnostics: recorded design and reviewed outcome

**Outcome (2026-12-03, post-run; corrected 2026-12-03 after the Astra static
review — see "Corrections"):** the reviewed assessment
(`reviewed-verdict.toml`) reports **INCONCLUSIVE_OR_FAILED** with causal
attribution incomplete. Diagnostic consistency is green (bit-exact pinned
reproduction; at the reported smallest retained transport steps, central FD
matches AD to ≤1.13e-9 and one-sided gaps stay within their recorded budgets,
max 3.22e-6, none flagged; algebraic
identities exact to ~1e-15), but no mechanism is established: audit_gap =
rs − rd exactly (qb cancels), magnitude ranking is descriptive only, and
the perturbed normal-transport same-object FD control was never performed.
The original predeclared verdict (labels from magnitude ranking) is
preserved in `verdict.toml` as historical evidence. Measured details are in
`commands.md` ("Measured outcome", corrected).

Initial authoring provenance: owner OpenCode session `ses_eb033f163ffevGQoqZJbp7OB85` (Paseo parent
`92faf50a-40a6-45d1-af0b-20718405c76f`). Builder session:
`ses_dc8a31413ffed36rCDghPDxod5`, branch `experiments/gradient-transport`,
starting from `29c19ab`. The builder's ownership was limited to this experiment's
new source/results files; the owner integrated and reviewed them. Current status
is in the repository-root `EXPERIMENTS.md`. The legacy runtime binding above is
historical provenance only; active ownership and any future delegation use native
OpenCode sessions. It is not an instruction to reconnect retired services.

## Question (bounded, single sample)

Audit v2 (`../gradient-audit-v2/`) measured, at theta=(1,-1), window
p in [-2,2], that the released `BifurcationInference.∇measure` and the central
finite difference of the package's returned finite branch sum disagree per mesh
(component 2: -0.0097 / -0.0021 / +0.0083 at ds = 0.02/0.01/0.005, tolerance
5.1e-4), and that the FD of the returned sum is ds-unstable even at fixed
state counts. The audit explicitly did **not** identify a mechanism. This
experiment compares three possible contributors on one recorded sample:

* **(A) fixed-quadrature differentiation** — differentiating a fixed-node,
  fixed-weight quadrature of the exact equilibrium-curve integrand is
  internally inconsistent (AD != FD on identical nodes/weights), or its
  derivative is biased away from the continuum derivative at these resolutions;
* **(B) transport convention and finite quadrature** — compare the specified
  material sum with frozen/recomputed weights, the normal-formula reading and
  tangential-divergence terms. Direct differentiation of a perturbed normal-
  transport finite object was not performed;
* **(C) re-discretization** — fresh continuation meshes at perturbed theta do
  not coincide with the smoothly transported baseline mesh, and the difference
  of their derivatives is recorded without identifying its algorithmic cause.

## Pinned runtime (no setup, no writes to shared state)

* Julia 1.10.11 read-only binary
  `/Users/gszep/Documents/repos/dynamical-systems-research-20261019/.tools/julia-1.10.11/bin/julia`
  (same binary family as the audit; `--version` checked before runs).
* Depot (read-only use): `/Users/gszep/Documents/repos/dynamical-systems-exp01/.julia-depot`,
  selected via explicit `JULIA_DEPOT_PATH`. Project/Manifest: the committed
  `experiments/01-equilibria/pkgenv` (BifurcationInference v0.1.4 registered
  tree-hash `edd1bc8...`, KrylovKit 0.7.1 pin) — unmodified.
* `experiments/01-equilibria/cache_only.jl` is preloaded (`-L`) on every
  invocation: any precompilation cache miss aborts the run instead of writing
  to the shared depot. `JULIA_NUM_THREADS=OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=1`,
  `JULIA_PKG_PRECOMPILE_AUTO=0`, `--startup-file=no`. One foreground numerical
  process at a time, tool-supervised, <= 300 s per command; no background OS
  jobs, no schedules, no delegates. Queue/setup/execution/total timings are
  recorded per command in `commands.md` and in each artifact
  (`execution_seconds_since_imports`).
* Hardware (recorded 2026-12-03): Intel(R) Core(TM) i7-8700B CPU @ 3.20GHz,
  12 logical CPUs, x86_64-apple-darwin (same host as the pinned audit runtime).

## Recorded sample and budgets (bounded)

* theta0 = (1,-1), physical window p in [-2,2] (erf window, beta=10, exactly
  the released `window_function`), seed 20261019, model `F = p + u theta1 + u^3 theta2`.
* Meshes: ds in {0.02, 0.01, 0.005} (owner-bounded subset of the audit's four;
  ds=0.0025 excluded from new computation, its pinned artifacts remain
  untouched and are not reinterpreted).
* FD steps: h in {1e-3, 1e-4, 1e-5, 1e-6}, central plus one-sided
  (forward/backward) on every object at every step.
* Fixed-reference quadrature refinement: n in {512, 2048, 8192} (Simpson).
* Fresh-continuation re-runs: only ds in {0.005, 0.02}, only h* = 1e-4
  (inside every pinned FD plateau), 4 continuations each. No old sweep is
  blindly re-run; pinned sweep values are the primary FD_fresh reference and
  re-runs only validate reproduction and record node drift.
* Stop-and-report rule: if discrimination needs more than the above, the
  outcome is INCONCLUSIVE with the exact missing measurement named.

## Objects (exact definitions; weight rules labeled)

Per-point released measure on the scalar chart (validated to <=2.2e-16 against
the package in audit v2 `reference.toml`):

    m(z, theta) = w_erf(z.p) * 2|B| / (2|B| + |sinh(2D)|)
    D = theta1 + 3 theta2 u^2,  nu = sqrt(1+D^2),  B = dlambda/ds = 6 theta2 u / nu

Mesh M0(ds) = the actual released `deflationContinuation` nodes at theta0
(fresh roots, seed 20261019, identical call path to audit v2 `package_value`),
with the **stored predictor-step arclength weights** `ds_i = norm(tau)*|state.ds|`
(Structures.jl:49-51) preserved verbatim — these are NOT chord lengths.

1. **A_erf** — fixed uniform Simpson nodes/weights on the fixed u-range
   [-4,4] (erf tail beyond the window is exactly zero at double precision;
   recorded), integrand `m * nu` evaluated on the exact curve. Identical
   nodes, integrand and weights for theta0, theta0+-h. Endpoint accounting is
   labeled: the hard physical-window variant (moving window-edge roots,
   Leibniz boundary terms) is computed separately and both are recorded; the
   audit's pinned endpoint terms (1.7e-7, 4.0e-7) are reproduced as a check.
2. **S_frozen(theta)** = sum_i m(z(u_i,theta)) * ds_i  — nodes transported
   smoothly on the equilibrium family at fixed reference coordinate u_i
   (z(u,theta) = (u, -theta1 u - theta2 u^3)); weights FROZEN at the stored
   baseline predictor-step values (weight rule: `frozen-stored`).
3. **S_recomp(theta)** = sum_i m(z(u_i,theta)) * ds_i * nu(u_i,theta)/nu(u_i,theta0)
   — same transported nodes, weights recomputed by the analytic local
   arclength rule on the family (weight rule: `recomputed-nu-ratio`; at
   theta0 it reproduces the stored weights exactly; this is our rule, not a
   package rule — the package never transports).
4. **Fresh(theta)** = released `measure` on a freshly recomputed continuation
   mesh at theta (the audit's FD object).

Transported nodes stay exactly on the curve: `F(z(u_i,theta),theta) = 0` is
asserted (residual <= 1e-14). Topology, point order/count, endpoints, bifurcation
flags, node drift, weights, min|lambda| at theta0 and theta0+-h are recorded for
every object and every perturbed sample.

Differentiability evidence requires BOTH central and one-sided records at
every tested step (owner guard): ForwardDiff's `abs(0)` convention is the
POSITIVE one-sided branch (measured in `transport_tests.jl`), so at a node
exactly on a measure kink AD disagrees with the symmetric central FD by half
the kink jump — agreement or disagreement of any single route never
establishes differentiability, and the released per-point `∇measure` returns
NaN at the `B = dλ/ds = 0` point (u=0) of this chart even though the measure
value there is 0 (recorded package behavior; real continuation meshes in the
audit had no node exactly there).

## Analytic decomposition (scalar chart, parent-verified identity)

With b = u^(2k-1), the fixed-u (material) velocity is U = (0,-b), the
min-norm (normal) deformation is V = -b (D,1)/(1+D^2), and U - V = a*tau with
tau = (1,-D)/nu, a = b D / nu. The released per-point gradient is
`normal_k = minnorm_k + m * region_k` where
`minnorm_k = m_theta - b (D m_u + m_p)/nu^2` (released adjoint term) and
`region_k = tau' (dV_k/dz) tau` (released weight term). The material per-node
derivative of S_recomp is `material_k = m_theta|_u + m * dln nu/dtheta_k`.
Pointwise identity (asserted per node, gate G5):
`material_k - normal_k = d_s(m a)`. Consequently, up to the discrete
non-cancellation QE,

    released - d S_recomp/dtheta = -( boundary flux [m a] + QE ),
    QE = sum_i d_s(m a)_i ds_i - [m a]_{first}^{last},

a finite-node quadrature discrepancy that must be distinguished from adaptive
node movement. `min|lambda|`, bifurcation flags and left/right (one-sided)
derivatives are recorded for suspect nodes at every tested step: central FD
agreeing with AD's `abs(0)` convention alone does not establish
differentiability (owner guard). Equal counts, equal endpoints or matched
values alone never imply matched derivatives.

## Diagnostic gates and the recorded post-reference amendment

* **G0 exact reconstruction**: per ds, max_i |m(z_i,theta0) - BI.measure(z_i)| <= 1e-12
  and |sum_i m(z_i) ds_i - BI.measure(branches)| <= 1e-10 * |value| (stored
  points); family-projection variant (nodes projected onto the exact curve)
  <= 1e-9 relative, with max |z_i.p - p_curve(u_i)| recorded. G0 failure:
  STOP, outcome INCONCLUSIVE.
* **G1 pinned reproduction**: recomputed baseline value and released gradient
  per ds must equal the committed `gradient-audit-v2/sweep-$ds.toml` values
  (exact equality recorded; near-equality is reported, not assumed).
* **G2 A-control**: A_erf at n=8192: FD must plateau over the three smallest h
  within the FD budget (truncation difference + 10x arithmetic roundoff
  proxy), |FD - AD| within the same budget — this self-consistency is the
  **prerequisite**. The A-object's |AD - c_continuum| is additionally checked
  against tol(c) with tol = 1e-8 + 1e-3|c| and recorded as
  `a_not_mechanism`: passing it means fixed-quadrature differentiation is NOT
  the audit mechanism (negative result for A); a measured gap is the
  scenario-A evidence itself (see the amendment note below), not a gate
  failure. Self-consistency failure alone: INCONCLUSIVE overall.

  **Post-reference amendment (2026-12-03, data-informed — made after the
  first reference run had produced data, before transport/fresh/assess;
  relabeled 2026-12-03 after review)**: the first reference run showed the
  A-object is self-consistent (AD==FD, gap ~1.5e-9) but its AD sits ~5.19e-4
  from the continuum in BOTH components, with A-bias component gaps of
  1.30e-7 (n=512), 4.76e-9 (n=2048) and 2.34e-9 (n=8192), and erratic sign
  across refinements (+1.12e-2, +6.08e-4, −5.19e-4 at n = 512/2048/8192).
  This is CONSISTENT WITH a candidate mechanism — a jump discontinuity of
  the a.e. theta-derivative integrand at the moving folds (jump height
  2·∂D/∂θ_k/|B|, k-independent because ∂D/∂θ₁ = 1 = 3u*²) making every
  fixed-node quadrature of the derivative phase-sensitive — but it is not
  proof of that mechanism, and no generic O(spacing) law is established.
  The G2 *prerequisite* was rescoped to self-consistency only; the original
  continuum-agreement criterion and its FAILED outcome are retained
  (a_not_mechanism = false, ad_vs_continuum_ok = false at n=8192). Because
  this rescoping happened after reference data existed, it is
  post-reference and data-informed, not pre-registered. The bias itself is
  recorded per refinement (`scenario_A_object_bias_by_n`).
* **G3 transport self-consistency**: per (ds, object in {S_frozen, S_recomp}, k):
  FD plateau over the three smallest h within budget and |FD - AD| within
  budget. One-sided forward/backward differences recorded at every step; if
  |fwd - bwd| at the smallest h exceeds 3x the central-vs-AD budget, the
  object is flagged nondifferentiability-suspect at that step scale and
  central-AD agreement is NOT counted as derivative evidence there.
  Kink-straddle exclusion (predeclared): a node whose fold distance is inside
  the fold's own h-motion window is flagged per step; flagged steps are
  excluded from plateau gates with the reason recorded, never silently.
* **G4 released-formula reading**: per-point analytic `normal_k` must match
  `BI.∇measure` per stored node within 1e-9 (1+|value|) and the branch sum
  within 1e-9 relative. Failure: my reading of the released formula is wrong;
  INCONCLUSIVE.
* **G5 identity**: per non-suspect node, |material - normal - d_s(m a)| <= 1e-9
  (1 + scale). Failure: INCONCLUSIVE for the decomposition.
* **G6 continuum cross-read**: recomputed continuum reference must match the
  pinned audit reference rows (n=8192, h=1e-4, both truncation variants)
  within 1e-9.

## Historical descriptive magnitude labels (not causal attribution)

> **HISTORICAL (2026-12-03 review):** the audit gap satisfies
> audit_gap = rs − rd exactly — qb cancels and is not part of it — so the
> ranking below can only describe magnitudes; it cannot causally attribute
> the gap (see `ranking_counterexample` in reviewed-verdict.toml and the
> regression tests in transport_tests.jl). The reviewed assessment therefore
> never emits a scientific DISCRIMINATED verdict from these labels. The
> scheme is retained verbatim below for comparability with the original
> verdict.toml.

For each (ds, k) with continuum reference c and tol(c):

    dS  = AD(S_recomp)                      (transported-mesh derivative)
    qb  = dS - c                            (fixed-mesh quadrature bias)
    rs  = released - dS                     (released-semantics gap; predicted
                                             = -(boundary flux + QE))
    rd  = FD_fresh(h*=1e-4) - dS            (re-discretization gap)
    audit_gap = released - FD_fresh = rs - rd   (identity, sanity-checked)

Labels (mutually exclusive, per (ds,k)):

* `QUADRATURE_BIAS_DOMINANT` — |qb| > 5 tol and |qb| >= 5 max(|rs|,|rd|);
* `REDISCRETIZATION_DOMINANT` — |rd| > 5 tol and |rd| >= 5 max(|qb|,|rs|);
* `RELEASED_SEMANTICS_DOMINANT` — |rs| > 5 tol and |rs| >= 5 max(|qb|,|rd|);
* `COMPOUND` — the two largest of {|qb|,|rs|,|rd|} are within a factor 5 of
  each other and both > 5 tol (no single dominant cause is then claimed);
* `NO_GAP` — all three <= 5 tol (contradicts the pinned audit; reported as
  INCONCLUSIVE with the contradiction stated).

Overall verdict: `DISCRIMINATED` only if G0-G6 hold and, for both components,
the per-ds labels are unambiguous (no COMPOUND/NO_GAP) and the pattern across
ds is consistent (a single label for all ds, or a monotone ds-trend stated
explicitly). Any prereq failure, COMPOUND, NO_GAP, or mixed pattern:
`INCONCLUSIVE_OR_FAILED` with the exact blocking evidence. Negative outcomes
are recorded as results, never retried into green; no tolerance is widened by
any observed mismatch.

## Artifacts

* `commands.md` — every actual invocation, wall time, exit status.
* `reference.toml` — A-object AD/FD/one-sided, continuum recompute + pinned
  cross-reads, endpoint accounting.
* `mesh-ds-{0.02,0.01,0.005}.toml` — full baseline meshes (u, p, stored ds,
  bif flags, endpoints, counts) + reconstruction gates + released gradient
  reproduction.
* `transport-ds-$ds.toml` — S_frozen/S_recomp FD/AD/one-sided, per-node
  lambda/kink records, analytic decomposition, QE and boundary flux.
* `fresh-ds-{0.005,0.02}.toml` — fresh continuations at h*=1e-4, pinned-value
  reproduction, node-drift and topology records.
* `verdict.toml` — ORIGINAL predeclared-gate evaluation (historical,
  preserved untouched; its labels are descriptive magnitude rankings, not
  causal attributions).
* `reviewed-verdict.toml` — reviewed (2026-12-03) assessment: separate
  diagnostic-consistency and causal-attribution blocks, audit-gap identity,
  ranking counterexample, G2 amendment record, explicitly missing controls.

Upstream sources, `gradient-audit-v2/`, root files and all old evidence are
read-only for this experiment; nothing outside this directory and the three
new experiment files is modified.

## Corrections (2026-12-03, after the Astra static review)

The review found reporting/acceptance defects in my post-run claims. All raw
measurements, the original `verdict.toml` and `failure-assess.toml` are
preserved untouched as historical evidence; the corrections below are applied
to the reporting documents and the assessment code. No new experiment,
numerical data, transport scheme, or causal classifier was introduced.

1. **Causal-claim corrections.** rd is a difference of already-measured
   derivatives (fresh-mesh central FD minus transported-mesh AD); the
   fresh-vs-transported value-gap slope is the same data rearranged — a
   descriptive consistency, not proof of a specific node-movement
   ("re-anchoring") law or of the absence of noise. The fold discontinuity
   of the a.e. theta-derivative integrand is a CANDIDATE mechanism
   consistent with the recorded component-near-equality and phase-erratic
   signs — not a proven sole cause and not a generic O(spacing) law.
2. **Numeric corrections (actual measured values).**
   * qb component gaps |qb₁−qb₂|: 7.37e-6 (ds=0.02), 4.81e-5 (ds=0.01),
     5.06e-8 (ds=0.005). The earlier "<5e-7 at each ds" was wrong; only
     ds=0.005 is below 5e-7.
   * A-object bias component gaps: 1.30e-7 (n=512), 4.76e-9 (n=2048),
     2.34e-9 (n=8192). The earlier "~2e-9 at all n" was wrong.
   * Transported objects at the smallest tested step (h=1e-6): central FD
     vs AD ≤1.13e-9; one-sided gaps reach 3.22e-6 (all within the
     predeclared 3×budget; none flagged). The earlier "all routes ≤1e-9"
     was wrong on both counts.
3. **Attribution semantics.** audit_gap = rs − rd exactly; qb cancels.
   Magnitude ranking of qb/rs/rd cannot causally attribute the audit gap.
   The original labels/verdict are retained as historical descriptive
   magnitudes; the reviewed assessment (`reviewed-verdict.toml`, new
   filename) preserves INCONCLUSIVE_OR_FAILED and a nonzero exit for the
   incomplete attribution, separates diagnostic consistency from an
   established mechanism, records a ranking counterexample (large qb with
   released = fresh ⇒ audit gap exactly zero), and cannot emit a scientific
   DISCRIMINATED verdict from magnitude ranking.
4. **One-sided enforcement.** The one-sided suspect flag is now enforced in
   the generation gate (`gate_ok_effective`) and in the assessment of
   stored records (`onesided_suspect_effective`: a missing flag/gap or a
   non-finite value counts as suspect). Thresholds unchanged (3×budget).
   All historical records carry suspect=false, so no historical gate outcome
   changes. Focused negative predicate tests were added to
   transport_tests.jl (not rerun by the builder; historical 217-test result
   stands until owner verification).
5. **Missing control retained.** No perturbed NORMAL-transport same-object
   FD control was performed. G4/G5 establish formula reading and algebra
   only; the earlier "not a formula bug" and "differentiability
   established" claims are withdrawn. The control is explicitly recorded as
   missing in `reviewed-verdict.toml` (`missing_controls`).
6. **G2 amendment relabeled.** The G2 rescoping was post-reference and
   data-informed (not pre-registered); the original continuum-agreement
   criterion and its failed outcome are retained separately; the earlier
   "no gate weakened / preregistered unchanged" assertions are withdrawn.
