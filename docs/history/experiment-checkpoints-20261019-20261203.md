# Historical experiment checkpoints: October 19–December 3, 2026

> Archived chronology, not current instructions or task status. Use
> [the active checkpoint](../../EXPERIMENTS.md). Old “pending”, worker, timing and
> validation statements below describe their recorded moment; later corrections
> and failed/inconclusive evidence must not be discarded.

## Completed December 3 review provenance

The bounded transport follow-up and its corrections were integrated through PR #1
into default `research/landscape-discovery`, merge `18e6da2`, on December 3. The
scientific result stayed INCONCLUSIVE_OR_FAILED; this is not an active assignment.

- Owner: OpenCode `ses_eb033f163ffevGQoqZJbp7OB85`, Paseo
  `92faf50a-40a6-45d1-af0b-20718405c76f`.
- Builder: direct child `672a5232-9411-4007-ac66-dfe014286b8b`, session
  `ses_dc8a31413ffed36rCDghPDxod5`, `lunaroute/glm-5.3-background`, isolated
  `../dynamical-systems-gradient-transport` / `experiments/gradient-transport`.
  Initial `26a8d82` and corrective `f18c961` became `2b2ec12` / `83cf11a` in the
  integration branch. Its source/results ownership covered experiment-01 transport
  files. Work is complete; do not restart its measurements or corrective pass.
- Conceptual reviewer: direct child `9b08e001-807b-4f33-aa3d-cf4d1daff311`, session
  `ses_dc8a12a6affefI8Dug14BtIJ1F`, same background model. Its read-only review
  returned with explicit algebraic corrections; it ran no numerical checks.
- Final static reviewer: direct child `373d2cc6-cfc0-48b7-955b-fbed4962bb62`, session
  `ses_dc84f3051ffeCQxAqT1QjhzIsm`, `openai/gpt-6-astra`. Its review of the
  implementation and attribution claims is complete. No further work is assigned.

These helpers were direct children of the same owner, not replacement managers.
Their completion notifications drove integration; no helper is active on the
December 4 maintenance round.

## Gradient transport follow-up (2026-12-03)

The user's **Proceed** authorizes the next discriminating experiment from the
previous result: separate fixed-reference quadrature, transported-node finite
sums, and fresh continuation meshes. Prior negative results and thresholds remain
unchanged. No upstream source changes, package upgrades, schedules or remote GPU
runs are part of this follow-up.

Owner remains OpenCode `ses_eb033f163ffevGQoqZJbp7OB85`, verified Paseo agent
`92faf50a-40a6-45d1-af0b-20718405c76f`. At recovery the working tree was clean,
remote feature branch matched `29c19ab`, and PR #1 was open/draft/unmerged.
No old numerical jobs were running.

Two direct Paseo children use the verified `lunaroute/glm-5.3-background` lane;
parentage was checked against the owner's actual session binding:

- Builder `672a5232-9411-4007-ac66-dfe014286b8b`, session
  `ses_dc8a31413ffed36rCDghPDxod5`: owns new transport experiment files/results in
  `../dynamical-systems-gradient-transport`, branch `experiments/gradient-transport`.
- Read-only reviewer `9b08e001-807b-4f33-aa3d-cf4d1daff311`, session
  `ses_dc8a12a6affefI8Dug14BtIJ1F`: independently checks the mathematical objects
  and which comparisons can identify a cause; no numerical runs or file changes.

Initial budget is one Julia/BLAS/OpenMP thread and one numerical process, bounded
to 300 seconds per command, using the existing pinned runtime/package cache.
The builder must reconstruct the released measure exactly at the baseline before
interpreting any transport comparison; label every derivative's nodes, weights,
endpoint motion and integrand. Positive attribution requires matched-object
comparisons and component-wise finite-difference evidence, not just equal point
counts. The owner will integrate and independently validate returned work.

The first conceptual review was **not accepted as written**: it confused the
normal region term with a parameter derivative, double-counted tangential boundary
flux, and incorrectly equated material and normal finite sums. It also asserted
quadrature nonconvergence without evidence. A focused correction was requested
from the same reviewer. The owner independently derived the corrected identities
and ran four stdlib geometry controls (`transport_identity_tests.py`), all passing.
These controls do not validate the package-specific gradient. The implementation
task remains active; no new attribution or numerical gate result is recorded yet.

The reviewer subsequently retracted those errors and returned a corrected
normal/material/boundary decomposition consistent with the owner's controls.
No generic O(ds) attribution is adopted. A fifth independent scalar-integrand
control now demonstrates distinct one-sided derivatives at a fixed fold sample
despite central FD tending to zero; all five controls pass. This is not evidence
that actual continuation keeps its fold nodes fixed. Package-specific results
remain pending.

## Final experiment-round status (2026-10-21)

All linked builder and report tasks have returned; no numerical job or overnight
heartbeat remains active. This round is complete **as experiments**, not as a
successful end-to-end inference extension. Draft PR #1 remains unmerged.

| Experiment | Independent evidence | Scientific status |
|---|---|---|
| Equilibria | 184 probe tests; 21 audit-unit tests; assessment raw exit 1 | Tiny upstream package run reproduced. Released measure-gradient gate remains FAILED/INCONCLUSIVE; do not call it validated. |
| Cycles | 223 tests; 10 accepted smoke scenarios | Accepted Stuart-Landau/Van der Pol baseline, not general cycle inference. |
| Patterns | 224 tests; explicit smoke gates pass | Accepted restricted 1D stationary-branch baseline; no localized-state discovery, full atlas, or PDE inference. |

Receipts: `results/validation/accepted-cycles.toml`,
`accepted-patterns.toml`, `equilibrium-audit-v2.toml` (same directory).
Synthesis: `reports/Experiment results.md`. Historical failed runs remain retained.

Final PDE source `635b0e8` passed tests and smoke; the console-only timing-label
correction `50c0ffa` passed a further smoke run. Numerical libraries/tests were
unchanged by that print-label edit. Timings are supervisor wall measurements,
not comparative benchmarks; no CI, GPU, browser, Lean or language-rank evidence
is claimed. `artemis` was not accessed.

The remaining scientific questions are: isolate returned-sum gradient sensitivity
to moving continuation meshes; cross-check cycles against an independent library;
seek localized PDE branches and investigate dealiasing/N256 stagnation. These are
next discriminating experiments, not pending hidden jobs. No user-only approval
blocker, deployment or merge action is assumed.

## Latest recovery status (2026-10-20 23:57 JST)

The user's **Continue** authorizes completing the existing experiments. The
scheduled overnight window expired; its heartbeat `17a3bc89` has been deleted.
Queued heartbeat messages are not evidence of work performed during the gap.
No detached Julia/experiment-runner processes remained at recovery.

- **Equilibria:** Astra hit a usage limit, leaving uncommitted audit source and
  already-computed sweeps in `../dynamical-systems-exp01`. Those files are preserved.
  The SAME child `ses_eab758964ffeJCzR58tBi155La` now resumes on
  `anthropic/claude-opus-5-5` to assess the existing evidence, validate remaining
  failure paths and commit an honest pass/fail/inconclusive result. It must not
  repeat setup or discard completed sweeps. Recovery is now complete: `188436e`
  integrated as `56b3d9d`, and parent independently confirmed 21 audit-unit passes
  plus assessment exit **1**. The released gradient remains **unvalidated**:
  component-2 per-mesh mismatches fail, while mesh-resolution gates remain
  inconclusive. See `results/validation/equilibrium-audit-v2.toml`. This is a
  retained scientific result, not an infrastructure blocker or a passing gate.
- **Cycles:** builder commit `39f0f12` integrated as `684e9b3`; parent rerun
  `20261020T145811.880247Z` confirms **223/223 tests pass**, smoke exit 0 with ten
  accepted scenarios (37.74s tests + 31.61s smoke process wall). The numerical slot
  is free. The discrete rotational-symmetry
  neutral multiplier is not an RK4 convergence observable; the new tests measure
  period/radius/radial-multiplier errors and flow-invariance residual instead.
- **Patterns:** parent independently confirmed 208/208 tests and smoke at
  `86acc61` (30.40s + 18.41s process wall). Limited 1D branch evidence is accepted
  by review, but the existing Lunaroute builder is correcting unsupported N256
  roundoff-floor claims, a diagnostic tolerance applied too broadly, smoke
  acceptance when discoveries are missing, and partial-time labeling.
- Numerical allocation: one process each for equilibrium, PDE and parent cycle
  validation, one Julia/BLAS/OpenMP thread each. No remote access or installs.
- Next: collect these existing tasks, independently rerun final changed suites,
  summarize numerical evidence and limits, update draft PR #1. No merge authority
  is implied. Earlier chronological checkpoints below are superseded where this
  section explicitly differs.

## Authority and objective

On 2026-10-19 the user authorized experiments 1–3 and autonomous overnight work.
The canonical orchestrator is session `ses_eb033f163ffevGQoqZJbp7OB85`.
The research is in commit `5218aef`; implementation starts on
`experiments/overnight-baselines` in the isolated research clone.

The hybrid architecture is an assistant proposal, not a user-imposed language
constraint. We will test a pinned Julia baseline first. No CUDA, browser stack,
Lean theorem or exhaustive landscape coverage is claimed by these experiments.

## Acceptance gates

1. **Equilibria:** pin the original inference source; distinguish original-package
   reproduction from independent mathematical probes. Test normalized versus
   unnormalized measures, distance versus squared-distance objectives, implicit
   gradients versus finite differences, and singular/empty/exact-target cases.
2. **Cycles:** implement an actual phase-fixed periodic-orbit solve with unknown
   period, parameter inference from cycle observations, Floquet stability and an
   analytic reference. Check mesh/time-step convergence and neutral multiplier;
   Hopf detection alone is not completion.
3. **Patterns:** solve and continue nonlinear Swift–Hohenberg stationary states,
   retain unstable branches where possible, distinguish discovery from completeness,
   compare spatial resolutions and symmetry-aware morphology descriptors. A small
   1D atlas is a baseline, not completion of 2D spots/stripes or PDE inference.

## Initial launch state (superseded by checkpoints below)

- Research notes and report were committed and pushed; source-reading limitations
  are disclosed in the report.
- Local host: macOS x86_64, 12 logical CPUs, 64 GiB RAM. Julia is not on PATH.
- Runtime setup completed: official Julia 1.10.11 macOS x86_64 archive verified
  against published SHA-256
  `bdc6f52ee4fdcf13f0d0e2480733742b7eefb7fbfc66c518daca6e19e804f34b`.
  Download/extraction took 18.63 seconds. Binary (ignored, not committed):
  `.tools/julia-1.10.11/bin/julia`; `--version` succeeded.
- Three linked Lunaroute builders were launched. Experiment 1 exclusively owns
  package setup and may run tests; experiments 2–3 are code-only until setup ends.
  Each must commit in its own worktree; the orchestrator integrates and tests.
- An hourly heartbeat was created successfully through the runtime tool:
  `17a3bc89`, eight runs maximum, cron `17 * * * *`, timezone `Asia/Tokyo`.
  First run: 2026-10-20 00:17 JST; expiry: 2026-10-20 08:22 JST.
  Tool target agent: `92faf50a-40a6-45d1-af0b-20718405c76f`.
  This is a wake-up prompt, not evidence that numerical experiments completed.
- Next check: on child completion, inspect focused commits, integrate them into
  `experiments/overnight-baselines`, then run independent suites within the budget.
- `artemis` has not been accessed. No machine or account configuration changes are
  needed for the initial CPU baselines.

## Linked work (do not duplicate)

| Experiment | Canonical child session | Worktree / branch | Initial task |
|---|---|---|---|
| 1 | `ses_eab758964ffeJCzR58tBi155La` | `../dynamical-systems-exp01` / `experiments/equilibria` | Pin upstream, attempt package reproduction, implement objective/gradient probes; setup owner |
| 2 | `ses_eab75894bffeWRbWOtuYsp6WQG` | `../dynamical-systems-exp02` / `experiments/cycles` | Stdlib phase-fixed shooting, cycle inference and numerical Floquet; code only initially |
| 3 | `ses_eab758926ffe1HvejhOsS6e6uO` | `../dynamical-systems-exp03` / `experiments/patterns` | Stdlib nonlinear 1D Swift–Hohenberg continuation and morphology; code only initially |

The code-only hold expires when experiment 1 reports package setup finished or
stopped; it is an orchestration resource constraint, not a request for user approval.
Children notify automatically: do not poll them or duplicate their work. A blocked
upstream package does not block independent analytic cycle/PDE baselines, but it
does block claiming end-to-end reproduction of the original implementation.

## 2026-10-20 early overnight checkpoint

- Draft PR #1 tracks this branch against `research/landscape-discovery`.
- Cycle implementation `fb6f32c` and PDE implementation `8f9f3e0` were received
  and integrated as `125a086` and `48916f5`. Both are **unexecuted**; code volume
  is not completion evidence. Their readmes' expected values remain predictions.
- `scripts/run_experiments.py` provides at most three one-thread processes,
  per-process deadlines, process-group cleanup, invocation-isolated outputs and
  separate queue/setup/process/total timings. Only Python parsing and `--help`
  have been checked; the Julia suites have not yet run.
- Astra static review `ses_eab4d7f9affesKGLN22Kk6LPor` found six concrete defects
  or scope errors. Both existing builders have focused correction tasks, still
  code-only pending the setup-owner completion notification.
- Falsified implementation assumptions: `f(x(T))` is not the exact period
  derivative of fixed-step-count RK4; unnormalized cosine-basis eigenvalues are
  not physical rates; an even/reflection restriction is not a translation
  quotient; an undeflated zero residual alone does not exclude known roots.
- Other pending corrections: invalid Julia outer-constructor `new(...)` call;
  cycle inference final parameters may not match its returned residual after an
  exhausted iteration budget. Regression tests were requested for every finding.
- Next discriminating checks: corrected source commits, then the minimal PDE
  constructor/zero-state spectrum and coarse-mesh cycle sensitivity tests before
  interpreting any larger run. Experiment 1 has not yet returned a completion
  notification; do not infer its setup/reproduction outcome.

## Setup released and first numerical evidence

The preceding setup hold is **superseded by the experiment-1 completion
notification** (`ses_eab758964ffeJCzR58tBi155La`): setup finished in 759 seconds.
The three-process/one-thread-per-process budget now applies to numerical runs.

- Equilibrium commit `4b6fe24` integrated as `024838a`. Original package v0.1.4,
  source `534ee7c`, loaded and executed a tiny 8-iteration `train!` run, according
  to the builder's committed artifacts. This is not reproduction of the paper's
  large-scale experiments. KrylovKit 0.7.1 was pinned within declared compatibility
  to resolve the 0.8 `RecursiveVec` API change; retrying the drifted resolution is
  not useful. No source patch or credential change was needed.
- Parent independently reran standard-library probe tests: **101/101 passed**,
  31.39 seconds process wall time (23.1 seconds inside the testset), exit 0.
  Evidence: `results/validation/initial-equilibria.txt`.
- Measure-normalization and distance-power differences now have numerical probes;
  scientific interpretation is undergoing independent Astra review. Exact-match
  NaN gradients and empty-prediction behavior are explicitly recorded negatives.
- The equilibrium builder is now testing direct finite-difference consistency of
  the released measure gradient and the normalized main-text measure gradient,
  and adding isolated output-directory support. This gate is not yet passed.
- Cycle and PDE builders are still correcting the static findings. Their suites
  may run as soon as those commits return; no additional user approval is needed.

## Equilibrium review qualifications (pending corrections)

The 101 passing tests are real but insufficient to establish all written claims.
The independent review identified the following; the existing equilibrium builder
has been given these findings without restarting setup:

- FHN parameter-Jacobian entries were reshaped in the wrong order; current
  value-only Hopf probes do not cover this derivative. Add all-column FD checks.
- Initial normalization artifacts compare an **unwindowed surrogate**, not the
  exact released erf-windowed objective. Their normalization-only comparison is
  retained, but actual-package count-term sign claims must be qualified/retested.
- The singleton squared-distance objective has derivative zero at exact match;
  its NaN factored gradient is a removable implementation defect, not an objective
  singularity. The unsquared cusp and multi-prediction cases are distinct.
- Paper determinant notation is signed (product of eigenvalues); the proposed
  signed-versus-absolute paper/code discrepancy was false and must be removed.
- Package checks must propagate training/final-loss/dimension failures, not print
  `ALL OK` after catching them. The recorded successful tiny run is still evidence,
  but the command's previous exit status alone is not a reliable regression gate.
- The vendored snapshot must retain its upstream MIT license notice.

Next gradient comparison must include the same windowed integrand and moving
physical-window endpoints, refine quadrature and FD steps, and separately test
the quotient derivative for normalization. A count-matched loss disables the
measure term and cannot establish its derivative correctness.

## Latest reconciliation: first overnight wake-up

Heartbeat `17a3bc89` successfully delivered into the canonical conversation.
Existing children own the three correction/gradient tasks; no duplicate builders
or repeated setup were launched. No additional completion notification or corrected
commit has arrived yet. The next action remains integration and execution of the
returned fixes, not running known-defective earlier implementations.

The setup hold is released, and the only remaining waits are for the existing
workers' focused corrections. No user-only approval blocker exists. Keep the
bounded overnight heartbeat active.

## First cycle/PDE execution round

- Corrected PDE commit `6646621` integrated as `e0c9cec`; first parent suite
  returned **194 pass, 1 fail, 1 error**, exit 1. Smoke returned exit 0, but this
  does not override failing validation. Evidence: `results/validation/initial-patterns.toml`.
- The full-space translation derivative residual was `6.24e-4`, not `<1e-9`;
  determine whether undealiased collocation breaks continuous translation symmetry
  at this resolution or the implementation is wrong. Measure convergence rather
  than blindly weakening the assertion. The other error is a test argument type.
- The PDE smoke found two periodic patterns at each sampled parameter, one fold
  near `r=-0.22501`, and zero new localized patterns; 41 failed seeds are recorded.
  This is neither a localized-state atlas nor exhaustive discovery.
- Existing PDE builder is diagnosing these runtime findings and may now execute
  one-thread numerical checks. No package installation is needed.
- Corrected cycle commit `ed692d5` integrated as `03c5d59`; parent run completed:
  **199/200 tests pass**, one unconditional monotonic-error assertion fails.
  The period-sensitivity, implicit-gradient and final-iterate-consistency
  regressions pass. Smoke completed ten scenarios, exit 0; see
  `results/validation/initial-cycles.toml` for measured errors and limitations.
- Cycle baseline recovered synthetic parameters (error `8.4e-11`, cross-resolution
  error `3.9e-9`); the failing convergence assertion remains a gate. Existing builder
  now diagnoses the floating-point/rotational-symmetry floor, retains meaningful
  order checks, and makes smoke status enforce required positive outcomes.
- The equilibrium builder continues the reviewed windowed-gradient investigation.
  Aggregate permitted numerical processes remain three, one per active lane.

## Equilibrium gradient gate escalated

Revision `1038d09` integrated as `9269d91`: six earlier review corrections,
184-test builder result, and direct package-gradient experiments. Parent rerun of
the stdlib tests/probes is active under `sh_154d2d82e001EFiWQvy9IRHdFp`; do not
duplicate it. These independent probes do not themselves certify package gradients.

The reviewer rejected the package-gradient "pass" interpretation: absolute
thresholds 0.05/0.10 exceed the smaller component (~0.01491); its refinement errors
are nonmonotone and finite differences lack a demonstrated plateau. O(ds) and
"correct continuum derivative" claims are **not established**. Full-minus-truncated
derivatives also conflate tail and endpoint terms. Required FD exceptions and
nonfinite results need stricter failure propagation.

The same equilibrium child session is now escalated to `openai/gpt-6-astra` for
this narrow task, rather than another blind retry. It is initially code-only while
the parent rerun occupies its numerical slot. Release that restriction on the
parent job's completion; retain at most three aggregate numerical processes.
Its instructions require component-wise FD plateaus, finer ds checks, explicit
boundary terms, real injected failure paths, and an honest inconclusive/failure
status when the derivative evidence does not support acceptance.

Parent rerun `20261019T154106.937412Z` has now completed: **184/184 tests pass**
(31.59 seconds process wall, 24.0 testset seconds); stdlib smoke exits 0
(50.57 seconds wall). The Astra child's numerical slot was explicitly released
on this completion notification. All three workers may use one process each.
These passing probes leave the separately reviewed package-gradient gate unresolved.

## Known uncertainties / do not repeat as established facts

- Paper and released code use different measure normalizations and target-distance
  powers. Controlled surrogate effects have been measured, but actual windowed
  measure-gradient consistency and reviewed interpretation are still pending.
- Language performance and agent productivity rankings are unmeasured.
- Finding no integrated successor in the research pass is not evidence of novelty.
- Persistent homology alone neither identifies a unique branch nor guarantees
  symmetry invariance; descriptors must be tested for their stated invariances.
