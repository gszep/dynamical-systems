# Active experiment checkpoint

Updated December 3, 2026. Historical chronology is retained in
[the archived checkpoint log](docs/history/experiment-checkpoints-20261019-20261203.md);
it is not an active task list. The [results report](reports/Experiment%20results.md)
summarizes the completed first round.

## Current priority and ownership

The user's **Proceed** authorizes diagnosing the unresolved equilibrium gradient:
compare fixed-reference quadrature, smoothly transported samples/weights, and
fresh continuation meshes. Do not change the old audit thresholds or its result
to obtain agreement. No new package, upstream patch, remote GPU run or schedule
is part of this follow-up.

- Owner: OpenCode `ses_eb033f163ffevGQoqZJbp7OB85`, verified Paseo
  `92faf50a-40a6-45d1-af0b-20718405c76f`.
- Builder: Paseo `672a5232-9411-4007-ac66-dfe014286b8b`, session
  `ses_dc8a31413ffed36rCDghPDxod5`, model `lunaroute/glm-5.3-background`.
  Isolated worktree `../dynamical-systems-gradient-transport`, branch
  `experiments/gradient-transport`. It owns new experiment-01 transport code and
  `results/01-equilibria/gradient-transport/`. Initial `26a8d82` and corrective
  `f18c961` are integrated as `2b2ec12` / `83cf11a`. The child has finished;
  do not restart its measurements or correction pass.
- Reviewer: Paseo `9b08e001-807b-4f33-aa3d-cf4d1daff311`, session
  `ses_dc8a12a6affefI8Dug14BtIJ1F`, same background model. Read-only conceptual
  review returned, with explicit corrections; it did not run numerical checks.
- Final static reviewer: direct child `373d2cc6-cfc0-48b7-955b-fbed4962bb62`, session
  `ses_dc84f3051ffeCQxAqT1QjhzIsm`, `openai/gpt-6-astra`, reviewed the completed
  implementation and attribution claims. Its static review is complete. No
  additional numerical work is assigned.
- All are direct children of the owner; no replacement manager or helper tree.
  Completion notifications, not polling, drive integration.

The first review confused normal/material derivatives and boundary flux. The
corrected identities are in [TRANSPORT_DESIGN.md](experiments/01-equilibria/TRANSPORT_DESIGN.md).
Five independent Python controls pass, including a fixed-fold one-sided-derivative
counterexample. They do **not** validate the package gradient or identify the
cause of the earlier discrepancy. The reviewed result is INCONCLUSIVE_OR_FAILED;
the initial causal wording has been withdrawn.
Review found numerical-summary overclaims, an omitted one-sided acceptance guard,
post-reference G2 amendment mislabeled as preregistration, and an invalid causal
classifier: the audit gap is `rs-rd`; `qb` cancels. The perturbed normal-transport
same-object control is missing. Corrections enforce the one-sided guard and keep
magnitude labels descriptive only; they cannot yield a causal success verdict.
Fresh owner checks: 31 policy/data assertions pass, stored-data assessment exits 1,
and an injected suspect record rejects diagnostic acceptance. Eleven original raw
TOML artifacts remain byte-identical. No continuation, FD, quadrature or oracle
experiment was rerun in this corrective verification. The 217 tests are the
builder's original numerical evidence, not a fresh owner rerun. See the
[new receipt](results/validation/transport-reviewed-20261203.toml).

## Evidence and scientific gates

| Experiment | Recorded first-round evidence | Limit |
|---|---|---|
| Equilibria | Tiny upstream eight-iteration run; 184 probe tests; 21 audit-unit tests | Released measure-gradient assessment exits 1: FAILED/INCONCLUSIVE. No cause or asymptotic order established. |
| Cycles | 223 tests and ten accepted scenarios | Stuart–Landau/Van der Pol baseline, not general cycle inference. |
| Patterns | 224 tests and explicit smoke gates | Restricted 1D stationary branches; no new localized states or complete atlas. N256 diagnostic stalled; cause unconfirmed. |

These are **October historical checks**, not fresh validation of December edits.
Receipts: [equilibrium audit](results/validation/equilibrium-audit-v2.toml),
[cycles](results/validation/accepted-cycles.toml),
[patterns](results/validation/accepted-patterns.toml). Retain raw failed runs and
superseded artifacts. Numerical discovery, validated numerics and formal proof
are distinct; no Lean proof, CUDA/browser benchmark or language ranking exists.

## Reproduction and resource budget

- Julia 1.10.11: `.tools/julia-1.10.11/bin/julia`, archive SHA-256
  `bdc6f52ee4fdcf13f0d0e2480733742b7eefb7fbfc66c518daca6e19e804f34b`.
- Upstream inference v0.1.4 / commit `534ee7c`; [pins and license provenance](experiments/01-equilibria/reference/PROVENANCE.md).
  KrylovKit 0.7.1 resolves the recorded 0.8 API drift without upstream edits.
  Existing package cache: `../dynamical-systems-exp01/.julia-depot`.
- Follow-up: one numerical process, one Julia/BLAS/OpenMP thread, ≤300 seconds per
  command. Repository ceiling remains three numerical processes / 12 GiB target.
  No installs or extra numerical runs for the independent compression round.
- `scripts/run_experiments.py` runs standalone tests/smokes with isolated outputs,
  timeouts and process cleanup. It does **not** run or pass the upstream gradient
  gate. Separate package/audit commands are in the [experiment-01 README](experiments/01-equilibria/README.md).
- I/O-only checks: `julia --startup-file=no --project=experiments/03-patterns experiments/03-patterns/scripts/io_tests.jl`.
  This loads serialization code only, not solvers. See the
  [experiment-03 README](experiments/03-patterns/README.md) for full numerical runs.

## Integration and next check

Integration uses PR #1 from `experiments/overnight-baselines` into the repository's
default branch, `research/landscape-discovery`. Verify the live forge/default
revision before making a delivery claim; a feature push alone is not delivery.
The reviewed round is ready to be recorded as research, including its negative
results. This does not clear the scientific gradient gate. The repository contains
scripts and reports, not a configured application deployment target.

The December 3 independent compression removes experiment-03's redundant TOML
fallback and archives the repeated handoff chronology. Fresh checks: 14 I/O
roundtrip assertions plus ten supported-path equivalence/syntax assertions pass;
no solver module or numerical experiment was loaded. The live worker's files,
source pins and scientific assumptions remain unchanged. These checks do not
refresh the historical numerical validation or resolve the gradient gate.

This bounded follow-up is complete as measurements and reviewed diagnostics, not
as causal attribution. All helpers have returned; no new experiment is assigned.
A future discriminating check would implement perturbed normal-transport nodes
and weights as one specified finite object. Equal point counts, a central-FD
plateau or a material/normal mismatch alone does not identify a cause. Preserve
the current failed/inconclusive evidence; do not add a new experiment implicitly.

The previous overnight heartbeat was removed; no new schedule exists. `artemis`
has not been accessed. Earlier objectives, ownership and recovery history remain
in the archive, not repeated as current work.
