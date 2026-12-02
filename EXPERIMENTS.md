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
  `results/01-equilibria/gradient-transport/`. Commit `26a8d82` is integrated as
  `2b2ec12`, but its scientific interpretation is not accepted. A single corrective
  code/docs task was already sent to that child. Do not start a duplicate
  correction or repeat its numerical runs.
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
cause of the earlier discrepancy. The builder reports prerequisite checks passing
and an overall INCONCLUSIVE_OR_FAILED result; causal wording is not accepted yet.
Review found numerical-summary overclaims, an omitted one-sided acceptance guard,
post-reference G2 amendment mislabeled as preregistration, and an invalid causal
classifier: the audit gap is `rs-rd`; `qb` cancels. The perturbed normal-transport
same-object control is missing. The existing builder is correcting only code/docs
and assessment semantics, preserving raw results and INCONCLUSIVE_OR_FAILED.
No new experiment, continuation, sweep or numerical process is assigned in that
corrective pass. Next action is to inspect its completion notification and commit,
not to send the same task again. The reported 217 tests are builder evidence at
the original commit, not a fresh owner rerun of corrected code.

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

Integration branch: `experiments/overnight-baselines`. Last verified remote state:
PR #1 open/draft/unmerged, base/default `research/landscape-discovery`, whose tree
contains research documents, not the experiment code. Feature pushes are not
default-branch delivery or deployment. No service/deployment result is claimed.

The December 3 independent compression removes experiment-03's redundant TOML
fallback and archives the repeated handoff chronology. Fresh checks: 14 I/O
roundtrip assertions plus ten supported-path equivalence/syntax assertions pass;
no solver module or numerical experiment was loaded. The live worker's files,
source pins and scientific assumptions remain unchanged. These checks do not
refresh the historical numerical validation or resolve the gradient gate.

Next: inspect the returned transport commit, require exact baseline reconstruction,
compare derivatives of explicitly identical finite objects, test one-sided fold
behavior and boundary bookkeeping, and independently rerun the bounded checks.
Equal point counts, a central-FD plateau, or a material/normal mismatch alone
does not identify a cause. Preserve failure/inconclusive outcomes when warranted.

The previous overnight heartbeat was removed; no new schedule exists. `artemis`
has not been accessed. Earlier objectives, ownership and recovery history remain
in the archive, not repeated as current work.
