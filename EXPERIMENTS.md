# Active experiment checkpoint

Updated December 7, 2026. Historical chronology and completed helper provenance are retained in
[the archived checkpoint log](docs/history/experiment-checkpoints-20261019-20261203.md);
it is not an active task list. The [results report](reports/Experiment%20results.md)
summarizes the completed first round.

## Current priority and ownership

The current maintenance scope is bounded code/support and documentation simplification,
not another research experiment. The earlier **Proceed** follow-up is complete
as reviewed diagnostics. Keep its failed/inconclusive result, missing controls,
thresholds and negative evidence; no package upgrade, upstream change, numerical
process, remote GPU run or schedule is assigned in this round.

- Owner: native OpenCode session `ses_eb033f163ffevGQoqZJbp7OB85`.
- Any future bounded helpers use `subagent` as native OpenCode children of this
  owner. Legacy runtime IDs in historical records are provenance, not active
  bindings or instructions to restore retired services. Shared agent/mobile
  stack maintenance is outside this repository's round.
- All prior helpers have returned. Their IDs, models, ownership and commits are
  in the historical log above. No helper or replacement manager is needed for
  this narrow maintenance round; do not restart completed work.

The first review confused normal/material derivatives and boundary flux. The
corrected identities are in [TRANSPORT_DESIGN.md](experiments/01-equilibria/TRANSPORT_DESIGN.md).
Five independent Python controls passed on December 3, including a fixed-fold one-sided-derivative
counterexample. They do **not** validate the package gradient or identify the
cause of the earlier discrepancy. The reviewed result is INCONCLUSIVE_OR_FAILED;
the initial causal wording has been withdrawn.
Review found numerical-summary overclaims, an omitted one-sided acceptance guard,
post-reference G2 amendment mislabeled as preregistration, and an invalid causal
classifier: the audit gap is `rs-rd`; `qb` cancels. The perturbed normal-transport
same-object control is missing. Corrections enforce the one-sided guard and keep
magnitude labels descriptive only; they cannot yield a causal success verdict.
December 3 owner checks: 31 policy/data assertions passed, stored-data assessment exited 1,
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
- Supervisor-only checks: `python3 -m unittest discover -s tests -p 'test_run_experiments.py'`.
  These mock subprocess creation and signals; they launch no Julia/child process
  and do not validate numerical results or real OS signal delivery.
- I/O-only checks: `julia --startup-file=no --project=experiments/03-patterns experiments/03-patterns/scripts/io_tests.jl`.
  This loads serialization code only, not solvers. See the
  [experiment-03 README](experiments/03-patterns/README.md) for full numerical runs.

## Integration and next check

PR #1 merged into default `research/landscape-discovery` on December 3 at
`18e6da2`; PR #2 followed on December 4 at `e8e1403`. Those completed integrations
supersede the former branch-only hold, not the scientific gradient hold. Verify the live
default revision and rendered report for later maintenance deliveries; a feature
push alone is not delivery. The repository contains scripts and reports, not a
configured separate application deployment target.

Completed maintenance removed the redundant TOML fallback and unused mutable
causal-test placeholder. Both Bool diagnostic inputs still return
INCONCLUSIVE_OR_FAILED; no causal control or positive result was added. December
3/4 checks are historical, not fresh validation for a later edit. For support-only
changes, use the targeted commands above rather than repeat numerical suites.
The supervisor's timeout path retains its cleanup in `finally`; it no longer
invokes the same complete cleanup a second time in the timeout handler.

This bounded follow-up is complete as measurements and reviewed diagnostics, not
as causal attribution. All helpers have returned; no new experiment is assigned.
A future discriminating check would implement perturbed normal-transport nodes
and weights as one specified finite object. Equal point counts, a central-FD
plateau or a material/normal mismatch alone does not identify a cause. Preserve
the current failed/inconclusive evidence; do not add a new experiment implicitly.

The previous overnight heartbeat was removed; no new schedule exists. `artemis`
has not been accessed. Earlier objectives, ownership and recovery history remain
in the archive, not repeated as current work.
