# Controlled transport comparisons

This follow-up investigates the unresolved October gradient audit. It does not
change the released package or infer that its continuum formula is wrong.

For the scalar equilibrium curve
`z(u, θ) = (u, −θ₁u − θ₂u³)`, write `D = θ₁ + 3θ₂u²`,
`ν = √(1 + D²)` and `t = (1, −D)/ν`. For either parameter, let
`b = u` or `u³`. At fixed reference coordinate `u`, the curve velocity is
`U = (0, −b)`. The minimum-norm normal deformation used by the released
implementation is `V = −b(D, 1)/(1 + D²)`.

Their difference is tangential: `U − V = a t`, where `a = bD/ν`.
For a smooth scalar integrand `m`, the material and normal shape-derivative
densities therefore differ by `dₛ(m a)`. Integration yields a boundary term;
a finite weighted sum need not reproduce that cancellation. Physical-window
endpoints also move: `du_edge/dθ = −b/D` when the intersection is transverse.
This identity assumes differentiability and does not remove absolute-value
kinks in the actual measure.

In particular, the normal region term is `div_Γ V = −b(6θ₂u)/ν⁴`, whereas
the fixed-`u` metric derivative is `(∂θν)/ν = D(∂u b)/ν²`. These are different
velocity fields, not interchangeable weight derivatives. If the full material
velocity is already used inside the transport integrand, its tangential boundary
contribution must not be added a second time. A discontinuous derivative integrand
can still have convergent quadrature; failure of the tested finite resolution
sequence to plateau does not establish an impossible gate or an asymptotic order.

The comparisons must keep these objects distinct:

1. **Fixed reference quadrature:** specified nodes/weights in `u`, with the
   equilibrium curve, integrand and metric recomputed. Compare derivatives of
   precisely this finite expression before comparing it with an integral.
2. **Transported released samples:** reconstruct the baseline package sum
   exactly, then specify both the node velocity and the weight transport rule.
   Frozen weights, transported arc-length elements and fresh predictor weights
   are different experiments.
3. **Fresh continuation:** recompute the mesh under each perturbation, retaining
   traversal order, point counts, bifurcation flags, endpoints and weights.
   Equal counts alone do not establish a differentiable sampler.

The pinned [`Structures.jl`](reference/upstream-534ee7c23af16d542a248f181f5e6be7056e30b6/src/Structures.jl)
stores `ds = norm(τ) * abs(state.ds)`, not the chord between accepted nodes.
Substituting chord lengths without naming a new quadrature changes the object.
The integrand's absolute value can also introduce a kink at a retained fold
sample. Compare one-sided derivatives there: central FD matching an AD convention
is not evidence that a derivative exists.

Acceptance requires baseline reconstruction, same-object derivative comparisons,
component-wise step/resolution evidence, and explicit boundary bookkeeping.
Historical failed/inconclusive results remain intact. These are controls for
attribution, not a claim that mesh movement is already the cause.

Independent stdlib controls in `transport_identity_tests.py` check the normal
constraint, tangential decomposition, smooth-density identity and endpoint sign.
A straight-line/constant-integrand example also shows why equal node counts with
frozen weights can give a different derivative. These controls do not validate
the released measure, its nonsmooth samples or its continuation algorithm.

One additional scalar-integrand control holds a fold sample at `u=1/√3`,
`θ₂=−1`, varying `θ₁` across its fold value. Its one-sided derivatives approach
`+1/(2√3)` and `−1/(2√3)`, while central FD approaches zero. This demonstrates
why a symmetric FD result alone is insufficient at such a sample. It does not
establish that the fresh continuation sampler holds its fold nodes fixed, nor
that these samples explain the earlier aggregate discrepancy.
