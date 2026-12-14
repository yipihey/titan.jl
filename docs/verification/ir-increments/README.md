# Retaining small changes in infrared energy

This trial builds on [intensity-weighted streaming](../ir-weighted/README.md).
It changes the numerical representation of group 1 on a fixed Eulerian
grid with time-dependent angular transport. All other radiation groups
retain their existing arithmetic. Physical coefficients, opacities,
frequency groups, thermal sources, time integration, positivity policy
and convergence tolerances are unchanged.

## State and equations

In large outer shells, an energy density change smaller than one
Float64 spacing can still carry an appreciable fraction of the net
energy exchange. Store the scalar energy density as E + e, both
in erg/cm³. E is the nearest representable value used for constitutive
physics. The remainder e is `SimState.ir_lo[k]`, carried through
Newton trials, accepted states, rollback and restart. At 100 shells
the extra array payload is 800 bytes per state. The angular history
remains a separately evolved representation. No angular average is
substituted for the scalar energy.

* A linear Newton proposal d is a relative increment. Pass d directly
  to the inverse positivity map. For a decrease use −d/(1+d) to
  invert the reciprocal branch. Both avoid first rounding 1+d to
  unity. The existing strongly draining branch is unchanged.
* Apply the original positive map to E + e with two-part arithmetic.
  Differentiate the smooth positive map in the residual. Its high
  part carries the tangent, and the remainder carries primal rounding
  error. This uses the same two-Float64 type as the energy ledger.
* For volumes V and V₀, difference densities first. The storage
  numerator is [(E−E₀)+(e−e₀)] V₀ + E(V−V₀). The second term
  vanishes on the fixed grid and retains the volume derivative
  for off-constraint Newton variations.
* The BDF history of E V on a fixed mesh is V times the extrapolated
  density. Use the same two-part extrapolation as for the angular
  history. The ledger includes the remainder times the volume.
  Source terms, fluxes and material response still use ordinary
  precision. This change cannot remove spatial or time integration
  errors, or recover small contributions lost in those terms.

## Checkpoints

Version `titan-v2.2` requires `/state/ir_lo` exactly when transient
IR is enabled. Check the length, finiteness and normalization E+e = E
in ordinary arithmetic. Older v2.0 and v2.1 files contain only the
high part of the scalar field and load with e = 0. Previously lost
increments cannot be recovered. An older checkpoint loaded for this
experiment begins a separate numerical trial. Restart a managed
production calculation with its recorded solver.

The Python checkpoint comparison includes remainders in the E and
E_1 differences even if printed endpoint values coincide. The
`ir_lo` row compares the remainders themselves. Legacy files and
nontransient controls have no recorded remainder.

## Verification

The [focused tests](../../../test/test_transient_ir.jl) exercise
positive and negative sub-spacing updates, the four small TR and BDF
proposals traced in Run 56, consistency between trial and accepted
residuals, energy and volume derivatives, BDF extrapolation, the
ledger against a higher-precision sum, copying, format checks and
continuation with a fresh nonlinear workspace. The legacy fixture
deletes the remainder and marks the checkpoint as v2.1.

In the [moving gas test](transition.csv), all 15 checkpoint
continuations agreed exactly. The largest scalar versus angular
storage difference over 45 endpoints was 1.24e−15 in bath units.
The [reference setup](../ir-weighted/README.md#coupled-inflow-and-restart)
uses the same five absorption depths and three meshes.

Smoke, workflow and solver (12,316 checks) passed. The two-step
Eulerian CLI trial reached its step budget and released the lock.
Production passed 396 of 399 checks. The same three D1 derivative
comparisons at lines 442, 472 and 532 failed as on the weighted
solver. Their first 27 diagnostic lines matched after stripping
timings. No tolerance or production test has changed. See the
Run 56 verification checkout on `science-red-verification` under
`docs/verification/z19-wide/surface/increments` for the paired
cloud measurements.

Use Julia 1.12.6 with the Run 56 environment and one numerical thread.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_transient_ir.jl
python3 -B -m unittest test/test_cloud_states.py
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/ir_transition.jl \
  | cmp - docs/verification/ir-increments/transition.csv
```
