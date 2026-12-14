# Local heat perturbations in the coupled Run 58 cloud

## Question

Does a small difference in temperature between adjacent shells shrink
or grow as the model evolves? The [saved face history](../README.md)
shows persistent outward enthalpy transport at face 139 as the inner
shell becomes colder than its neighbour. Measuring the response requires
following small perturbations on that evolving background.

## Results

The small perturbation to the temperature difference **decays slightly**
over step 64 and **grows by about one quarter** over step 69.
The response averaged over the reversal interval therefore differs
from that measured later. The exact onset remains unresolved.

| Interval | Duration (yr) | Steps | Gain in K contrast | Gain in log contrast | Common face / seed | Net pair / seed |
|---|---:|---:|---:|---:|---:|---:|
| 63 → 64 | 377.46 | 1 | 0.99290 | 0.97751 | −0.03548 | 0.00259 |
| 63 → 64 | 377.46 | 2 | 0.99345 | 0.97797 | −0.03462 | 0.00402 |
| 68 → 69 | 207.82 | 1 | 1.24537 | 1.41222 | +0.22374 | 0.24919 |
| 68 → 69 | 207.82 | 2 | 1.24957 | 1.41895 | +0.22791 | 0.25337 |

At step 64 the common face still carries energy outward in the
unperturbed solution. A small extra outward heat exchange reduces
that flux. At step 69 the same type of perturbation strengthens it.
With two half steps the net convective response at initial heat
capacities would increase the temperature contrast perturbation
by 25.86%, close to the coupled increase of 24.96%.

This is a directional response of two cells in an evolving flow.
It identifies feedback in the implemented transport while allowing
the velocities, line transfer, chemistry and hydrodynamics to respond.
It cannot establish a global eigenmode, isolate the effect of removing
convection or validate a replacement parcel model. Spatial convergence
of this response remains open.

## Numerical checks and cost

Both controls reproduced the whole archived step including the
controller and angular history. The two amplitudes give gains and
normalized energy responses within 1.13 × 10⁻⁸ of one another in
absolute terms. The largest measured residual net seed across the
two signs was 3.21 × 10⁻⁹ of Q. Across all 30 accepted steps the
maximum |imbalance / flux_work| was 3.57 × 10⁻¹¹ or less. This last
check measures global closure against a large boundary flux and
cannot by itself establish local accuracy.

The single-thread process took 968.81 s including compilation.
Peak resident size was 6.98 GB. The first timed call took 339.40 s.
The remaining 29 calls had a median of 18.96 s and 352 MB allocated
per step. These costs cover short diagnostic replays with fresh
workspaces and exclude managed checkpoint writes.

## Experiment

Start from independent copies of checkpoints 63 and 68. The first
interval spans the temperature reversal. The second lies inside the
period of transport toward the hotter shell. The solver, gravity,
convection, chemistry, H₂ line coupling, CIA tables and angular IR
history are the ones from the managed calculation. Each trial starts
with fresh numerical workspaces. No displaced state is written as a
checkpoint or used to continue the run.

Let i and o denote shells 139 and 140. Estimate C = m ∂e/∂ln T
at the initial state by centred EOS differences with log increments
±2⁻¹³. Change only the two initial log temperatures by
−h Cₒ/(Cᵢ+Cₒ) and +h Cᵢ/(Cᵢ+Cₒ), respectively. Thus ln(Tₒ/Tᵢ)
increases by h and the linear change in combined thermal energy
vanishes. Use both signs of h at magnitudes 2⁻¹² and 2⁻¹³. These
small but resolved displacements allow a factor-of-two sensitivity
check. Record the actual EOS energy increments. The cancellation
is first order, with a common even-order shift removed by differencing
the two signs.

The whole-step control must reproduce the archived state exactly.
Repeat the five trials with two equal steps. Require the same final
two-part clock, a fixed mesh, no retries and TR-BDF2 at every step.
The [trial table](trials.csv) includes temperatures in K, densities
in g cm⁻³, face velocities in cm s⁻¹ and hydrogen nuclei fractions
in H₂ (`xHi`, `xHo`). The signed `face` column measures outward
convective energy through the common face, with `inner` and `outer`
giving net heating of each shell in erg. Integrate both stages of
each accepted interval with the solver weights. The [step table](steps.csv)
also records whole-domain energy diagnostics, elapsed solver seconds
and cumulative bytes allocated during each solver call. For the two
step 69 controls the reducer checks the H₂ escape, domain energy ledger
and convective transfer against the previous refinement experiment.

## Reading the [response table](gains.csv)

Write D for the difference between positive and negative trials.
The reference input Q = D(δUₒ − δUᵢ)/2 uses both EOS increments.

* `gain_K` is D(Tₒ − Tᵢ) at the end divided by its starting value.
  `gain_log` uses ln(Tₒ/Tᵢ). A changing background can make these
  differ substantially.
* `common` is D(outward convective energy)/Q. Positive values
  reinforce the initial energy exchange. `net_pair` uses half the
  difference between net outer and inner heating, including the
  two other faces. `side_spread` compares the two one-sided common
  face slopes about the unperturbed control.
* `initial_fixed_speed_dt` multiplies the [instantaneous derivative](../drivers/feedback.csv)
  at the initial state by the full duration. It holds the flow and
  chemistry fixed. It has no feedback from advancing the equations.
* `net_at_initial_capacity` converts the net heating difference to
  kelvin using each starting heat capacity D(δU)/D(T). It divides
  the resulting contrast by the starting contrast perturbation.
  Evolving mass, compression, chemistry and radiation preclude an
  exact temperature decomposition using these fixed capacities.

## Reproduce

Use Julia 1.12.6 and the recorded manifest. From the verification
checkout set SOLVER to the solver project at `900a318fd088f438446b75e24b9234201407e903`,
TABLES to the registered v1 tables, FINE to Run 58 and OUT to a
new output path. The script verifies the input interval against the
[checkpoint manifest](../../../../ir-response/fine/prefix.sha256).

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
base=docs/verification/z19-density
dir="$base/nested199/pulse/enthalpy/response"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/cloud_exchange_tangent.jl "$TABLES" "$FINE" \
  "$base/ir-response/fine/prefix.sha256" "$OUT" 139 69 64
python3 -B test/check_exchange_tangent.py "$OUT" > "$OUT/gains.csv"
cmp "$OUT/trials.csv" "$dir/trials.csv"
cmp "$OUT/gains.csv" "$dir/gains.csv"
```

Timings and allocation counts can vary. Run the reducer on this
directory directly to check the retained numbers without the solver.
