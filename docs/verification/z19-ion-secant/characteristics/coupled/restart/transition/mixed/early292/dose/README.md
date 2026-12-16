# When can the LW prediction be cheaper?

The [correction replay](stopping/README.md) counts the work that a
change of the local stopping rule could avoid and tests both pulse durations.

Use the consequences of the **remaining correction** to judge the
quality of an LW prediction. Keep solving transport at both stages.
The [timestep audit](../README.md#what-controls-the-steps) found no
full-step decision that would change on deleting the LW score. A
global relaxation of the timestep tolerance has no demonstrated
benefit here.

## A chemical error scale

For direct forward destruction with the other variables fixed,
d log n(H₂)/dt = −k, with k = C f_sh E_LW. Here C converts energy
density to the unshielded rate using the configured bandwidth and
f_sh is local self-shielding. The change in log survival from a
field error δE held over Δt is exactly −Δt C f_sh δE for this
single process. This remains well scaled as the field tends to zero.
Use the absolute value and maximize over shells, including dilute
molecular gas. The net rate can hide cancellation with the inverse
reaction. For changing columns or temperature, recompute both rates
and compare Δt |δk|. H⁻, ionization, heating and transport can still
couple to the band.

The [screen](screen.csv) evaluates the specific error of substituting
the previous field for the current field at each saved endpoint.
It uses the new shielding for both. The initial comparison scales are
the configured H₂ coupling and Newton tolerances, both 10⁻⁶. These
scales compare dimensionless changes in log survival, gas energy
relative to cₛ² per gram and velocity relative to the smaller adjacent
sound speed. They are diagnostic choices. They do not establish an
equivalence to the solver's scaled residual norms.

* All 92 endpoint chemical differences are individually below 10⁻⁶.
  Summing their maxima reaches 6.64 × 10⁻⁶. That sum reaches 10⁻⁶
  at step 272. A per-step cap alone can miss long exposure.
* The frozen energy response exceeds 10⁻⁶ at 257 and at every
  subsequent step. At 257 the chemical change is only 3.80 × 10⁻¹⁴.
  The largest scaled impulse across all 92 steps is 1.38 × 10⁻⁹.
  The energy calculation holds material fixed and sums absolute
  exchange differences across groups. It diagnoses stiffness. It
  cannot predict the temperature error after implicit relaxation.
* The [pulse](pulse.csv) gives an independent onset check. At shell
  99 the initial added dose at frozen conditions is 0.0582, compared
  with 5.78 × 10⁻¹⁴ from the old field. The [coupled pulse experiment](../../../../through180/pulse/README.md)
  reduced H₂ by 5.25% there. An old-field-only test misses this onset.
  This transient does not validate a sustained stellar source.

## What the pulse tests in the molecular network

At the initial gas conditions of checkpoint 170, a [second
calculation](coverage.csv) reproduces all 100 added direct doses.
At fixed gas state the entire conditional H⁻ and H₂⁺ result is
bitwise unchanged when only the LW energy is raised. That is a
limitation of the implemented rates.

In `dffa362a`, both `src/opacity/AtomicData.jl` and the historical
`archive/julia/ContinuumOpacity.jl` return zero below 0.125 μm
(above 9.92 eV). Every quadrature node in the 11.2–13.59 eV LW
group is outside the implemented H⁻ fit. The H₂⁺ reverse radiative
rate uses group 2, and the group spectral temperature is fixed at
the gas temperature. These choices explain the zero in this test.
They cannot establish that the real photodetachment rate vanishes.
Do not extrapolate the fit or use this result to waive a future
H⁻ response check.

As a positive control, deposit the same excess energy density
(`change`, erg cm⁻³) in group 2 instead, with no other change to
the initial state. In shell 99 the extra photodetachment rate times
the proposed duration is 4.04 (`detach_opt`, compared to zero for
`detach_lw`). The fractional change in the conditional steady H⁻
density (`hm_opt`) is −0.948. The control tests the implemented
band dependence. It does not evolve the ions or model a stellar
spectrum. The [slowest relaxation time](../ions/kinetic/hydrogen/cloud/README.md)
can exceed a timestep here. A direct dose alone cannot certify
chemistry during illumination changes.

## Time resolution

At each endpoint recover C f_sh independently from the stored grid
and composition and compare all 9,200 forward products against the
Julia diagnostics. The native probe also doubles E and verifies the
corresponding change of the actual kinetic rate. In [steps](steps.csv)
`peak` is Δt times the largest forward rate at either endpoint.
`trapezoid` uses the average of those two spatial maxima.
`in_range` excludes shells outside 10–10,000 K at either endpoint.
These products count exposure, not errors. They describe interpolated
rates and can miss an unresolved maximum. Maxima can move between
shells and do not trace a fluid element.

The [summary](summary.csv) gives a summed peak exposure of 7.02 × 10⁻¹²
from 200 to 260. Through 292 the sum reaches 5.48 × 10⁻⁵ with numerical
extrapolation of shielding and 2.09 × 10⁻⁹ over the temperature-valid
subset. The latter omits the hot shells entirely. Neither estimates
physical shielding in the hot core. Above-range temperatures first
appear at 262. The strict checker continues to reject such inputs.

| Same 12,962.11 s after 288 | Trapezoidal exposure | Sum of absolute held-field differences |
|---|---:|---:|
| Original steps | 1.71336 × 10⁻⁵ | 5.31 × 10⁻⁷ |
| Half steps | 1.71421 × 10⁻⁵ | 2.62 × 10⁻⁷ |
| Quarter steps | 1.71442 × 10⁻⁵ | 1.31 × 10⁻⁷ |

## Implications for the solver

Use the previous field only as a starting prediction. Re-evaluate
the current emission, incident radiation and transmitted flux at
each stage. Estimate the LW correction with the radiation block.
A cheap prediction is a candidate only while its chemical effect,
gas energy and impulse are small. Track accumulated absolute
exposure error between fully corrected states. Escalate on excessive
corrections, unverified shielding, infeasible moments or an unresolved
incoming source. Keep the joint Newton, energy, positivity, flux and
timestep checks. Compare costs at identical physical clocks.

The [warm test](../../../../through210/native/README.md) showed a
31.2% elapsed time reduction from the predictor with full checks.
Removing all second and later updates would save only 8 of 610 local
linear solves by count. The [mixed IR test](../../lw-trial/README.md)
showed more work with prediction at 231. Select the algorithm by
measured convergence cost. These results give no reason to weaken
the accepted solution or impose an epoch switch. Production settings
are unchanged.

## Reproduction

Use the [parent setup](../README.md#reproduction) with the assembled
series through 292 in `$a` and a fresh output directory. The reader
checks the [stored refinement](../turn/README.md) contracts and clocks.

```bash
export PYTHONPATH=test:scripts
python3 -B -m unittest test_lw_control test_lw_coverage test_lw_dose
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$a" "$OUT/dose-native" 201 292 "$r/through200"
python3 -B test/check_lw_dose.py "$a" "$OUT/dose-native" "$p/early292" "$OUT/dose"
for f in steps pulse screen summary
do
    cmp "$OUT/dose/$f.csv" "$p/early292/dose/$f.csv"
done
```

For the additional band control use the [molecular inventory
setup](../ions/kinetic/README.md#reproduction) with the solver
checkout at `dffa362a`. Run from the verification checkout.

```bash
"${ij[@]}" test/lw_ion_pulse.jl "$OUT/coverage.csv"
cmp "$OUT/coverage.csv" "$p/early292/dose/coverage.csv"
```
