# Does rejecting a constrained midpoint help over several steps?

These are offline continuations of Run 57 from checkpoint 259.
All four paths advance independently for 18,531.08655865237 s to
the two-part clock of step 263. No state is reset at the original
intermediate clocks. Only the control reads the archived states
as exact checks after each accepted step.

| Folder | Controller | Comparison clocks |
|---|---|---|
| [b1](b1/sequence.csv) | Original, record proposed retries | Uncapped |
| [b0](b0/sequence.csv) | Apply the [trial midpoint check](../README.md) | Final clock only |
| [b2](b2/sequence.csv) | Original, record proposed retries | Halve each original interval |
| [b4](b4/sequence.csv) | Original, record proposed retries | Quarter each original interval |

Step numbers count acceptances within each history, so compare by
clock. In attempts.csv the retry flag records the result of the
test, including when that result is only observed. An attempt lacks
a final clock until its full step has been accepted. The trial reuses
the solver's Newton rejection path for rollback and halving. In this
window every recorded rejection is checked against that decision
and the next attempted duration. No backward Euler step is accepted.

## How the histories diverge

The uncapped control reproduces all four original HDF5 files,
including the solver controller and angular radiation state. The
test would have rejected steps 260 and 261. In the free trial it
rejected only the first midpoint. Taking half of step 260 changed
the controller's subsequent proposals. The largest accepted
positive excess fell to 0.0187% of Δm cₛ². The two independent
one-step experiments therefore overstate the number of retries
needed on this trajectory.

The trial reduces the [summed absolute continuum residual](summary.csv)
from 1.400e41 to 1.214e40 erg and the magnitude of the signed
whole-system imbalance from 3.190e38 to 2.311e38 erg. It costs
377 versus 240 GMRES iterations and 44 versus 24 H₂ transfers.
The combined escaping H₂ energy changes by only 4.48e−11 in relative
terms. This short comparison cannot constrain accumulated errors
in the molecular phase.

## Accuracy at a common time

The [field differences](fields.csv) use the quarter steps as a
reference. Each percentage is the largest absolute difference divided
by the largest absolute reference value for that field anywhere on
the mesh. For temperature and density both extrema are at the centre.
Face indices here count the origin as 1.

| Path | Central ΔT magnitude (K) | Density (%) | Largest velocity difference (m/s) | IR flux (%) |
|---|---:|---:|---:|---:|
| Original | 31.97 | 0.1528 | 10.92 | 0.0925 |
| Retry | 18.09 | 0.0844 | 4.99 | 0.2042 |
| Half | 6.70 | 0.0320 | 2.17 | 0.0631 |

Quarter steps still have a summed absolute continuum residual of
1.079e40 erg, slightly larger than 1.064e40 at half steps. The
signed global imbalance falls in magnitude from 7.019e37 to
1.611e37 erg over that refinement. Neither the global cancellation
nor the agreement of two stepsizes establishes convergence.

The largest IR flux difference lies between shells 32 and 33 at
6.282e12 cm. The trial ends with a 775.13 s step to reach the
comparison time, well below the 4,589.60 s proposal. During this
step the comoving flux drops by 0.308% and the two shell energies
rise by 0.452% and 0.602%. The [ray check](flux.csv) integrates
the saved directions independently with cylinder intersection volumes
and both storage words. Across the initial state and all 35 endpoints
the scalar and ray energy densities in these shells agree to within
2.82e−15 relative to the scalar. This checks storage consistency.
The stored half-chord means do not directly give the face flux.
Flux is positive outward in erg cm⁻² s⁻¹ and energy densities are
in erg cm⁻³. The signed gap is (scalar − angular) / scalar. The
minimum directional energy over the mesh is in units of the bath.

The [restart test](restart.txt) recovers all six subsequent states
exactly along with the radiation rows and retry decisions. The
[costs](cost.csv) exclude the first step from throughput because
compilation alone took 350–358 s. Original, trial, half and quarter
steps respectively advance 186, 122, 103 and 52 simulated seconds
per wall second after that step. Peak process RSS including compilation
is 5.8–6.4 GiB. Allocated bytes measure cumulative allocation per
step. Each run used one Julia thread with varying concurrent load.

Keep this retry experimental. It improves the central gas comparison
but changes the timestep sequence and leaves a larger IR discrepancy.
The fixed spatial grid and short time span limit this test.

The [frozen-medium experiment](angular/README.md) isolates a
timestep dependence in the formal angular sweep. It reproduces
the scale of the last flux change even with stationary inputs
and rules out a simple equilibrium subtraction on a turn-on test.

## Clock regression

The [first quarter-step attempt](failed-quarter.csv) stopped after
five accepted steps. Computing the third subdivision by multiplying
a duration by 3/4 rounded the last quarter of the first interval
down. The next proposal was 1114.2498386225473 s for a target
1114.2498386225475 s away. The difference was one Float64 spacing,
2.27e−13 s. The minimum allowed duration is 1e−4 s. The solver
correctly reported infeasible_dt.

The new comparison constructs dyadic subdivisions by repeatedly
adding the same binary fraction of the duration and verifies both
parts of every original endpoint. The general refinement cap now
also bisects a remaining interval when the next proposal would leave
less than the minimum duration, provided both halves are feasible.
It never increases a proposal or edits an accepted clock. The
regression test includes the actual failed proposal and an exactly
admissible minimum remainder. The earlier histories with zero, one
and two bins use the same caps and clocks as before.

## Reproduction

Use the [pinned control inputs and Julia environment](../README.md).
Use fresh output paths. The trial changes step acceptance only in
the replay process and does not identify itself in the stored model
configuration. Keep every trial checkpoint separate from the managed
simulation. The restart test uses the trial's own first accepted
checkpoint in a fresh process with the same trial installed.

```bash
f=docs/verification/z19-density/surface/later/trace/window
mkdir "$w"
"${j[@]}" test/check_refinement_cap.jl
for n in 1 0 2 4
do
  "${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$w/b$n" 259 263 "$n"
  for name in sequence radiation attempts
  do
    cmp "$w/b$n/$name.csv" "$f/b$n/$name.csv"
  done
done
"${j[@]}" test/check_retry_restart.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$w/b0" "$w/restart" 259 263
python3 -B test/check_retry_window.py "$RUN" "$p" "$w" "$w/report" 259 263
cmp "$w/report/summary.csv" "$f/summary.csv"
cmp "$w/report/fields.csv" "$f/fields.csv"
cmp "$w/report/flux.csv" "$f/flux.csv"
```
