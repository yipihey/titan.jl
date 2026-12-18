# Massive-star checkpoint review, 12 December 2026

The [deuterium burning replay](deuterium/README.md) checks gravity
work and isotope transport on a separate, earlier stellar checkpoint.
It traces an accepted conservation error to a depleted shell.

**Keep late evolution experimental.** The solver accepts the saved star
with the experimental chemistry, but the energy balance is poor on this
100-zone grid. The same initial state exposes a mismatch between the
mass flux and gravitational force even without taking a timestep.
A smaller timestep alone will not remove it.

All runs start at step 6400 of [the regression library](../../../test/fixtures/abn02/README.md).
The saved state came from a calculation with multiple revisions and
interventions. This study evaluates a local continuation, with no claims
about formation history or final mass. The trial interval is 2³⁰ seconds
(about 34 years), smaller than the stored next-step proposal. Tests used
Julia 1.12.6 with one Julia thread and one BLAS thread per process.

## Which changes allow the step?

The [probe](probe.jl) used the same state, initial controller, outer halo,
tolerance and step cap. The [preparation script](prepare.py) fixes the
baseline at 3ba00cf and the experimental code at 60c909b. It instruments
disposable copies to trace the largest scaled residual and Newton stage
returns. Row scales, active constraints and equations can differ between
variants. Residual norms help locate trouble within a solve. They cannot
rank physical accuracy across models.

| Variant | Changes from baseline | Outcome at 2³⁰ s |
|---|---|---|
| base | None | First stage failed after 2 iterations. Ionized hydrogen in zone 12 dominated at exit. |
| simplex | Bound species pairs after each update | First stage failed after 1 iteration. Ionized hydrogen in zone 15 dominated. |
| solver | Simplex plus experimental solver directory, with tuple-compatible chemistry signature | First stage hit the 25-iteration limit. Group 2 energy in zone 16 stalled at 0.02587. |
| chemistry | Experimental primordial kinetics with baseline solver | First stage failed after 7 iterations. The largest residual was 1.0623 on ionized hydrogen in zone 12. |
| equilibrium | Solver plus revised H⁻ and H₂⁺ equilibrium constants | First stage hit 25 iterations. The thermal row in zone 1 stalled near 0.000349. |
| limit | Solver plus hot molecular formation limits for hydrogen and deuterium | First stage hit 25 iterations. Group 2 energy in zone 16 stalled near 0.02587. |
| rates | Solver variant plus all experimental primordial kinetics | Accepted in 6 + 5 iterations. |
| full | Rates variant plus experimental local response and residual assembly | Accepted in 6 + 5 iterations. |

Within the solver, equilibrium, limit and rates comparisons, the same
solver code required both chemistry modifications to complete this trial.
The limit variant and the solver variant stalled on the same radiation
row. The equilibrium change alone moved the largest remaining residual
to a thermal row. The test does not establish the physical accuracy of
the modified rates.

The baseline and simplex cases also failed their first stage at half
the cap. Failed probes were stopped after the reported attempts. This
leaves open the possibility of progress at smaller timesteps. The full
model's changes to timestep growth and error weighting cannot explain
a failure in the first Newton stage, which precedes error estimation.
The successful rates case shows that the local response rewrite was
unnecessary for this particular step.

### Why the dominant residual changes

At the saved state, zone 15 has an H⁺ fraction of 0.9999999999999993.
The [measured H⁺ row weight](weights.csv) is 1 on the baseline and
4.44e-15 in the experiment. In [NewtonScaling.jl](../../../src/solver/NewtonScaling.jl)
the experimental solver multiplies by the squared ratio of remaining
neutral fraction to the trace threshold when the former is tiny. The
weight is still 1 in zones 42 and 84. This explains why the worst
weighted row can move to HD in zone 84 even with unchanged reaction
rates. A suppressed H⁺ residual gives little information about the raw
equation. Validate the trace-species limit independently and monitor
unweighted balances before promoting this convergence rule.

## Sensitivity to timestep

The full model took one, two and four TR-BDF2 steps over the same
interval. All [seven steps](steps.csv) met their caps, without rejections
or integrator changes. HDF5 datasets and attributes matched at every
step between the instrumented and managed runs. See the [endpoints](endpoints.csv), [profile comparisons](changes.csv)
and [energy accounting](energy.csv). The largest central temperature
spread was 7.58 K around 1.478e8 K. The medium-to-fine relative difference
was 1.12e-8 in central temperature. The maximum difference over all zones
was 2.24e-6 for temperature and 9.98e-6 for density, both in zone 42.
The former changed very little from the coarse-to-medium comparison
(2.34e-6). The hydrostatic and accreting surfaces stayed on faces 38
and 42. Fixed face indices limit what constant radii can establish.

The coarse step's imbalance of 7.8931e48 erg is 8.39e-5 of the stored
energy scale. It is also **45.8% of the magnitude of the boundary work**
and larger than the net energy source. Summing signed changes over the
same physical interval leaves essentially the same imbalance with two
and four steps. A per-step plot can obscure this behavior.

## Locating the imbalance

The independent stage audit sums interior work by gravity with the
TR-BDF2 quadrature weights, including the external halo. On the coarse
step the force adds 5.11261e49 erg and the ledger potential changes by
−4.32330e49 erg. Their sum accounts for over 99.99% of the imbalance.
The remaining 4.85e43 erg includes other discretization and boundary
terms. Retain the full imbalance in all reports.

[The fixed-grid check](balance.jl) differentiates the ledger potential
with respect to the cell masses. Each mass affects its two nodal weights
and the enclosed masses farther out. Multiplying the differences of these
derivatives by the van Leer face fluxes gives the potential energy change
rate associated with mass transport. A centered perturbation of the
saved mass and density arrays independently checks that derivative.
The force work instead uses nodal mass times velocity and acceleration.

At the initial state the force supplies 4.819e40 erg/s, while the potential
changes at −4.079e40 erg/s. The open-boundary contribution to the latter
is only −1.47e34 erg/s. [Faces 2 through 37](faces.csv) account for
98.7% of the signed gap. The largest contribution is on face 21 at
3.14 solar radii, well inside the shock.

### Frozen-profile spatial sensitivity

[The subdivision test](space.csv) splits each original shell into equal
radial widths, interpolates velocity and preserves shell masses. The two
density prescriptions give the following signed gaps as percentages of
instantaneous gravitational work.

| Zones | Constant density in each original shell | Limited linear density in volume |
|---:|---:|---:|
| 100 | 15.35% | 15.35% |
| 200 | 19.86% | 5.04% |
| 400 | 10.09% | 2.14% |
| 800 | 5.10% | 1.00% |
| 1600 | 2.57% | 0.52% |

These are evaluations of the spatial operator. No new stellar models
were evolved on the subdivided grids. The nonmonotone first column is
a reason to test several resolutions and reconstruction choices.

## Shell gravity on the same saved state

The [shell trial](shell.jl) uses solver revision 943bec2 and the same
mass fluxes as the baseline. Its momentum force, transport and boundary
work all derive from the binding energy of uniform-density shells.
The [interior faces](shell-faces.csv) and [spatial study](shell-space.csv)
report powers in erg/s. The signed gap is the interior transport rate
plus the power exerted by gravity. The compatible thermal correction
is its negative and gross_correction sums absolute face contributions.
The fraction here divides the signed gap by force power. Unlike the
earlier table it excludes the outer boundary, which carries its own
energy flux of about −1.47e34 erg/s.

| Zones | Nodal, linear volume | Shell, linear volume | Shell, constant |
|---:|---:|---:|---:|
| 100 | 15.35% | 18.14% | 18.14% |
| 200 | 5.04% | 5.94% | 20.80% |
| 400 | 2.14% | 2.38% | 10.37% |
| 800 | 1.00% | 1.06% | 5.18% |
| 1600 | 0.524% | 0.540% | 2.59% |

At 100 zones the compatible correction changes from −7.396e39 to
−8.977e39 erg/s. Changing just momentum gives −8.684e39 erg/s.
The [symmetric mass transfer check](shell.log) agrees with the
predicted rate of change of binding energy to 9.58e−10 relative.
Summing the assembled thermal residual before or after splitting
over the two adjacent cells agrees within 1e−15 relative. The
large compensation therefore remains even with a consistent
derivative. Discretization of the mass flux and the force still
matters. No additional stellar age is represented by these samples.

To reproduce with Julia 1.12.6 set SOLVER to an instantiated checkout
at 943bec2 and OUT to a new directory. Run from the analysis root.

```sh
set -e
mkdir "$OUT"
late=docs/verification/late
for script in shell balance; do
    OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia -t1 --compiled-modules=existing -O0 --startup-file=no --project="$SOLVER" \
        "$late/$script.jl" "$OUT/$script-faces.csv" "$OUT/$script-space.csv" > "$OUT/$script.log"
done
for field in faces space; do
    cmp "$late/$field.csv" "$OUT/balance-$field.csv"
    cmp "$late/shell-$field.csv" "$OUT/shell-$field.csv"
done
cmp "$late/shell.log" "$OUT/shell.log"
```

## Development decision

Keep the physical equations unchanged on the baseline. Test a gravity
discretization that uses the same face mass transport as continuity
and accounts explicitly for potential carried across the boundary.
First verify stationary hydrostatic balance, both directions of mass
transport, shock jumps, and energy closure on a short spherical inflow.
Then repeat the matched-time study with independently evolved meshes.
Validate the high-temperature chemistry separately against independent
rates or equilibrium trajectories. Solver acceptance alone gives no
such validation.

## Reproduction

Use the [recorded environment](../abn02-manifest.toml) as Manifest.toml
in a fresh checkout and run `bin/titan setup`. The managed comparison ran
on science-experimental at 0aad620. All 83 [input fingerprints](study.toml) matched the committed inputs
and recorded environment. The [run interval](refinement.toml) includes
the fixture label. Both earlier solver revisions must be available
locally to reconstruct the individual variants.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p runs
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  scripts/refine.jl runs/late massive 1073741824
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  docs/verification/late/balance.jl runs/faces.csv runs/space.csv
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  docs/verification/late/weights.jl
python3 docs/verification/late/prepare.py runs/variants
(cd runs/variants/full && julia --startup-file=no --compiled-modules=existing \
  -O0 -t1 --project=. ../probe.jl 1 2 4)
```

Use the variant directory names in the table and a single argument
`1` for the other probes. Use a fresh copy for each run. The probe
prints each Newton attempt and the exit of each stage. Repeated iteration
numbers can occur on a reassembly. The default stepper can retry many
times. The reported first-stage failures can be reproduced by stopping
after the relevant failed stage returns. The [traces](traces.txt)
include the initial trial and the half-step retries for base and simplex.
Iteration fields give the stage duration in seconds, theta, iteration,
scaled residual, equation number and one-based zone or face. Stage
records include the instrumented return line and result.

The smoke tests passed 73 assertions on each branch. The baseline also
passed the eight managed continuation assertions and four supervisor
tests. The full Julia suite and hosted CI were not run in this follow-up.
The code changes are confined to the experiment tools, tests and
documentation. No production kernel or tolerance changed.

The regular launcher provides the [same study](../../RUNS.md#time-refinement-from-a-checkpoint)
with the local Julia compilation defaults. Use the explicit flags above
to reproduce this campaign. Timings depend heavily on compilation.
