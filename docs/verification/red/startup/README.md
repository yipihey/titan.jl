# Which red cloud has the quieter start?

Each curve begins at the red dotted ABN02 output. Run 56 begins at
the earlier blue output and already has outward motion at time zero.
It would answer a different question.

[The pressure analysis and Run 59](pressure/README.md) separate
the density and temperature contributions to the reversal. They
also test the sensitivity of the first wave to the sampling of the
initial density curve and the choice of timestep.

![Central temperature and peak outward speed from individual accepted steps](waves.png)

[Every accepted step](summary.csv) in the first 15,000 Julian years
counts once. This covers the first several crossings of the red
plateau. Peaks are sampled, with no interpolation, detrending or
rejection of startup steps. Temperature range includes compression
as well as oscillation. Peak speed is the largest positive radial
**face** velocity, zero if all faces are inward. The exterior inflow
stays negative. The compact driver uses faces 2 through nz while
its surface index is 1, checked throughout. Neither the origin nor
the prescribed inflow contributes a positive maximum.

| History | Steps | Central T range (K) | Peak outward (m/s) | Age (yr) |
|---|---:|---:|---:|---:|
| 47, differentiated mass | 83 | 160.65 | 278.1 | 8,013 |
| 49, integrated density | 38 | 16.08 | 19.4 | 14,104 |
| 54–55, integrated density and time-dependent IR | 40 | 15.90 | 21.3 | 13,676 |
| Compact, 0.001 R☉ | 35 | 37.01 | 59.0 | 11,697 |
| Compact, 0.03 R☉ | 31 | 31.33 | 56.6 | 11,074 |
| Compact clean, 0.03 R☉ | 40 | 58.14 | 118.1 | 9,510 |

The strongest evidence for an initialization effect is the
[matched density experiment](../density/matched/README.md).
Differentiating a piecewise power-law mass profile inserts a
density jump near the core. Integrating [panel A with panel B mass
constraints](../density/README.md) reduces the wave while retaining
the infall. The transient remains measurable. These data do not
establish spatial convergence or justify damping the velocity.

The compact clean run saved early profiles at steps 0, 10, 20, 30
and 40. At 30 and 40 the corresponding fastest outward faces were
7.1 and 16.8 m/s. Its 118.1 m/s peak at 32 falls between them.
Explorer profiles average adjacent face velocities, a separate
difference from cadence.

### Does a single peak determine the comparison?

The [time averages](average.csv) weight the largest outward speed
at each accepted step by physical time. Use the first shared sample
at 2,000,000 s through 15,000 yr. Interpolate that scalar linearly,
including the fraction of the last interval up to the cutoff. The
fastest face can change. This statistic describes neither the speed
of a specific parcel nor a mass flux.

| Red history | Mean (m/s) | Range using endpoint choices (m/s) |
|---|---:|---:|
| 47 | 95.83 | 85.85 to 105.77 |
| 49 | 4.54 | 1.78 to 7.07 |
| 54–55 | 4.44 | 1.68 to 7.11 |
| Compact | 21.77 | 14.62 to 28.74 |
| Compact 0.03 | 20.17 | 11.12 to 28.84 |
| Compact clean | 27.04 | 16.38 to 37.67 |

For each interval, including the last partial one, hold the smaller
or larger of the two bracketing speeds throughout. The two resulting
means show sensitivity to sampling. They cannot bound unsampled
extrema. Even the smaller estimate for the compact clean run exceeds
the larger estimates for both integrated-density runs. The compact
run is quieter than 47 by either measure. These are different grids
and different physics. A causal test needs matched inputs.

The [velocity history](../../explorer/README.md) uses these same
shell means. At the peak face step of each history the maximum mean
is 271.89 m/s in Run 47 (step 51), 19.18 m/s in Run 49 (step 38)
and 21.21 m/s in Run 55 (step 39). These steps also give the
largest shell means in the first 15,000 yr. In these runs the
averaging does not reverse the ranking. It can hide smaller peaks.
At Run 47 step 18 the fastest face moves outward at 15.01 m/s while
every shell mean remains negative. This happens at six samples in
Run 47 and none in Runs 49 or 54–55 during the first 15,000 yr.

## What the other branch establishes

The [formal IR response at the red velocity peak](../../z19-density/ir-response/README.md)
tests the equilibrium radiation assumption with the saved angular
history of Run 55.

The compact clean driver uses 100 shells to 22.55 pc (about 7,159
M☉), the red gas CSV, a static z19 halo, a flat inner density and
homologous infall. It samples temperature and molecular abundance
inside the plateau. Runs 54–55 use 200 shells, 20,000 M☉, uniform
plateau temperature and composition, and explicit line transport.
The compact initial checkpoint has nh2lev = 0. Both candidate
revisions use analytic H₂ cooling in the IR group and require a full
level array for the optional H₂ population update. The compact
trajectory cannot validate the resolved line calculation.

On Dec 13 the driver launched at 08:10:57 PST. Its literal banner
names 2cc0e3e. The two solver files changed at 07:32 and 54c5d2d
was committed at 08:16:49. Uncommitted edits could therefore have
been loaded. Without the launch tree the exact revision is unknown.
The commit targets trace-ion Newton updates at shocks, adds a parcel
Γ₁ floor at 0.8 and adds a finite difference test step. No evidence
here ties any of these to the startup wave. None is required for
the transport trial.
The [offline test of the Γ₁ floor](../../z19-wide/three-body/parcels/README.md)
checks the actual and gas-only responses on later Run 56 checkpoints.
The [four-history comparison](../../z19-density/branch-response/README.md)
separates that floor from the earlier pressure and heat-flux changes
on the red startup and in the original z = 19 cloud.

## Can the trace-ion initialization change affect the start?

The [offline comparison](../../../../scripts/cloud_waking.jl)
evaluates the first TR-BDF2 stage at each preceding checkpoint,
using the actual accepted duration. On this fixed grid the initial
predictor keeps the saved state. The snapshot includes transport
and chemistry in the species residual R. The estimate of a fraction
increase is −R divided by shell mass per stage time. The line
transfer changes the gas energy equation separately.

For all three prescriptions first exclude the same trace species
in highly ionized or deuterium-depleted material. Count entries
at or below 1e−16 among the remaining species (`tiny`). Compare
the following triggers before any clipping of the initial guess.

| Column | Revision | Maximum initial fraction x | Required estimated increase |
|---|---|---:|---:|
| narrow | Run 56 and red control | 1e−100 | > 1e−16 |
| previous | 2cc0e3e | 1e−18 | > 1e−16 |
| candidate | 54c5d2d | 1e−16 | > max(1e−16, 100x) |

Across [35 red steps](seeds-red.csv), no species passed even the
first size check. The [156 z = 19 steps](seeds-blue.csv) contain
15,266 eligible shell-species samples, with a maximum positive
estimated increase of 1.2144e−17 for He⁺ at shell 60 entering step 90.
None of the three rules would have lifted a fraction in these samples.
The value zero for zone and species denotes no positive estimate.
These tests apply the predicates to our states. They do not replay
the other agent's solver, rejected proposals, subsequent Newton
iterates or the active-set logic that may freeze positive increments.
Treat the sign of those increments as a separate ionization-front
test before adopting a new masking policy.

## The parcel floor may influence accepted states

The [exported parcel index](parcel.csv) provides evidence that the
compact clean calculation included a change like the one committed
in 54c5d2d. All 100 shells initially report Γ₁ = 0.8000000715 to
Float32 precision. Both earlier compact runs start with a range
of about 0.041–0.224. These earlier values come from separate runs.
They cannot be substituted for the missing raw response of the
clean calculation.

The smooth function in 54c5d2d maps a raw value of 0.8 to 0.80005.
It increases monotonically. If this function was used, a stored
value below that crossover implies a raw index below 0.8. The
[reader](parcel.py) rounds the crossover to the storage precision
and flags equality as ambiguous. Counts below the crossover in
the clean frames at steps 0, 10, 20, 30 and 40 are 100, 100, 77,
69 and 69 of 100. There are no ambiguous samples. The field feeds
both the sound speed and the buoyancy denominator. A floor this
active in saved states warrants testing beyond shock trial iterates.

The earlier change in 2cc0e3e weights parcel radiation pressure and
energy derivatives by τ²/(1+τ²) using the Rosseland optical depth
across a gas pressure scale height limited by radius. Our runs 54–55
retain the full thermal radiation response. Their 8,200 samples
span 1.33333–1.42287. This difference in closure prevents causal
attribution to the floor. Neither calculation establishes the
correct heat capacity of a dilute parcel. Compare the unmodified
response and radiative exchange times in [offline parcel tests](../../parcel-history/README.md)
before proposing a change to the coupled model.

## Face reconstruction trial

The [coupled red pair](paired/README.md) compares the two face
rules through exactly 15,000 yr with all H₂ lines active. The
central temperature spans 14.75 K in the control and 14.68 K
in the bounded trial. The first outward pulse is nearly identical
through the last shared sample at 4,801 yr.

The useful earlier change in 2cc0e3e bounds extrapolation on a
stretched grid. Its harmonic formula uses distances from the donor
centre to its faces. For edges [0,1,5,6] and linear data equal to
the cell midpoints [0.5,3,5.5], it gives slope 0.625 instead of 1.
Trial d7d3fffa keeps the original radius gradient and shares the
radiation face bound with density, specific energy and abundances.
Only extrapolations outside the adjacent values change. This is a
bound on a reconstructed scalar, with no guarantee of positivity
of a complete time update or of coupled composition constraints.

[Testing the saved states](faces.csv) from step 0 through 40 finds
110 of 8,159 density reconstructions outside their neighboring
interval, 90 specific energies, 401 chemistry entries and zero
nuclides. The largest correction relative to the larger neighboring
magnitude is 4.11e−5 for chemistry. No new negatives occur here.
Radiation already applied the bound at all 284 excursions. These
checks use accepted states. Trial iterates and intermediate stages
can differ.

## Reproduction

For the trace-ion comparison use the [red control](paired/README.md)
and the [Run 56 records](../../z19-wide/three-body/cost156/README.md).
Run the following once per solver using its original manifest,
input tables, complete checkpoint prefix and a fresh output directory.
Use LAST=35 and NAME=red for the control. Use LAST=156 and NAME=blue
for the earlier cloud.
The -O2 repeat of this diagnostic reproduced both -O0 tables
byte for byte.

```sh
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project="$SOLVER" \
  scripts/cloud_waking.jl "$TABLES" "$RUN" "$PIN/prefix.sha256" "$OUT" "$LAST"
cmp "$OUT/seeds.csv" "docs/verification/red/startup/seeds-$NAME.csv"
```

Run `python3 -B compare.py | cmp - summary.csv` and
`python3 -B compare.py --average | cmp - average.csv` here. For 47, run
`python3 -B scripts/red_reversal.py "$RUN47" 84` at repository root.
The first 41 rows agree with the earlier control. The other local
histories are the archived [49](../density/settling/history.csv)
and [54–55](../../continuum/angular/continued/core.csv) records.
For the other three histories take the first 37, 33 and 42 lines
respectively from each steps_eulerian.csv including the header, then
use `cut -d, -f1,2,12,14,20,26`. The extra step verifies coverage.
The raw prefix SHA-256 values in table order are

```
7d93539455c4ae3d299d6fb80c1e1aace35716f17db9ddd5dea88593c959bdfc
85b1f8b618de32e89825382705fcb23e955b6268f47cb05879533767eb87a608
11bd0afcc169e1e511647b62b4ee8c70ac2b931f53175058afe8cd8821719bf1
```

For the parcel table use the directory containing the three compact
explorer exports and the two red run directories.

```sh
python3 -B parcel.py "$COMPACT_EXPORTS" "$PARENT/export" "$CHILD/export" | cmp - parcel.csv
```

The compact clean step-zero checkpoint and inspected driver have
SHA-256 values

```
defc12782293852977f81900437ccc52dc0400c51c72dcea0525f4805970ad2e
71a42e106930a78a940b78b005b4525faa2d0ed387c4fe8d518249e7578e9066
```

For the face audit set TRIAL to the d7d3fffa project. From the
analysis repository root run the following in Bash.

```bash
files=()
for k in {0..40}
do
  run="$PARENT"
  if (( k > 27 )); then run="$CHILD"; fi
  files+=("$run/ck/ck_$(printf '%09d' "$k").h5")
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL" \
  scripts/cloud_face_bounds.jl "${files[@]}" | cmp - docs/verification/red/startup/faces.csv
```
