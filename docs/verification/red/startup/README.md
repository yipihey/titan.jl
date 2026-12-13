# Which red cloud has the quieter start?

Each curve begins at the red dotted ABN02 output. Run 56 begins at
the earlier blue output and already has outward motion at time zero.
It would answer a different question.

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

## What the other branch establishes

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

Run `python3 -B compare.py | cmp - summary.csv` here. For 47, run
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
