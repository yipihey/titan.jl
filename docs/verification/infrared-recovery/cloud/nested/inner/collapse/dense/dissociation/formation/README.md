# What triggers the protostar flag on a finer grid?

Titan's fixed search distance of six faces delays the flag by **33
accepted steps, or 1.61 days**, on Run 101. It covers less radius when
each shell is bisected. The density and H₂ part of the test passes
at 6,618 K on this grid, close to 6,679 K on Run 100. On Run 101 the
saved flag first appears at 17,493 K. This difference cannot establish
that the physical formation temperature depends so strongly on resolution.

[All 93 observations](onset.csv) · [Replay data](samples.tar.xz) ·
[Checksums](inputs.sha256) · [Dissociation history](../README.md)

See the [Run 102 timestep replay](controller/README.md) for the
temperature and radiation error terms later in the collapse.
The [Run 102 accretion budget](accretion/README.md) separates fixed-radius
mass gains from the four outward changes of selected face.
The [nested-grid accretion comparison](apertures/README.md) follows
the first reversal of inner gas motion through common spheres and
measures its sensitivity to the artificial viscosity length.

## Three relevant samples

Face numbers below count shell outer edges, starting at 1. The solver's
array index also counts the origin and is one larger. The slow region
extends out through consecutive faces with |u| below 0.25 times the
larger adjacent sound speed and inner density at least 10⁻¹⁰ g cm⁻³.
This differs from the Mach 0.1 core. The first sonic face uses the
smaller adjacent sound speed.

| Measurement | Run 100, 576 | Run 101, 578 | Run 101, 611 |
|---|---:|---:|---:|
| Central density (g cm⁻³) | 0.000369 | 0.000345 | 0.00401 |
| Central H nuclei in H₂ | 0.2491 | 0.2493 | 0.0490 |
| Last slow face | 14 | 28 | 26 |
| First inward sonic face | 20 | 38 | 32 |
| Bracketing radii (R☉) | 2.425–3.140 | 2.131–2.425 | 0.982–1.117 |
| Velocity change across the search interval / sound speed | 0.918 | 0.703 | 0.675 |
| Largest adjacent inward speed increase / same sound speed | 0.202 | 0.091 | 0.202 |
| Pressure force / inward gravity at sonic face | 0.685 | 0.764 | 1.127 |
| Artificial viscosity / inward gravity there | 0 | 0 | 0.076 |
| Maximum static imbalance / gravity in Mach 0.1 core | 0.037 | 0.144 | 0.055 |
| Original protostar flag | yes | no | yes |

The first two columns compare similar **chemical stages**. They are
3.36 days apart in physical time, with Run 101 earlier. Even at a
similar stage the two grids differ in core support. Static imbalance
uses pressure, gravity and radiation. Motion also depends on advection,
time dependence of the dual mass and viscosity. None of these samples
by itself proves hydrostatic balance.

## Separating the diagnostic from the dynamics

The original criterion requires an atomic centre and either a velocity
jump or a dense, extended slow region. The latter fallback at 10⁻² g cm⁻³
was inactive throughout these samples. The atomic test requires either
10⁻³ g cm⁻³ or 10⁻⁴ g cm⁻³ with less than 25% of H nuclei bound in H₂.
The observer searches outward for inward sonic flow and tests a speed
increase above half the sonic face sound speed **from the slow edge**.
All three samples pass this velocity test if the search reaches the
sonic face. All intervening velocities point inward.

The original six-face search on Run 100 spans the same logarithmic
radial distance as twelve faces on Run 101 within the bisected region.
This is an offline sensitivity test. On the refined run the first sonic
face at 578 lies ten faces from the slow edge. The twelve-face version
and a search through the full common region agree on all 93 saved
states when the coarse grid retains six faces. The original criterion
differs on Run 101 steps 578–610. The inferred mass one face inside the
sonic transition at 578 is 0.000948 M☉. It is absent from the saved
surface series. The criterion is read by diagnostics and milestone
selection, with no feedback to the physical solve.

The synthetic test sets u = −r in units where the sound speed is one.
It contains no velocity discontinuity. The coarse search flags a shock,
the refined six-face search fails, and the twelve-face search flags it
again. Widening the window therefore cannot serve as a validated shock
detector. The [moving-frame comparison](transport/README.md) finds
that the first sonic crossing retreats faster than the gas there at
the early chemical threshold on both grids. The later dissipation
still depends on resolution. Keep the original flags as diagnostics.

## Verification and replay

The compact archive contains the two input configurations, solver
provenance and pinned ledgers, every sampled explorer profile, native
face and surface tables, and checkpoints immediately before and at the
three crossings. Run 100 covers 561–604 and Run 101 covers 564–612.
The full local slices were checked against all 93 checkpoint digests.
The compact check verifies the six retained checkpoints and both
milestones. It checks surface scalars and all six momentum fields at
the precision of the explorer on 5,112 inner faces across the samples.
The radius of each coarse face must match its refined counterpart exactly.

Use Python 3.12 and XZ in the verification checkout.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/samples.tar.xz" -C "$w"
python3 -B test/test_inner_formation.py
for n in 101 137; do
  python3 -B test/check_cloud_surface.py "$w/table$n" "$w/cloud$n/pin/diagnostics.csv" --balance > "$w/static$n.csv"
done
python3 -B test/check_inner_formation.py --selected "$w" "$w/onset.csv"
cmp "$d/onset.csv" "$w/onset.csv"
```

Use the [original solver checkouts](../../README.md#reproduction)
and tables H, Z and LIT with Julia 1.12.6. Recompute all six transition
states in a fresh workspace after the commands above.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
for range in "101 575 576 36" "137 577 578 72" "137 610 611 72"; do
  read -r n lo hi count <<< "$range"
  solver=$H
  if [ "$n" = 137 ]; then solver=$Z; fi
  args=()
  if [ "$hi" = 578 ]; then args=(--unflagged); fi
  s="$w/cloud$n"
  julia --startup-file=no --project="$solver" --compiled-modules=existing -t1 -O0 \
    scripts/cloud_surface.jl "$LIT" "$s" "$s/pin/prefix.sha256" "$w/trial$hi" \
    "$lo" "$hi" "$count" "${args[@]}"
  for f in surface faces; do
    awk -F, -v a="$lo" -v b="$hi" 'NR==1 || $1==a || $1==b' "$w/table$n/$f.csv" | cmp - "$w/trial$hi/$f.csv"
  done
done
```

To recapture the full input windows, use `scripts/cloud_slice.py`
with the original run directory, first and last step and a new destination
`cloud101` or `cloud137`. Copy the respective
`milestones/protostar_criterion.h5` to the corresponding relative path.
Run the Julia command above once per complete window without the
unflagged option, writing to `table101` or `table137`. Omit
`--selected` when checking the full dataset.

The explorer history **Central density and H₂ criterion** exposes the
first part of the flag separately. Equalities in rounded profiles that
could change the answer leave gaps. A 375-pixel browser replay on the
two managed runs checked the exported history and radial forces at all
93 sampled steps, including the first native detection and the
comparison with the preceding core. With an active local viewer and
Playwright installed, use the private base URL and its run identifiers.

```bash
export NODE_PATH=$(npm root -g)
node test/explorer_surface.cjs "${URL}?run=run100" "$w/table101/surface.csv"
node test/explorer_surface.cjs "${URL}?run=run101" "$w/table137/surface.csv"
```
