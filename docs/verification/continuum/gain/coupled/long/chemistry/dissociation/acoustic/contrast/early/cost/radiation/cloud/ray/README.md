# Does the radiation at the centre follow the gas temperature?

At the end of [Run 33](../) the innermost gas is at 10,371 K.
Its equilibrium radiation energy density aT⁴ is 87.54 erg/cm³.
The six evolved groups sum to 1.40e−6 erg/cm³ in this shell.
Titan uses equilibrium radiation in the convective parcel
derivatives. A stationary ray through the saved cloud gives a
temperature response just 6.87e−10 times the equilibrium slope.
This result depends on the spectral resolution and on how the
opacity enters the calculation.

## The H I threshold splits a group with very different optical depths

The default group 4 begins at 13.58993546844375 eV to include the
dissolved Lyman continuum. Titan's H I ground-state cross section
is zero up to 13.59843449 eV. Separate the existing opacity
quadrature at this second energy. Use the original spectrum, weights,
populations and cross sections. Each side has a Rosseland optical
depth across the radius of the first shell. The central table
shows two independent runs, [32](donor/edge.csv) and [33](face/edge.csv).

| Run / step | T (K) | Below edge | Above edge | Whole group | Absorption in energy row |
|---|---:|---:|---:|---:|---:|
| 32 / 317 | 6,831 | 5.47e−5 | 7.04 | 0.00456 | 7.10 |
| 32 / 345 | 10,409 | 5.47e−5 | 6.39 | 0.00765 | 6.67 |
| 33 / 265 | 3,111 | 1.71e−4 | 13.54 | 0.00593 | 13.17 |
| 33 / 293 | 6,598 | 6.93e−5 | 7.97 | 0.00555 | 8.02 |
| 33 / 322 | 10,371 | 6.92e−5 | 7.20 | 0.00964 | 7.51 |

Write a and b for the sums of dBν/dT times quadrature weight
below and above the threshold. The combined depth is

    τ = (a + b) / (a/τ_lo + b/τ_hi).

At 33 / 322 the eight nodes below threshold account for 0.717%
of a + b and 99.867% of the denominator. This is why the group
appears transparent in the angular sweep despite strong ionizing
absorption. The energy row uses a different average. Recombining
the partial depths recovers the solver value to 6.08e−16 relative
or better over all 22 endpoints. This verifies the decomposition
of the existing quadrature. At low temperatures even the derivative
weights in the high-energy tail can be poorly resolved. No
quadrature convergence follows from recombination.

## Temperature perturbation

Use the reflection symmetry at the origin. All incoming directions
there follow equivalent radial rays. Integrate from the CMB
boundary inward with constant coefficients in each shell. In units
of energy density U = 4πI/c, one segment gives

    U_out = U_in exp(−τ) + [4π S/c] (1 − exp(−τ))
    S = (η + σ_s c E) / [4π (κ_P + σ_s)]
    τ = ρ χ_R Δr.

Here η is the mass emissivity, E the evolved group energy density,
σ_s the scattering opacity and κ_P the net Planck absorption
opacity. The angular solver uses this source and extinction with
a Bézier interpolation. This independent integral uses constant
sources and a fixed scattering field. It does not solve for the
time-dependent moments. In particular the incident intensity at
the edge of the central shell is held fixed.

Change just T₁ by ±h T₁. Recompute gas pressure, opacities and
emissivities with fixed composition, density, velocities, geometry
and radiation fields. Use centred differences per unit ln T at
h = 2⁻¹², 2⁻¹³ and 2⁻¹⁴. Difference the emitted and removed
intensities separately so the incident background cancels.

In the [group files](face/groups.csv), added and removed are
the two changes to incident U across the first shell. Outgoing is
the result at the origin. Emitted and absorbed are the separate
local terms ρη Δr/c and ρ κ_E E Δr of the radiation energy row,
integrated for one light crossing. The line column is Λ Δr/c
from the additional multigroup sources. Coupled H₂ line transfer
has its own energy channel. The corresponding logarithmic slopes
are formal, continuum and extra_line. All have units erg/cm³.

The [sums for Run 33](face/response.csv) and [Run 32](donor/response.csv)
give the formal slope relative to 4aT⁴ and the derivative of
isotropic radiation pressure relative to that of gas pressure.
At 33 / 322 the latter ratio is 7.47e−5. The formal energy slope
is 2.41e−7 erg/cm³. The local continuum term gives 1.73e−4 erg/cm³
over one light crossing and omits transport. Group 4 dominates
both. The last step lasted 0.00935 s compared with 0.0696 s for
light to cross the inner radius. Neither estimate predicts the
evolved change in radiation energy during the step.

The [checks](checks.txt) show less than 4e−6 fractional change
in the total formal slope on the last halving. This calculation
does not measure a parcel moving at constant pressure or establish
a replacement for its heat capacity. A fresh coupled spectral
refinement is needed before attributing any heating to the grouping.

## A separate radiation group for the threshold

Solver 508cccb adds `--split-h-edge` for fresh ABN02 runs.
The option inserts the ground-state threshold without moving any
of the six-group boundaries. The group covering the narrow interval
is number 4. The H I ground continuum begins in group 5. The new
grid gets its own opacity tables, atomic data and line calculation.
The partial depths above are diagnostics of the six-group opacity
and may differ from those on a new grid. The initial energy seed
is 1e−35 erg/cm³ for each group in the extreme Wien tail. The extra
seed is 1.50e−28 of the initial total radiation energy but doubles
the initial energy summed over the two parts of the old group 4.
The sensitivity of the early high-energy spectrum needs separate
verification.

The first small run exposed a labeling error. Revision 508cccb
used six fixed group names. Revision 349cdf1 records the actual
energy ranges, includes group 7 in the Explorer and skips group
overlays with incompatible descriptions. Use the latter revision
for new calculations. The 12-shell example exercises the coupling
and output path only. No scientific inference about collapse
follows from two early steps.

Use the same tables and Julia installation as in the parent
directory. For these short tests the julia executable in PATH
uses `--compiled-modules=existing -O0 -t1`. Run in the solver
checkout with a new SMALL directory.

```sh
bin/titan list-problems
python3 -B test/test_supervisor.py
bin/titan test smoke
bin/titan run z19 --nz 12 --steps 2 --every 1 --snap 1 --compatible-gravity-work \
  --split-h-edge --h2-tables "$TABLES" --out "$SMALL"
bin/titan status "$SMALL"
```

The [saved test](small/prefix.sha256) at
349cdf1a34370a21b34b27fe2aac8e9f7bf16b93 reached 5.0e6 s. The
[step history](small/solver.csv) records three H₂ transfers and
one reuse on each step. The second step took 2.34 s and allocated
131 MB. Peak RSS including compilation was 6.21 GB. The signed
[imbalance](small/conservation.csv) on that step was −2.47e36 erg,
about −0.00127 of the H₂ energy leaving the domain. The global
relative residual of 2.62e−17 uses a much larger normalization.
Neither the first step with compilation nor the second step alone
is a throughput benchmark.

For the metadata regression run the same two steps at 508cccb
in a separate directory OLD. Use the original two-step exports.
All three checkpoints agreed in HDF5 comparison. The physical
histories and the numerical profiles matched byte for byte.

```sh
for n in 0 1 2
do
  h5diff "$OLD/ck/ck_00000000$n.h5" "$SMALL/ck/ck_00000000$n.h5"
done
for f in diagnostics.csv h2_stages.csv conservation.csv radiation_budget.csv export/frames.f32
do
  cmp "$OLD/$f" "$SMALL/$f"
done
```

Run the browser check from the analysis checkout. Set SIX to a
six-group control with a step-zero snapshot. The test used the
two-step eulerian check from [Run 34](../combined/). Supply the
printed loopback address as URL in a second terminal with Playwright
and Chromium available. The [desktop and touch checks](small/explorer.txt)
compared 84 exported log energies per layout with the Float32
profile. They also checked the changed labels and the warning
about incompatible spectral overlays.

```sh
bin/titan explore "$SMALL" "$SIX"
python3 -B scripts/explorer/verify.py "$URL" run1 "$SMALL"
node test/explorer_edge.cjs "$URL" "$SMALL"
```

## Reproduce

Use the [same environment](../) and original run directories
DONOR and FACE. Set RW to a clean 2596df8 checkout and RF to
af78d1e. Start in the analysis checkout. HERE is this directory
and OUT a fresh path. Use absolute paths.

```sh
set -e
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
for name in donor face
do
  if [ "$name" = donor ]; then
    project="$RW"
    run="$DONOR"
    set -- 20 222 272 289 304 309 316 317 324 345
  else
    project="$RF"
    run="$FACE"
    set -- 20 222 265 277 285 292 293 297 301 310 318 322
  fi
  julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$project" -e '
    include("test/test_cloud_ray.jl")
    ray_history(ARGS[1:3]...,parse.(Int,ARGS[4:end]))' \
    "$run" "$HERE/../$name/prefix.sha256" "$OUT/$name" "$@"
  for f in edge groups response
  do
    cmp "$HERE/$name/$f.csv" "$OUT/$name/$f.csv"
  done
done
python3 -B test/check_cloud_ray.py "$OUT/donor" "$OUT/face" > "$OUT/checks.txt"
cmp "$HERE/checks.txt" "$OUT/checks.txt"
```
