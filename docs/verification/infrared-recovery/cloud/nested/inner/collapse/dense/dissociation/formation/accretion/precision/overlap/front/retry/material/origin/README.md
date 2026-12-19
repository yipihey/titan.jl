# Resolving pressure support at the origin

The first interior face needs a pressure drop of only **0.00474
Float64 spacings** to realize the initial fit. The pressure force there
is unresolved. The integrated core support does reproduce the requested
value. These are measurements on Run 100, before the [material flux
change](../README.md). No state, force or tolerance was altered.

## Which cloud was tested

The [original start archive](../../../../../../../../../../../../README.md)
contains the first 13 states of the 101-shell z = 19 calculation.
The independent Figure 2 audit checks the radial grid from zero,
gas mass, the static halo and its contribution to gravity, initial
temperature, chemical abundances, velocity anchors, CMB moments and
the inflow boundary. It checks interpolation against the digitized
curves, including the assumptions in the initializer.

The outer face encloses 20,000 M☉ of gas and about 463,445 M☉
of dark matter within 86.91 pc. The hottest shell starts at 1,001 K,
the last shell at 750 K and the reservoir at 715 K. The outer edge
is beyond the last velocity and temperature knots at 19,667 and
19,987 M☉, and beyond the last H₂ knot at 11,194 M☉. The initializer
holds the respective last plotted value there. The early z = 19
profile contains some outward velocities. The all-infall red profile
is a later epoch.

## Pressure calculation

The 72.48364088190752 M☉ argument selects the first enclosing face.
This gives face 84, enclosing 126.80 M☉ at 1.075166 pc. At each
interior face let A be its area, M the average of the neighbouring
shell masses and g the magnitude of gravity from gas plus halo.
The fit targets a pressure drop of f g M / A. Recover f independently
by dividing the pressure drop from shell 1 to shell 85 by the sum of
g M / A over all 84 faces. This yields 0.7342311881111494. The
initializer reported 0.7342311881111486.

The [initial profile](fit.csv) gives each target and realized drop
in units of the larger upward spacing of the two gas plus turbulent
pressures. At face 1 this unit is 6.46235 × 10⁻²⁷ dyn cm⁻², equivalent
to 155 times the local gravitational acceleration. Eleven of the
first twelve faces initially have zero represented drop. Face 10 has
two spacings for a target of 0.391. At face 12 the target is 1.098
spacings and the drop is zero. Rounding the final difference alone
cannot account for these departures. The fit, the stored state and
the EOS all contribute to the resolved pressure values.

## What moves

The [startup record](startup.csv) checks the pressure contribution
to the momentum equation on all 100 interior faces at steps 0–12.
All 1,300 recomputed accelerations agree with the Explorer after
rounding to Float32. The first face ranges from about −310 to +465
times gravity, with positive sign outward. By 514,985,351.5625 s
the largest absolute velocity change on faces 1–12 is 4.95 × 10⁻⁸
cm s⁻¹. For faces 1–84 the maximum is 0.816 cm s⁻¹. These are full
velocity changes, without attributing them to any one force.

The core moments weight accelerations by radius and dual mass and
assign only the inner half-shell at the outer cut. Pressure divided
by the gravity magnitude changes from 0.734231 to 0.734210.
The net moment includes transport, radiation and viscosity and changes
from −0.306562 to −0.306580. The result covers only 16.3 years.
The large relative force fluctuations close to the origin remain a
limitation for local interpretation and later stages need separate
checks. See the [later pressure study](../../../../../../../../../../../../../../../pressure-precision/README.md).

## Reproduction

In the verification checkout use Julia 1.12.6, Python 3.12 and HDF5 tools.
Set B to 90b34bd95d21c8233e516d23824f4ca0f993616b with the installed
manifest and LIT to the pinned H₂ and CIA data. Set d to this directory.

```sh
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$g" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$g/start.tar.xz" -C "$w" start/cloud101
root="$w/start/cloud101"
pin="$root/pin/prefix.sha256"
python3 -B test/check_initial_pressure.py "$root" "$pin" "$d/pressure.csv" "$w/results" 12
for f in fit startup; do cmp "$d/$f.csv" "$w/results/$f.csv"; done
julia --project="$B" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/cloud_initial_pressure.jl "$LIT" "$root" "$pin" "$w/pressure.csv" {0..12}
xz -dc "$d/pressure.csv.xz" |cmp - "$w/pressure.csv"
```
