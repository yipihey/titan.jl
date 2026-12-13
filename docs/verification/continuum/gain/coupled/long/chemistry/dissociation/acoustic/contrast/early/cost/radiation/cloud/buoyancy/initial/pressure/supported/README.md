# A controlled pressure fit with convection active

[Follow the fitted cloud to 4.337 Myr](collapse/) for a comparison
at the same physical time and at six peak density thresholds.

[Run 39](reference/) at 26e42dd950227ea71ab4be0c5ca77845ae255df8 uses the
original equilibrium radiation contribution to the ambient pressure for
buoyancy. [Run 40](evolved/) at 118d81a3e89cc260a61a5c2d1f17312fdc0249aa
uses gas pressure plus the evolved radial radiation stress in the buoyancy
gradient, as in [Run 36](../../../). Both retain equilibrium radiation in
the moving parcel response and the same radiative loss prescription.
Both use the accelerated H₂ solver. There is no density switch, convection
cutoff or cap on heat flux.

## Initial data

The [first comparison](../../) shows the original density inversion.
The [flat pressure test](../) could remove the sign reversals but would
provide little inner support. Titan v1's z19 treatment in
`archive/julia/popiii_run_body.jl` integrated a hydrostatic interior and
suppressed its velocity. This trial keeps the measured T, H₂ and signed
velocity as functions of gas mass. It changes the mass-radius relation
inside one selected face at initialization only. This is a sensitivity
experiment, with no measured nonthermal pressure.

The requested matching mass 10^1.86024 M☉ corresponds to the maximum
outward velocity in panel E. On the 100-shell logarithmic grid the first
face enclosing that mass is face 87 at 0.936148 pc and 92.70491 M☉.
This choice brackets the central reversal and leaves the outer infall
profile unchanged. Its sensitivity to sampling merits further study.
The two [initial states](shared.csv) agree over all exported arrays and
components including the recalculated molecular populations. The
[radial audit](initial.csv) checks the unmodified exterior mass curve,
integrated shell masses, velocity, species, temperature, CMB and gravity.
The total initial mass, halo, boundary and mesh match Run 34.

Each pressure drop in the fitted region offsets a common fraction f
of gravity in the discrete momentum equation, including the halo.
The mass constraint and pressure of the exterior neighbour give f =
0.75884634. Central density decreases by 2.22% to 3.47464e−21 g/cm³.
The sum of positive shell mass changes is 3.17 M☉. Some mass moves outward.
The largest absolute fractional shell density change is 24.0%.
The fit does not hold the cloud static. Integrated pressure support
inside face 87 changes only from 0.76675 to 0.75885. The corresponding
sum of absolute net accelerations weighted by dual mass and radius
falls from 0.64949 to 0.29511 in units of the gravity moment.

Close to the origin the required pressure drops are smaller than the
spacing of representable pressures. At initialization 11 of the 87
fitted faces have zero pressure acceleration including the first ten.
The pointwise first-face support ratio still fluctuates sharply later.
The fit cannot resolve that numerical problem.

## Matched comparisons

The [Run 34 and 39 samples](original.csv) are at identical physical
times. At 421.36 years (step 20) the peak absolute temperature change
from the respective initial values inside face 87 falls from 13.04 K
to 0.0653 K. The velocity change diagnostic falls from 7.31e38 to
3.82e37 erg. It measures one half of the dual-mass weighted sum of
squared changes in face velocity, including the full dual cell at
face 87. It includes physical motion and does not isolate oscillations.

Each CSV uses cgs unless the field names specify pc or solar masses.
Pressure and net are signed moments divided by the gravity magnitude.
For these two moments the matching face contributes only the half
belonging to its inner shell. Peak heating is the largest magnitude
of the exported convective heat rate per gram. A missing peak location
means all rates are zero. T83, T84 and w83 refer to the two shell
temperatures and their shared turbulent speed at the Run 36 failure site.

## Why this changes the startup

The [initial parcel replay](onset.csv) holds velocity and temperature
at their initial profiles. For a stationary convective field the loss
and drag vanish and the signed local forcing in the turbulent velocity
equation is g ℓ A / (8 d) using the [notation here](../../../drivers/).
An initially zero speed stays on the inactive branch for negative
forcing in the absence of neighbouring transport.

Only face 83 of the twelve inspected faces (76–87) has positive local
forcing in the original cloud. There the outward log density difference
is +0.40187. The implied linearized density deficit exceeds unity for
both background pressure choices. After the fit the log density
difference is −0.07803 and all twelve faces have negative forcing.
At face 83 the local source changes from +1.21e−9 to −2.71e−10 cm/s²
with equilibrium background pressure, and from +1.24e−9 to −2.46e−10
cm/s² with the evolved stress. This removes the initial drive at the
suspect location. It does not validate heat transport when that drive
is positive or as the cloud evolves.

## Same physical time as the Run 36 split

At 43,247,019,539.667015 s (1370.415 yr), [Run 36 and Run 40](evolved.csv)
have taken 69 and 23 steps respectively. The peak absolute change in gas
temperature inside the join is 4007.95 K in Run 36 and 0.2143 K in Run 40.
Shells 83 and 84 are at 23.06 and 4187.07 K in Run 36 and 178.47 and
179.00 K in Run 40. In the fitted cloud w at the shared face is zero.
The peak absolute heating rate falls from 1.82e5 to 4.50e−17 erg g⁻¹ s⁻¹.
The inner pressure moment is 0.7570, yet the first-face support is −94.3.
The latter is a local warning even when the integrated force looks plausible.

At that time the [two fitted clouds](paired.csv) differ by at most
7.23e−10 K across all shells. This agreement tests a regime with
negligible convective heat transport. A useful next test of the parcel
physics requires a region of positive buoyancy with finite heat exchange.
The fitted initial condition is a separate experiment, with no calibrated
model for unresolved stresses. Retain the original profiles as controls.

## Reproduction

Use Julia 1.12.6, the recorded manifests and the original line tables.
Run once per solver revision above from a clean checkout with a fresh
output path. Julia on PATH used `--compiled-modules=existing -O2 -t1`.
The [reference](reference/) and [evolved](evolved/) records cover
steps 0–23 with checkpoint hashes. The reference also includes the
later [continuation](collapse/).

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --support-msun 72.48364088190752 \
  --every 1 --snap 1 --steps 128 --until 43247019539.667015 --wall 3600 --out "$OUT"
```

From the analysis checkout set HERE to this directory, RUN34 through
RUN40 for the runs used below to their managed directories, and
RUN40_SOLVER to the Run 40 checkout. These checks use the retained
runs on the original machine. For a new experiment compare the physical
fields and times independently of file hashes.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$RUN39" 23 "$HERE/reference"
python3 -B scripts/cloud_prefix.py "$RUN40" 23 "$HERE/evolved"
python3 -B scripts/abn02_initial.py "$RUN39" 1 20 | cmp - "$HERE/initial.csv"
python3 -B scripts/abn02_initial.py "$RUN40" 1 23 | cmp - "$HERE/initial.csv"
python3 -B scripts/abn02_support.py "$RUN34" "$RUN39" 0 1 10 15 18 19 20 | cmp - "$HERE/original.csv"
python3 -B scripts/abn02_support.py "$RUN36" "$RUN40" 0 1 10 69/23 | cmp - "$HERE/evolved.csv"
for pair in 000000000/shared 000000023/paired; do
  f="ck/ck_${pair%/*}.h5"
  python3 -B scripts/compare_cloud_states.py "$RUN39/$f" "$RUN40/$f" | cmp - "$HERE/${pair#*/}.csv"
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$RUN40_SOLVER" \
  scripts/abn02_onset.jl "$RUN34" "$RUN39" | cmp - "$HERE/onset.csv"
```
