# Does heat exchange amplify the central temperature difference?

At step 317 in [Run 32](../stop/), the inner gas was at 6,831 K
and the next shell at 2,107 K. The first interior face carried
5,410 erg cm⁻² s⁻¹ inward. With both volumes fixed, a small
additional heat transfer into the hotter gas **increases** the
inward power. If the face moves to maintain the existing gas
pressure difference, the same perturbation **reduces** it.

The times matter. Step 317 lasted 9.27 s and the central sound
crossing took 2,388 s. The [temperature change](../stop/acoustics.csv)
corresponds to 13.94 in ln T per sound crossing at that step's mean
rate. This gas is evolving too rapidly to assume instantaneous
pressure adjustment. The actual pressure difference is substantial,
2.86e−4 dyn/cm². Neither probe imposes hydrostatic equilibrium.

## Endpoint response in Run 32

Positive rates mean the inward power increases with the imposed heat
transfer. Both columns come from the same [saved states](donor/pair.csv)
at the smallest tested perturbation. Units are inverse seconds.

| Step | Inner T (K) | Fixed volume | Fixed gas pressure difference |
|---:|---:|---:|---:|
| 289 | 3,068 | −3.78e−4 | −3.09e−4 |
| 304 | 4,156 | −1.57e−3 | −1.34e−3 |
| 316 | 6,471 | −1.36e−3 | −4.50e−3 |
| 317 | 6,831 | +2.97e−3 | −3.95e−3 |
| 320 | 7,359 | +1.75e−2 | −2.12e−3 |
| 324 | 7,883 | +4.97e−2 | −2.78e−5 |
| 345 | 10,409 | +1.10 | −0.340 |

With fixed volumes the sign changes between steps 316 and 317.
The central gas was already heating rapidly at 316. The positive
response alone cannot explain the onset. With pressure adjustment
all 18 sampled responses are negative. At 317 the signed contributions
from buoyancy, eddy heat loss and changing face area are −0.01255,
+0.00438 and +0.00422 s⁻¹. Leaving out the area term would
overstate damping. At 324 the net rate is small relative to the
individual terms.

## What is held fixed

Keep the masses of the two shells, composition, velocities, group
energy densities and outer radius fixed. The unperturbed center
remains at zero. The test uses only the convective face power in
the diagnostic residual that prepares the H₂ line solve. It excludes
time evolution, line response, reactions changing abundances and
the dynamical response of turbulence. Thermodynamic derivatives,
opacity and parcel properties are recomputed at each perturbed
state. No perturbation is written to a checkpoint.

Let q be heat added to the inner shell and removed from the outer
one. Take derivatives with respect to the two fractional temperatures
and the volume gained by the inner shell in units of the smaller
volume. Recompute density from mass and spherical shell volume.
For the [fixed-volume comparison](../../../../../../../thermal/),
set dV₁ = dV₂ = 0. For the pressure constraint solve

    m₁ de₁ + p₁ dV₁ = dq
    m₂ de₂ + p₂ dV₂ = −dq
    dp₁ − dp₂ = 0,  dV₂ = −dV₁

Here e is gas specific internal energy and p is the gas pressure.
The total gas energy changes by −(p₁ − p₂)dV₁ in the second
experiment. This work term matters when the pressures differ.
We do not constrain turbulent or radiation pressure. This virtual
displacement measures a partial response on a moving surface.
It is not the trajectory of a fluid element in the Eulerian run.

The measured rates are −d(AF)/dq, where A is area and F is the
outward convective flux. The column `fixed_rate` uses fixed volumes.
The column `rate` uses the pressure constraint and includes −F dA/dq.
The three fractional responses correspond to dq equal to the smaller
pV, used as a normalization for the linear solve. The finite
differences themselves use much smaller fractional displacements.
The condition number is for the dimensionless matrix after scaling
the heat rows by that energy and the pressure row by max(p₁,p₂).

## Numerical checks

The analytic test uses two ideal gases of unequal mass with an
area that varies linearly with volume. It checks both heat capacities,
the sign of the feedback and the face area term. On the cloud, repeat
the [earlier perturbations](../../../../../../../thermal/) of 2⁻¹²
and 2⁻¹³ and add 2⁻¹⁴. In Run 32 the last halving changes the
fixed-volume rate by at most 2.66e−7 fractionally and the
pressure-constrained rate by at most 3.69e−5. No signs change
with perturbation size. These are local derivative checks. They
give no convergence order for the cloud simulation.

## Changing the pressure used for buoyancy

The [trial with the evolved radiation stress](../buoyancy/) changes
the background pressure gradient and pressure scale height. It keeps
the equilibrium radiation terms in the parcel derivatives. Its parent
solver reproduces all 54 original derivative rows and the four
[face checks](donor/balance.csv) byte for byte. This controls for
the other changes to transport between the solver revisions.

With the [trial operator](buoyancy/pair.csv) on those same Run 32
states, both rates are negative at 304 and positive at 309 (4,957 K).
Steps 305–308 were not sampled. At 317 the fixed-volume rate is
+0.01447 s⁻¹ and the pressure-constrained rate is +0.00654 s⁻¹.
The latter has a much smaller damping contribution from buoyancy
(−0.00314), nearly unchanged eddy loss response (+0.00438) and a
larger area contribution (+0.00530), all in s⁻¹. The constrained
response is negative again at 336 and 345.

The choice of background pressure affects the local feedback even
before the rapid rise in temperature. A coupled run must also allow
the flow, composition, radiation and turbulent energy to respond.
These calculations cannot tell us whether the trial improves that
evolution.

## Independent collapse with reconstructed radiation work

[Run 33](../../) also develops rapid heating with the equilibrium
pressure convention. In this run the [pressure-constrained response](face/pair.csv)
becomes positive. Inverse seconds are used throughout the last four columns.

| Step | T₁ (K) | Fixed volume | Flux contribution at moving face | Area contribution | Total at moving face |
|---:|---:|---:|---:|---:|---:|
| 296 | 7,149 | +0.01246 | −0.00727 | +0.00712 | −0.00015 |
| 297 | 7,371 | +0.02054 | −0.00921 | +0.01050 | +0.00129 |
| 301 | 7,854 | +0.04999 | −0.01794 | +0.02268 | +0.00474 |

At all five positive endpoints from 297 through 301 the inward
flux per unit area decreases under the pressure constraint. The
area grows enough to increase total inward power. On the actual
fixed grid the area is constant. The fixed-volume rate changes
sign earlier, between 292 (6,377 K) and 293 (6,598 K).

The [checks](checks.txt) compare rates with the time available.
For consecutive samples with a positive final rate, sum rate × dt
using the left endpoint, right endpoint and their average. Use
accepted durations, skipping gaps in the sample. The interval from
292 to 301 spans 23.17 s and gives fixed-volume sums of 0.129,
0.214 and 0.171 respectively. From 296 to 301 just 4.33 s elapse.
The corresponding pressure-constrained sums are 0.00543, 0.01034
and 0.00789. These dimensionless estimates are sensitive to sampling
and omit all other faces and sources. They are neither bounds nor
growth factors for the coupled instability. All signs are unchanged
across the three perturbations.

## Reproduce

Use absolute paths. Set HERE to this directory, RUN32 and RUN33 to
the original [cloud directories](../../) and OUT to a new directory.
Use the same Julia 1.12.6 environment with these clean solver projects.

| Variable | Solver revision | Background pressure |
|---|---|---|
| DONOR | 2596df8 | Equilibrium |
| CONTROL | 27876c9 | Equilibrium |
| TRIAL | 6e05d49 | Evolved |
| FACE | af78d1e | Equilibrium |

Run from the analysis checkout. Its scripts use the active solver's
background pressure in the phase and eddy checks. Older eddy reports
always used equilibrium pressure for the flux and local acceleration,
even when the selected solver used evolved radiation stress.

```sh
set -e
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir "$OUT"
run_probe() {
  julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$project" "$@"
}
for name in donor control buoyancy face
do
  root="$RUN32"
  manifest="$HERE/../prefix.sha256"
  mode=eq
  set -- 272 289 304 309 310 311 312 313 314 315 316 317 318 320 324 328 336 345
  case "$name" in
    donor) project="$DONOR" ;;
    control) project="$CONTROL" ;;
    buoyancy) project="$TRIAL"
      mode=field ;;
    face) project="$FACE"
      root="$RUN33"
      manifest="$HERE/../../face/prefix.sha256"
      set -- 272 277 281 285 288 289 290 291 292 293 294 295 296 297 298 299 300 301 ;;
  esac
  run_probe test/test_cloud_pair.jl
  run_probe test/test_cloud_thermal.jl
  run_probe scripts/cloud_pair.jl "$root" "$manifest" "$OUT/$name" "$@"
  case "$name" in
    face) set -- 272 277 285 295 297 298 299 300 301 ;;
    *) set -- 272 289 304 345 ;;
  esac
  run_probe test/check_cloud_pair.jl "$root" "$manifest" "$OUT/$name/check" "$mode" "$@"
  expected="$HERE/$name"
  if [ "$name" = control ]; then expected="$HERE/donor"; fi
  cmp "$expected/pair.csv" "$OUT/$name/pair.csv"
  cmp "$expected/balance.csv" "$OUT/$name/check/balance.csv"
done
python3 -B test/check_pair_response.py "$OUT/donor/pair.csv" "$OUT/buoyancy/pair.csv" \
  "$OUT/face/pair.csv" > "$OUT/checks.txt"
cmp "$HERE/checks.txt" "$OUT/checks.txt"
```
