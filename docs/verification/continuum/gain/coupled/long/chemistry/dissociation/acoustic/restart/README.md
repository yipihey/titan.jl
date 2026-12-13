# Restarting while convection is active

The first-law parcel trial 44aef84 passed 183 of 184 production
checks. The 50-step restart reproduced the saved arrays, clock,
controller and timestep history bit for bit. The one failure was
the assertion that the final turbulent speed must differ from the
initial value. The [six-shell trial](parcel6.csv) began and ended
with zero speeds. Every interior face had negative superadiabaticity
at initialization and every accepted endpoint, 255 samples in all.
The nonnegative speed constraint permits this state.

This production fixture uses the red ABN02 profile, moving shells,
the z = 19 halo and analytic H₂ cooling. It is distinct from the
fixed-grid z = 19 calculation with coupled line transfer. Its
turbulent speeds test reproducibility under evolution. They do
not measure the actual speed of convection in the flagship cloud.

The [original six-shell run](original6.csv) has two unstable faces
at initialization. The table reports their contributions to the
acceleration of a parcel at rest on both solvers. By step 25,
at the common time 1.010006731761694e11 s, the peak turbulent
speeds are 118.94 and 0 cm/s. The sign change precedes any reload.
The two runs end at different physical times.

| Initial face | Original drive (cm/s²) | First-law drive (cm/s²) |
|---:|---:|---:|
| 2 | +5.71305e−9 | −1.26242e−9 |
| 3 | +6.37499e−8 | −1.72999e−8 |

## Why the checkpoint matters

The [24-shell trial](parcel24.csv) had six moving interior faces
at the halfway checkpoint. Its peak speed was 48.74 cm/s compared
with [170.27 cm/s originally](original24.csv) at exactly the same
time. At step 42 the last moving face in the trial came
to rest. A test that checks for activity only at step 50 misses
the period when the checkpoint must preserve nonzero velocities.

| Step | Maximum speed (cm/s) |
|---:|---:|
| 0 | 0 |
| 1 | 0.001206 |
| 25 | 48.7422 |
| 26 | 61.3071 |
| 28 | 74.2102 |
| 41 | 0.04689 |
| 42–50 | 0 |

Test revision 341bbab retains the requested run (six shells and
50 steps by default). It also runs the 24-shell, 50-step case
from the same initial profile, using a grid already exercised by
the semismooth Newton tests. It checks the velocity bits immediately
after reload and after every resumed step, plus all the original
comparisons of final state and timestep history. The fixed case
must have positive, changing speeds across steps 25 and 26. No
solver source, initial speed or error tolerance changed in 341bbab.

## Verification on 341bbab

All 341 production checks passed. The six-shell run reached
1.791868280402372e12 s and the 24-shell run reached
5.918925515229973e12 s. Both used 50 TR-BDF2 steps. The 24-shell
maximum speed changed from 48.742240017260045 to 61.30706089410933
cm/s on the first resumed step. All resumed speeds agreed bit for
bit with the uninterrupted calculation. The D4 radiation test
gave observed orders 2.067 and 2.098. The production process
was suspended during other checks. Its elapsed time is unsuitable
for benchmarking.

An independent 12-zone Eulerian run on the same revision reached
5,000,000 s after two steps with central temperature 252.9183075 K
and final relative energy imbalance 3.08e−13. The process peak was
6.02 GB including cold compilation. This checks the managed driver
and output path. It does not measure the memory cost per zone.

To repeat both checks, use a fresh CHECK directory and the installed
Julia 1.12.6 with `--compiled-modules=existing -O0 -t1` on the
launcher path. Leave the production selector and D2 overrides unset.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
bin/titan test production
bin/titan run eulerian --out "$CHECK" --nz 12 --steps 2
bin/titan status "$CHECK"
```

These tests use the original projection of the real part of Γ₁.
The [separate pressure trial](../thermal/phase/README.md)
also passed the active convection continuation test.

## Reproduction

Use analysis 1458c2c with Julia 1.12.6 and one thread including
BLAS. Set ORIGINAL to the instantiated checkout at 601792e and
PARCEL to 44aef84. Use a fresh OUT and set HERE to this directory.
The probe loads the production initial conditions, advances the
continuous calculation and samples the endpoint residual. The
probe itself performs no restart. Run the production suite separately
from checkout 341bbab to exercise checkpoint continuation.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir "$OUT"
for model in original parcel; do
  project="$ORIGINAL"
  if [ "$model" = parcel ]; then project="$PARCEL"; fi
  TITAN_GATES_ONLY=probe julia --startup-file=no --compiled-modules=existing \
    -O0 -t1 --project="$project" scripts/cloud_restart_probe.jl "$OUT/$model"
  for n in 6 24; do cmp "$OUT/$model/$n.csv" "$HERE/$model$n.csv"; done
done
```

Face numbers refer to the outer boundary of each shell. The
dimensionless sup column gives the buoyancy criterion. The drive
column is the local acceleration at zero speed, a² sup / ℓ in
cm s⁻², before drag and transport. Positive flux is outward in
erg cm⁻² s⁻¹. The clocks of the separate runs can diverge after
the adaptive step controller responds to their different states.
