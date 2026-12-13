# Comparison near a peak density of 2.25e−15 g cm⁻³

Extend the [six earlier density crossings](../) with the first
brackets of 1e−15 and 2e−15 g cm⁻³ in three independent histories.
At the first accepted endpoint above 2e−15 the peak densities happen
to agree to within 1.75%. This avoids interpolating a nonlinear
temperature history. Times, peak locations and central densities
still differ.

| Run | Step | Peak ρ | Central ρ | T at peak (K) | Central T (K) | Central convection / H₂ loss |
|---|---:|---:|---:|---:|---:|---:|
| [34 original](34.csv) | 243 | 2.28786 | 1.24319 | 683.98 | 1258.65 | 1.0145 |
| [37 smooth](37.csv) | 243 | 2.24868 | 1.34358 | 688.93 | 1152.95 | 1.0064 |
| [39 pressure fit](39.csv) | 114 | 2.25159 | 2.25156 | 690.14 | 690.15 | 8.55e−9 |

Densities are in units of 1e−15 g cm⁻³. Gas temperatures and density
maxima use double-precision checkpoints. Each grid starts at zero
and its first positive radius is 2.0871e9 cm. The last column compares
two instantaneous powers in the first shell. It omits other terms
in the energy equation. The central temperature excess on the
original reconstruction persists on the smooth grid. The fitted
cloud's central temperature differs from that at maximum density
by 0.009 K. The [profile record](centre.csv) retains Float32 precision.
Several near-central densities tie at this precision, so the reported
peak shell can differ from the checkpoint value.

Run 39 has the same configuration and halo boundary files as Run 34.
The source changes include an accelerated H₂ formal transfer solve
as well as the initialization. The experiment supports sensitivity
to how the cloud is prepared. It cannot isolate the cause of late
central heating, establish mesh convergence, or supply the 3D
stress lost in spherical averaging. The fit is a research control.

## Verification

After step 105 the [Run 39 solver](../../) resumed with the original
runtime, one thread and the original tables. This record stops at
step 114 while the calculation continues. Reproduce the continuation
from the managed run at step 105 with its solver.

```sh
bin/titan resume "$RUN39" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 512 --until 157788000000000 --wall 14400
```

From the analysis checkout set HERE to this directory and OUT to a
new location. The [115 hashes](prefix.sha256) include step zero.
The earlier report pins the reference runs through at least step 243.

```sh
set -e
cmp "$RUN34/config.toml" "$RUN39/config.toml"
cmp "$RUN34/boundary.toml" "$RUN39/boundary.toml"
python3 -B scripts/cloud_prefix.py --extend "$RUN39" 114 "$OUT"
cmp "$OUT/prefix.sha256" "$HERE/prefix.sha256"
for n in 34 37 39; do
  case "$n" in 34) run="$RUN34";; 37) run="$RUN37";; 39) run="$RUN39";; esac
  python3 -B scripts/cloud_density.py "$run" --density 1e-15 2e-15 --shell 1 | cmp - "$HERE/$n.csv"
done
python3 -B scripts/cloud_centre.py "$RUN39" 106 114 | cmp - "$HERE/centre.csv"
```
