# Continuous tests of radiation pressure work

The [evolved buoyancy trial](buoyancy/) traces a separate runaway
to convective heat crossing the interface of shells 83 and 84.

Two independent z = 19 clouds change how pressure work is evaluated
in optically thin radiation groups. Neither trial uses the later
[angular interpolation](../spatial/streaming/). Both retain the
same convection model and original energy ledger as 341bbab. They
are experiments with 100 radial shells and six continuum groups.

| Trial | Solver | Retained steps | Max fractional change in density at step 20 | Max fractional change in temperature |
|---|---|---:|---:|---:|
| [Cell donor](donor/step20.csv) | 2596df8 | 345 | 1.92e−12 | 1.52e−12 |
| [Reconstructed energy](face/step20.csv) | af78d1e | 322 | 4.90e−12 | 4.17e−12 |

Both comparisons use the [first-law run](../../../adiabat/) at
13297026920.318604 s, the same initial fields, boundary conditions,
tables, configuration, grid and Julia manifest. Differences are relative
to the original value in each shell. This close early agreement says
little about the later collapse. The [matched-time and density
comparison](matched/) finds substantial differences later. The
[three-way comparison](face/target/) measures how much of the
spread persists when the peak densities are similar.

The [coupled transport experiment](combined/) retains the reconstructed
radiation pressure and changes the discretization of convection. It
starts independently from the same initial checkpoint data.

## Heating also occurs with reconstructed radiation work

Between accepted endpoints 265 and 277 of Run 33, the central gas
warms from 3,111 to 3,886 K as the first interior face accelerates
outward from 0.040 to 144 cm/s. The [convective heating per gram](face/heating/acoustics.csv)
rises from 46.6 to 134,623 erg g⁻¹ s⁻¹. The H₂ line loss falls
from 2.01 to 0.0761 in the same units. The [inward convective flux](face/heating/enthalpy.csv)
grows by a factor of 2,340 while the turbulent speed decreases
from 19.33 to 18.68 cm/s. These are instantaneous rates.

The final step in this sample lasts 148,239 s, or 46.8 central
sound crossings. The [solver history](face/solver.csv) records a
Newton retry on every step from 272 through 277. Reconstruction
of the radiation work alone has not eliminated the heating pattern.

By step 301 the centre reaches 7,854 K. The step lasts just 0.401 s
compared with a central sound crossing of 2,227 s. At the first face
pressure accelerates the gas outward at 330 cm/s² and gravity pulls
inward at 8.99e−13 cm/s². The central density is falling. The
[two-shell comparison](donor/pair/) tests how a small heat exchange
changes the convective power in both runs.

### Clock failure at step 322

The [final checkpoint](face/latest.toml) is at 136920778007622.75 s.
The [next attempt](face/status.toml) of 0.0076209822803399475 s
cannot advance the stored clock. The [last four steps](face/heating/cost.csv)
took 79.59 solver seconds and advanced 0.06012 s by accepted
durations, while the absolute clock changed by 0.0625 s. Both
radiation work calculations stopped for this numerical reason.
Neither reached a protostar.

At the [last endpoint](face/heating/final.csv) the centre is at
10,371 K and 1.54e−15 g/cm³. The peak density is in shell 40 at
1.07e−14 g/cm³ and 737 K. Central convective heating is 3.59e25
erg/s. The H₂ line term also heats the centre at 1.73e14 erg/s.
Pressure accelerates the first face outward at 660 cm/s². See the
[donor endpoint](donor/stop/) for comparison. The public Explorer
matched all 16,020,800 bytes of the 323 profiles. Desktop and touch
checks verified the clock warning and recent-time axis.

The [central ray calculation](ray/) finds that a narrow interval
below the H I threshold dominates the inverse-opacity sum of group 4
in both runs. It tests the response to heating the central shell.

## Transient in the donor trial

The [shell with the largest absolute log density change](changes.csv)
moves from shell 36 at step 209 to shell 1 at 224. At step 222 it is
shell 4. There Δln ρ is +0.01704 and Δln T is −0.01601. The accepted
step spans 608,181 local sound crossing times, while the mean gas speed
times the duration spans 0.0125 shell widths. These two ratios use the
endpoint speeds. The peak change can switch from one pattern to another.
Its location alone cannot identify a wave, a moving parcel, or the
component that caused a step rejection.

The [time refinement at step 222](refinement/) measures net cooling
from convection in shell 4 despite a heating endpoint. Its magnitude
remains sensitive to step size.

The [step history](donor/solver.csv) and [cost](cost.csv) show the
duration falling from 1.28e12 s at step 209 to 2.24e9 s at 223.
Eleven of the thirteen steps from 210 through 222 had retries. Together
these thirteen steps required 401 s and 2,845 GMRES iterations.
Steps 226–235 had no retries and required 75.5 s and 239 GMRES
iterations. The two intervals cover different physical durations.
No controller or physics settings changed. The trial reached the requested time at
step 266 and resumed from
that checkpoint. The retained history includes 79 more steps through
the [numerical stop](donor/stop/). See the [cost near 2,000 K](../../../../../../../../../../../../controller/step272)
and the [central flow reversal and H₂ balance](reversal/).

The explorer computes signed changes per shell from consecutive saved
logarithms. It reports the fastest changing shell only when its minimum
possible absolute log density change exceeds every other shell's maximum,
assuming independent rounding of the two Float32 logarithms. Each
operand has an error bound of 2⁻²⁴ times its stored magnitude plus
half a subnormal spacing. Both phone and desktop reproduced all 17
unambiguous locations and their changes within the rounding bounds.
For 11 steps only the higher precision checkpoints discriminate the
locations. The CSV above uses those checkpoints throughout.

## Resource samples

The two processes used one thread each with Julia 1.12.6 on macOS.
These samples cover different physical conditions and iteration counts.
They cannot rank the numerical methods by efficiency.

| Live process | Physical footprint at sampling | Peak footprint | Peak RSS in status (bytes) | Allocation in one step (bytes) | Solver time (s) |
|---|---:|---:|---:|---:|---:|
| [Donor](donor/memory.txt), [step 251](donor/status251.toml) | 4.0 G | 4.9 G | 6,695,370,752 | 456,670,176 | 17.49 |
| [Face](face/memory.txt), [step 57](face/status57.toml) | 3.6 G | 4.1 G | 6,104,678,400 | 199,560,528 | 8.28 |

The footprint readings use the G units printed by macOS
`vmmap -summary PID` during evolution, before the listed status
samples. The saved memory tables contain only aggregate categories.
RSS includes shared pages. The cumulative allocation counter includes
temporary arrays. Neither measure gives the size of the persistent
simulation state. Most dirty memory is untagged, so these observations
alone cannot attribute it to the solver or Julia compilation. Compare
individual operators with `scripts/profile_cost.jl` in the correct
solver checkout before optimizing them.

## Reproduction

Use Julia 1.12.6 with the installed manifest, one thread, one BLAS
worker, Python 3.12 and h5dump. Set TABLES to the original H₂ data,
BASE to the original 341bbab run and HERE to this directory. For
each row run the following from its own clean solver checkout with
the corresponding fresh RUN directory. The solver runs used -O2
and --compiled-modules=existing. The supervisor's JULIA executable
can be selected by placing a wrapper named julia first in PATH.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 136853835481474.06 --wall 14400 --out "$RUN"
```

The donor and reconstructed energy trials reached the target after
266 and 235 steps respectively. Use
the same solver, tables and runtime for continuation. Both continuations
exit with a time resolution error after
79 and 87 further accepted steps respectively.

```sh
bin/titan resume "$RUN" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 128 --wall 10800
```

From the analysis checkout set DONOR and FACE to the respective
original directories. Use DONOR_URL and FACE_URL for the Explorer
with Run 32 and Run 33 selected. Hash verification checks the archived files.
Independent launches produce new provenance and timings. For those,
compare physical arrays and histories separately. Use a fresh OUT.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$DONOR" 345 "$HERE/donor"
python3 -B scripts/cloud_prefix.py --at-least "$FACE" 322 "$HERE/face"
cmp "$FACE/latest.toml" "$HERE/face/latest.toml"
cmp "$FACE/status.toml" "$HERE/face/status.toml"
python3 -B scripts/cloud_acoustics.py "$FACE" 265 322 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_enthalpy.py "$FACE" 265 322 1 > "$OUT/enthalpy.csv"
python3 -B scripts/cloud_cost.py "$HERE/face" 1 235 277 292 301 318 322 > "$OUT/face-cost.csv"
python3 -B scripts/cloud_density.py "$FACE" --window 321 322 --shell 65 > "$OUT/final.csv"
cmp "$HERE/face/heating/cost.csv" "$OUT/face-cost.csv"
cmp "$HERE/face/heating/final.csv" "$OUT/final.csv"
node test/explorer_clock.cjs "$FACE_URL" "$FACE"
cmp "$HERE/face/heating/acoustics.csv" "$OUT/acoustics.csv"
cmp "$HERE/face/heating/enthalpy.csv" "$OUT/enthalpy.csv"
for name in donor face
do
  case "$name" in donor) run="$DONOR" ;; face) run="$FACE" ;; esac
  for file in Manifest.toml config.toml boundary.toml
  do
    cmp "$BASE/$file" "$run/$file"
  done
  python3 -B scripts/compare_line_profiles.py "$BASE" 20 "$run" 20 > "$OUT/$name-lines.csv"
  python3 -B scripts/compare_cloud_states.py "$BASE/ck/ck_000000020.h5" \
    "$run/ck/ck_000000020.h5" > "$OUT/$name.csv"
  cmp "$HERE/$name/step20.csv" "$OUT/$name.csv"
done
python3 -B scripts/cloud_acoustics.py --peak-change "$DONOR" 208 235 > "$OUT/changes.csv"
python3 -B scripts/cloud_cost.py "$HERE/donor" 208 209 222 225 235 > "$OUT/cost.csv"
cmp "$HERE/changes.csv" "$OUT/changes.csv"
cmp "$HERE/cost.csv" "$OUT/cost.csv"
node test/explorer_changes.cjs "$DONOR_URL" "$HERE/changes.csv"
```
