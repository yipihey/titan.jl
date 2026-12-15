# Accretion, slow flow and force balance through Run 63 step 423

From 278 to 423, Titan's candidate protostar criterion and sonic
transition are present at [146 consecutive endpoints](surface.csv),
spanning 2,008,203.439 s (23.24 days). This extends the [first
six samples](../README.md). It does not establish persistence
between saved times or spatial convergence of the shock.

## What accounts for the mass increase?

Both the selected surface and the contiguous Mach < 0.1 core
first exceed 0.01 M☉ on unchanged faces. At step 415 the surface
mass goes from 0.009949 to 0.010092 M☉ at 2.425 R☉. At step 419
the slow core goes from 0.009865 to 0.010080 M☉ at 1.873 R☉.
These are descriptive markers, with no solver switch.

For consecutive samples, first measure the change in enclosed mass
at the *previous* diagnostic radius. Then at the new time measure
the mass difference between the new and previous radii. The
second term is signed and counts material included or excluded by
the change in selected face. The first term includes any mass
conservation error. The decomposition depends on this order.

| [278 through 423](total.csv) | Face changes | Net gain (M☉) | Gain at previous radii (M☉) | Selection (M☉) | Sum of absolute selection changes (M☉) |
|---|---:|---:|---:|---:|---:|
| Slow core | 13 | 0.010552 | 0.005304 | +0.005248 | 0.007864 |
| Candidate surface | 11 | 0.010869 | 0.011016 | −0.000147 | 0.004274 |

About half the measured slow-core growth comes from selecting
different faces. The small net shift for the surface conceals
opposing changes. [Shorter intervals](accretion.csv) also show
actual loss from the inner region. From 327 to 356 the slow core
begins and ends at face 13 and loses 0.000114 M☉ there while the
surface gains 0.000515 M☉. In the last four steps both faces
remain fixed. The enclosed mass growth rates are 0.0848 and
0.1117 M☉ yr⁻¹ respectively.

The separate instantaneous estimate `Mdot_surface` uses the
arithmetic mean of the densities two faces outside the surface,
while the mass equation uses van Leer reconstruction. At step 423
the estimate is 0.1794 M☉ yr⁻¹ versus an inward flux of 0.1269
at that same face. Across all 146 positive samples the ratio
ranges from 1.125 to 1.633. These are endpoint diagnostics at a
different radius from the surface. Neither is the integrated flow
over an accepted TR-BDF2 step.

## What holds up the slow core?

The [force history](balance.csv) measures the peak absolute sum
of pressure (including turbulence), radiation and gravity divided
by gravity magnitude. At 340 the Mach boundary advances from
face 12 to 14. The peak at the same time restricted to faces
1–12 is 4.14%. It rises to **80.92%** when including face 14.
At that face the signed Mach number is −0.00935. Pressure
contributes +221.02 cm/s², gravity −122.17, radiation +0.000041
and artificial viscosity −91.77. This last term cancels much of
the outward static imbalance. The sonic transition is at face 16.
This example shows why a low Mach number alone is insufficient
evidence of hydrostatic balance.

At 423 the first-face static residual relative to gravity is
9.30 × 10⁻⁷. The largest magnitude inside the slow core is 6.56%
at face 17, with viscosity again acting inward. The signed
static residual and viscosity at this peak can be followed in
the surface history on the explorer. Keep separate the dynamic
effects of advected momentum and changing face mass. Test finer
radial resolution and the extent of viscous heating before
interpreting the outer boundary as a stellar radius.

## Check the inflow at a common radius

The [six-frame replay](flux.csv) adds the signed continuity flux
at the selected surface and at the sampling radius of Mdot_surface.
At 423 the old estimate is 0.17935 M☉/yr. Using the mass equation
at the same outer sampling face gives 0.12693 M☉/yr. Moving inward
to the selected surface gives 0.10298 M☉/yr. These effects are
distinct. All three histories are undefined at 270.

The candidate export at `9f4d8dab` reads the mass flux directly
from the residual workspace. Its separate recorder was reopened
after the first frame. Each 100-zone profile adds 400 bytes to
53,200. The previous 133 profiles match byte for byte and all 48
old scalars agree on all six frames. The mobile export agrees with
the original solver's [face replay](../README.md) for 180 face
samples at Float32 precision and both new histories at Float64
precision. Live Run 63 retains its original format.

## Reproduction

Use the [Run 63 setup](../../../../README.md) and the same
solver checkout. The replay verifies the first milestone and
recomputes the original full-precision endpoint operator.
The large shell and group tables can be regenerated locally.
The abbreviated tables below retain the peak face and the
history of the selected boundaries.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/z19-ion-secant/newton/secant/surface/accretion
d="$OUT/through423"
o="$OUT/surface423"
python3 -B scripts/cloud_prefix.py "$Y" 423 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" scripts/cloud_surface.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 270 423 30
cmp "$o/surface.csv" "$p/surface.csv"
python3 -B test/check_cloud_surface.py "$o" "$d/diagnostics.csv" | cmp - "$p/changes.csv"
python3 -B test/check_cloud_surface.py "$o" "$d/diagnostics.csv" --balance | cmp - "$p/balance.csv"
python3 -B scripts/cloud_surface_episodes.py "$o/surface.csv" | cmp - "$p/episodes.csv"
python3 -B scripts/cloud_accretion_window.py "$o" 278 423 | cmp - "$p/total.csv"
python3 -B scripts/cloud_accretion_window.py "$o" 278 327 356 399 414 415 418 419 423 | cmp - "$p/accretion.csv"
python3 -B -m unittest discover -s test -p test_accretion_window.py
node test/explorer_surface.cjs "${PUBLIC}?run=run63" "$o/surface.csv"
```

With R at `9f4d8dab` and the same shell variables, run the separate
export below. Serve it with `bin/titan explore "$OUT/flux423"` and
use the resulting URL in `node "$R/test/explorer_mass_flux.cjs" "$URL" "$o"`.

```bash
f="$OUT/flux423"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$R" "$R/test/check_accretion_flux.jl" "$TABLES" "$Y" "$d/prefix.sha256" "$f" 270 278 340 415 419 423
cmp "$f/track.csv" "$p/flux.csv"
python3 -B - "$Y/export" "$f" <<'PY'
import json, pathlib, sys
a,b = map(pathlib.Path,sys.argv[1:])
o,p = [json.loads((k/"frames.json").read_text()) for k in (a,b)]
for k in ("fields","scalars"):
    assert p[k][:len(o[k])] == o[k]
with (a/"frames.f32").open("rb") as x, (b/"frames.f32").open("rb") as y:
    for frame in p["frames"]:
        ref = o["frames"][int(frame["s"][0])]
        assert frame["n"] == ref["n"] and frame["s"][:-2] == ref["s"]
        n = ref["n"] * 4 * len(o["fields"])
        x.seek(ref["off"])
        y.seek(frame["off"])
        old = x.read(n)
        assert len(old) == n and y.read(n) == old
PY
```
