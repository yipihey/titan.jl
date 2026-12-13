# The innermost shell heats faster than sound can cross it

The [z = 19 pilot](../../../README.md) loses temporal scale separation
in the centre while the [density maximum](../peak.csv) is still near
731 K in shell 40. At step 350 the first shell contains just 2.44e−20
solar masses. It has lower density than at step 310 and is expanding.
The central temperature alone is a poor measure of collapse progress.

| Step | Central T (K) | Step (s) | Sound crossing (s) | Δln T × crossing / step | First face speed (cm/s) | F / (ρ cₛ³) |
|---:|---:|---:|---:|---:|---:|---:|
| 338 | 4,649 | 1,510 | 2,895 | 0.0372 | +8,271 | −0.0205 |
| 343 | 5,659 | 98.96 | 2,624 | 1.151 | +35,625 | −0.505 |
| 345 | 6,114 | 24.74 | 2,525 | 3.668 | +41,325 | −1.438 |
| 350 | 7,101 | 1.753 | 2,343 | 26.70 | +46,167 | −9.124 |

The [crossing time](acoustics.csv) uses the first radius and central
gas sound speed. The step first falls below that time at 338. The
temperature column scaled by crossing time uses a backward difference
of ln T over the accepted step. It first exceeds unity at 343. It
cannot predict a finite change over an entire crossing. The last
column compares the outward convective heat flux to a dimensional
scale using the central gas. We impose no flux bound.

## Pressure and momentum

At 350 the inner three faces move outward through 3.405e9 cm.
The first moves at 5.18% of the central gas sound speed. Gas plus
turbulent pressure falls from 6.0653e−4 to 3.0086e−4 dyn cm⁻²
between shells 1 and 2. The resulting first-face pressure acceleration
is +236.40 cm s⁻². Gravity contributes −7.43e−13, viscosity −18.14
and advection −1.49 cm s⁻². The endpoint sum is +216.77 cm s⁻².
The momentum change over the step divided by duration and final dual
mass gives +208.10 cm s⁻². In the [inner 65 shells](../forces.csv)
enclosing 11.66 solar masses, the pressure and net moments relative
to the magnitude of gravity are +0.8671 and −0.3093.

## Where the heat comes from

At 350 the [first face](../face/README.md) carries 8,217 erg cm⁻² s⁻¹
inward from 2,001 K gas into the hotter centre. The turbulent speed
is 20.23 cm s⁻¹, the parcel optical depth is 1.66e−9 and the radiative
loss term 0.001451 exceeds the driving term 0.000326. The [convective
powers](comparison.csv) are +4.49805e23 erg s⁻¹ in the first shell and
−4.49772e23 in shells 2–6 combined. The latter supply 99.9926% of the
central gain at this instant.

| Central [energy terms](energy.csv) at 350 | erg g⁻¹ s⁻¹ |
|---|---:|
| Convection | +9.27438e9 |
| Pressure work | −3.16041e7 |
| Matter and radiation exchange | −2.32600e7 |
| Coupled H₂ lines | −0.02382 |
| Total including remaining sources | +9.21954e9 |
| Mean from consecutive specific energies | +8.10907e9 |

Summed convective power agrees with the flux at the sixth face
within 2.39e−8 of the sum of absolute powers over steps 310–377.
The first pressure acceleration matches the stored Float32 value
throughout. The sound speed inferred from the stored Mach number
agrees with the EOS to 4.89e−8 relative. These checks establish
consistency of the saved fields. Conservative redistribution can
still drive unphysical heating. Test the transport model and its
grid and timestep dependence before interpreting this feature.

## Numerical stop

The first three temperatures at step 377 are 10,458, 157 and 2,050 K.
The density maximum remains in shell 40 at 731 K. The first interior
face carries 5.995e5 erg cm⁻² s⁻¹ inward. The turbulent velocity at
that face changed by less than 0.02% from step 350. Over the same
interval the magnitude of the flux grew by a factor of 73. At 377
the central convective gain reaches 6.770e11 erg g⁻¹ s⁻¹ and the
radiation exchange term is −3.467e10 erg g⁻¹ s⁻¹. The first shell
gains 3.282e25 erg s⁻¹ by convection. Shells 2–6 lose 99.9987%
of this amount in total. This steep temperature inversion, extreme
flux and rapidly shrinking timestep remain unresolved.

The [solver](../../../status.toml) stopped before advancing the next
step. At 136853835601877.56 s the Float64 spacing is 0.015625 s.
Adding the attempted 0.007373973437559825 s leaves the clock unchanged.
Even step 377, which advanced one tick, used only 0.00890367419 s.
Subtracting the last two timestamps would overestimate its duration
by 75.49%. Use dt_s for the accepted interval in rate calculations.
Over steps 351–377 the sum of dt_s is 6.97404546 s while the absolute
clock advances 6.921875 s. These steps used 405.13 solver seconds,
798 GMRES iterations and 12 error rejections.

Reproduce the clock check from the pilot directory with Python 3.11+.

```python
import csv, math, tomllib
from pathlib import Path

s = tomllib.loads(Path("status.toml").read_text())
t = s["time_s"]
assert s["failure_mode"] == "time_resolution"
assert t + s["attempt_dt_s"] == t
with open("solver.csv") as f:
    rows = {int(row["step"]): row for row in csv.DictReader(f)}
print(math.ulp(t), t - float(rows[376]["time_s"]), s["dt_s"])
print(math.fsum(float(rows[k]["dt_s"]) for k in range(351,378)),
      t - float(rows[350]["time_s"]))
```

A finer clock would allow smaller steps. It would leave the inward
transport into an already hot shell unexplained. The pilot has no
identified protostar and cannot establish any later stellar outcome.

## Reproduction

Use solver 601792e, analysis 75abf86, Python 3.11+ and h5dump.
Set RUN to the pilot, SOLVER to its checkout and OUT to a fresh path.
See the run guide for field definitions. The replay uses the stored
line losses at profile precision. It does not independently solve
for the level populations.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_energy.jl "$RUN" "$OUT" 310 377 6
python3 -B scripts/cloud_acoustics.py "$RUN" 310 377 > "$OUT/acoustics.csv"
python3 -B test/check_cloud_energy.py "$RUN" "$OUT" > "$OUT/comparison.csv"
```
