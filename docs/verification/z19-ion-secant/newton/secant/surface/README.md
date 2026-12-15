# Run 63 first candidate accretion surface

The [extended endpoint audit](accretion/README.md) follows the
surface to step 423. It separates enclosed mass changes at fixed
radii from changes of the selected face and quantifies the role
of artificial viscosity inside the slow core.

The [surface diagnostic](surface.csv) first flags step 278. Its
milestone reproduces the checkpoint, including both time words.
The diagnostic is a candidate event in this 100-shell calculation.
A central Mach number cut, a sonic transition and a hydrostatic
balance test measure different things.

| Step | Central T (K) | Central xH₂ | Mach < 0.1 mass (M☉) | Surface mass (M☉) | Shock face | Peak static imbalance / gravity |
|---|---:|---:|---:|---:|---:|---:|
| 278 | 7105 | 0.2211 | 4.154 × 10⁻⁶ | 8.336 × 10⁻⁴ | 18 | 0.0412 |
| 280 | 9196 | 0.1235 | 8.486 × 10⁻⁶ | 8.101 × 10⁻⁴ | 17 | 0.0578 |
| 283 | 13410 | 0.0610 | 1.872 × 10⁻⁵ | 8.713 × 10⁻⁴ | 16 | 0.0417 |

* The six positive samples span about 106,000 s. Each has a candidate
  sonic transition outside the selected surface. Face numbers here
  count shell outer edges, with the origin excluded.
* The slow core ends at the outer edge of shell 9 (0.2370 R☉)
  throughout. The [static diagnostic](balance.csv) sums gravity,
  pressure and radiation accelerations and divides by the absolute
  gravity. Its largest magnitude inside this core is always on the
  first face. Viscosity and advection are listed separately. The
  inner gas is still contracting. The fixed core radius and residual
  force warrant spatial refinement before using this event as a
  quantitative formation time.
* The decline in surface mass at 280 is a selection effect. At the
  previous edge the enclosed mass increased by 2.042 × 10⁻⁴ M☉.
  Moving the edge inward removed 3.777 × 10⁻⁴ M☉ from the tally.
  The [estimated inflow](changes.csv) from the mean density at the
  sampling face exceeds the mass flux used by the equations by
  12.5–21.5% across the six snapshots. Neither value is the time
  derivative of a mass measured inside a changing set of shells.
* At 281 the existing convection limiter reduces the next proposal
  to 0.939 of the last step. The extra compression limit from
  `5c940226` would allow 0.949. The subsequent step rejected once
  on error. The [upper bounds](limits.csv) are prospective and the
  physical state changes after a different accepted step.

The [preceding chemistry audit](../turnover/chemistry/README.md)
shows why the instantaneous net molecular source can be unreliable
near the crossing. This analysis uses actual saved abundances.

## Reproduction

Use the [Run 63 environment](../README.md). The postprocessing
checks the diagnostic selection and estimates independently.

```bash
p=docs/verification/z19-ion-secant/newton/secant/surface
d="$OUT/through283"
o="$OUT/surface283"
python3 -B scripts/cloud_prefix.py "$Y" 283 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
h5diff -q "$Y/ck/ck_000000278.h5" "$Y/milestones/protostar_criterion.h5"
"${j[@]}" scripts/cloud_surface.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 270 283 30
python3 -B test/check_cloud_surface.py "$o" "$d/diagnostics.csv" | cmp - "$p/changes.csv"
python3 -B test/check_cloud_surface.py "$o" "$d/diagnostics.csv" --balance | cmp - "$p/balance.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 255 283 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
for name in surface faces groups
do
  cmp "$o/$name.csv" "$p/$name.csv"
done
```
