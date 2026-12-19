# First-face heat transport under time refinement

The outward convective flux at the end of step 253 did not survive
subdivision. The original trajectory and all three refinements deliver
net heat to the innermost shell during the interval. The original
step captures only 12.9% of the heat of the eight-step replay.

Starting from checkpoint 252, every calculation advanced from
135915991346668.61 to 135939537641815.61 s. The first run reproduced
the complete recorded state, including the timestep controller. The
remaining runs used successively shorter time caps on the same mesh
with the same solver settings. No extra accepted steps were needed to
hit the targets. None of these runs replaces any part of the pilot.

| Accepted steps | Final outward flux (erg cm⁻² s⁻¹) | Convective heat into shell 1 (erg) | Central temperature (K) | Escaped H₂ energy, entire grid (erg) |
|---:|---:|---:|---:|---:|
| 1 | +1.30451e−9 | 1.45068e20 | 466.884904 | 2.39448147e44 |
| 2 | −1.15695e−9 | 1.10690e21 | 466.912575 | 2.39445697e44 |
| 4 | −1.10900e−9 | 1.11308e21 | 466.932114 | 2.39445088e44 |
| 8 | −1.06124e−9 | 1.12309e21 | 466.944699 | 2.39444938e44 |

The original [first-stage flux](convection.csv) was −6.99517e−10
erg cm⁻² s⁻¹. Its weight of 1/√2 outweighed the opposite endpoint
contribution with weight 1 − 1/√2. Every stage in the other runs
transported heat inward at this face. From four to eight steps the
[heat integral](transport.csv) rose by 0.90% and the magnitude of
the final flux fell by 4.31%. The latter change is similar in absolute
size to the previous one. The sign is consistent across refinements,
but the magnitude is still sensitive to step size. This test concerns
a single interval and face. It neither establishes convergence of the
earlier trajectory nor validates the convection model.

The [escaped line energy](resolution.csv) changed by −0.626 ppm
from four to eight steps. The maximum relative temperature change
on the grid was 2.70e−5. Those small changes do not capture the
uncertainty in a flux set by near cancellation. The [substep
timings](substeps.csv) include compilation and deliberate pauses
during the single-step replay and two-step trial. Do not use them
for a speed comparison.

## Reproduction

Use the [pilot](../../README.md) and solver 601792e, analysis script
29a24d5 and the [first-face reference](../inner.csv). Set the same
single-thread environment and choose a new OUT directory. The
[digests](bins.sha256) identify this replay's saved final states.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$REFERENCE" "$OUT" 253 1 2 4 8 --convection
python3 -B test/check_cloud_convection.py "$OUT" \
  docs/verification/continuum/gain/coupled/long/heat/inner.csv > "$OUT/transport.csv"
(cd "$OUT" && shasum -a 256 bins-*.h5) > "$OUT/bins.sha256"
```

The [controller audit](cost.csv) with analysis 82b158a found zero
rejections at all four subdivisions. See the [run guide](../../../../../../../RUNS.md)
for the command and timing caveats.
