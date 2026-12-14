# Ionization front near complete ionization

Use the unchanged D1 ionization-front state, convection disabled as in
the failing test. The [control](base/species.csv) is 0ae9a0a7. The
[trial](new/species.csv) is e1ca1b64 on science-species-rounding.
No accepted Run 57 state enters this experiment.

## Can a zero correction move an ion fraction?

Yes. Of the 600 stored fractions in this fixture, the control moved
20 at zero Newton displacement. Computing the changes before rounding
the new fractions eliminates all 20 shifts in this test. This matters
for the neutral fraction inferred by subtraction near complete ionization.

Let a and b be the two stored fractions, and let p and q be the changes
in their positive weights relative to unity. Then the normalization
is Z = 1 + ap + bq. Instead of multiplying a(1+p) by a rounded reciprocal,
evaluate the increment a[(1−a)p−bq]/Z and add it to a. Use the symmetric
expression for b. At zero displacement the derivative of the first
fraction with respect to its own correction is a(1−a). The incremental
form avoids cancellation between a and a² in automatic differentiation.
The third, neutral weight retains its original meaning including the
subsequent correction for HD. All three elements share this calculation.
The direct evaluation remains available for large corrections and seeded
species. Neither choice adds a chemical reaction.

The [diagnostic](../../../../scripts/front_thermal.jl) recomputes the
normalized weights in 256-bit arithmetic for every shell, using the
exact values of the stored binary inputs. The sample includes both
tracked fractions for each element, both signs, h and 2h, at all six
original spacings and the original direction. The tangent comparison
uses the analytic two-by-two Jacobian at zero displacement.

| Quantity | Control | Trial |
|---|---:|---:|
| Samples beyond half a local Float64 spacing out of 14,400 | 8,450 | 1 |
| Largest absolute error in local spacings | 3.733 | 0.50010 |
| Largest relative tangent error | 9.825e−12 | 1.633e−16 |

The exceptional sample is in the deuterium partition of zone 89.
These measurements characterize the map for this fixture. They do
not establish the physical accuracy of a reaction rate.

## Which term limits the thermal derivative comparison?

Read the workspace immediately after evaluating the full residual,
retaining every absorption group, line and emission term. In shell 15
the base row is −1.1174e39 erg/s and the directional derivative is
−5.7512e34 erg/s per unit displacement. At h = 0.01 the change being
resolved is roughly five parts in ten million of the base. The two
automatic derivatives agree within 2.4e−13 relative.

Use signed (five-point difference − AD) divided by the original D1
denominator. The sum of the component discrepancies need not agree
exactly with the full one. Remainder includes all other terms and
rounding of the assembled row.

| h = 0.01, original direction | [Control](base/components.csv) | [Trial](new/components.csv) |
|---|---:|---:|
| Full row | +6.513e−9 | −3.406e−9 |
| Group 4 absorption | +7.402e−9 | −4.206e−10 |
| Group 5 absorption | −7.655e−10 | −2.889e−9 |
| Group 6 absorption | −2.591e−10 | −2.523e−10 |
| Remainder | +1.351e−10 | +1.562e−10 |

The leading discrepancy moves from group 4 to group 5. No radiation
coefficient was modified. To check dependence on spacing, also average
the five-point derivatives over 8 or 32 uniformly spaced midpoint
samples from h/2 to 3h/2. Every sample has equal weight. Compute
the original best and best-adjacent-pair statistics on the six h values.
Use every temperature row including the outer condition.

| Samples per h | [Control best](base/thermal.csv) | Control pair | [Trial best](new/thermal.csv) | Trial pair |
|---:|---:|---:|---:|---:|
| 1, production | 6.51e−9 | 1.42e−8 | 3.41e−9 | 8.97e−9 |
| 8 | 3.21e−9 | 2.72e−8 | 1.16e−9 | 1.44e−9 |
| 32 | 4.67e−9 | 1.64e−8 | 2.40e−9 | 2.71e−9 |

The production best error still exceeds 2e−9. The adjacent-pair
criterion is 1e−8. Choosing eight samples would give a favorable
result that is lost at 32. Keep the original stencil and tolerances.
The second direction, shifted by π/2, passes both limits in both
calculations. The two cloud radiation checks also remain unresolved.

## Repeat

Use Julia 1.12.6 on the same host, solver paths BASE and NEW, and
a fresh output parent OUT. From the verification checkout run

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
for name in base new
do
  project="$BASE"
  if test "$name" = new; then project="$NEW"; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$project" \
    scripts/front_thermal.jl "$OUT/$name"
  for f in components species thermal
  do
    cmp "$OUT/$name/$f.csv" "docs/verification/production-slopes/species/$name/$f.csv"
  done
done
```

This script imports just the test builders. It verifies that all 101
thermal derivatives and all original stencil differences match D1.
Run the production tests separately to check unrelated rows and stages.
