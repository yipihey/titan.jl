# Where do the pressure and H₂ differences begin?

The pressure forces already differ at the instant the grid is split.
For original shell 22, the flat reconstruction assigns the same gas
pressure to both children. The new face therefore feels no outward
pressure acceleration. A bounded van Leer reconstruction reduces the
variation in pressure support across the 15 split shells. The change
also halves the first-step RMS velocity difference at the original
faces. The [100,000 s comparison](../../../limiter/README.md)
shows which differences persist at later times.

At the [common final time](../README.md) the two original 115-shell
trials have very little H₂ in the inner child of shell 22. The outer
child accounts for 4.033 percentage points of the 5.363-point difference
in the mass average. The children have different masses. Comparing
the two outer cells as though they contain exactly the same material
would overstate what this test establishes.

## The initial force

[Face terms](support/faces.csv) · [Common faces](support/matched.csv) ·
[Variation and cost](support/summary.csv)

Start again from Run 69 checkpoint 260. Evolve each reconstruction for
2,476.578184710289 s, the first accepted duration in the flat trial.
These five tests have identical physical durations and use 12 Newton
corrections each. The flat rerun reproduces the original first state
and face, gas and initial records byte for byte. In each case check
the motion against integrated pressure and stress, gravity (gas and
prescribed dark halo), and radiation force. The largest dimensional
acceleration discrepancy is below 7.7 × 10⁻¹³ cm/s².

| Split of original cells 11–25 | Pressure support on the interior face(s) of shell 22 | Excess variation in support | Excess variation in mean acceleration / gravity |
|---|---|---:|---:|
| Flat, two parts | 0 | 43.32 | 38.12 |
| Minmod, two parts | 0.281 | 9.24 | 9.96 |
| van Leer, two parts | 0.392 | 2.99 | 4.24 |
| Minmod, four parts | 0.240, 0.279, 0.325 | 19.67 | 19.80 |
| van Leer, four parts | 0.323, 0.387, 0.471 | 8.74 | 9.83 |

Initial support is area times the inner minus outer gas pressure,
divided by the face's dual mass and inward gravity magnitude.
The mean acceleration uses the actual velocity increment divided by
the duration and the step's gravity magnitude. Use the sum of absolute
successive differences from original outer face 10 through face 25.
Subtract the same sum sampled only at the original faces. This detects
extra extrema within each parent. It also counts resolved physical
extrema, so smaller values alone cannot validate the reconstruction.
The excess grows with resolution for both sloped methods.

Across the 16 common faces, the RMS difference between the two and
four part grids falls from 54.76 to 27.38 m/s with van Leer. The
largest difference falls from 117.63 to 59.39 m/s. For support, the
RMS difference falls from 0.369 to 0.160. At original face 22 the
signed velocity differences are −17.72 and −6.28 m/s. The gas is
collapsing and a support ratio of one is not an imposed target.

The alternative uses Titan's existing harmonic slope on volume
centroids. Constrain the whole slope so neither extrapolated face
exceeds its two neighboring averages in the preliminary linear field.
Use the volume centroid for density and the new mass centroid for
temperature. This preserves the density integral and avoids clipping
individual cells. Recompute the equation of state and correct the
mean energy exactly as in the [earlier construction](../../../README.md).
The preliminary temperature bounds precede this energy correction.
No composition slope, adjusted gravitational field or new physical
pressure term enters the comparison.

## Why the mean molecular fraction differs

[Children and reaction totals](channels/children.csv) · [Decomposition](channels/split.csv)

These two histories cover 280,078.94998916204 s. They use the original
flat and minmod reconstructions. All reported comparisons use the
same original enclosed mass boundaries.

| Grid, child | Share of shell 22 | H₂ fraction | T (K) | Compression (erg/g) | Viscosity (erg/g) |
|---|---:|---:|---:|---:|---:|
| Flat 33 | 43.61% | 0.00398 | 22,462 | 2.419 × 10¹² | 2.616 × 10¹² |
| Minmod 33 | 48.49% | 0.00325 | 21,386 | 2.032 × 10¹² | 2.755 × 10¹² |
| Flat 34 | 56.39% | 0.30658 | 5,334 | 5.620 × 10¹¹ | 2.009 × 10¹¹ |
| Minmod 34 | 51.51% | 0.23181 | 5,723 | 6.312 × 10¹¹ | 2.950 × 10¹¹ |

Use flat minus minmod. For weight w and value x split the difference
in wx into mean(x) Δw + mean(w) Δx, with arithmetic means across
the two cases. Sum over children. The weight term contributes
0.0129620, the inner value term 0.0003379 and the outer value term
0.0403343. This is an identity for the recorded means. It cannot
identify causal effects of changing one input in isolation.
The outer minmod cell reaches half its recorded viscous heating in
272,490–273,070 s compared with 274,110–274,740 s in the flat run.
These are separately normalized intervals. Neither history bounds
the full eventual heating of its shell.

### Interpreting the chemical ledger

The reaction replay covers 19,110 accepted shell states. Use the
actual timestep, compressed history, abundances, columns, group
energies and temperature from the checkpoint pair. Require exact
agreement of the inventory, gas energy and pressure on reevaluation.
The Python check independently reconstructs the change in H₂ per
hydrogen nucleus and the forward LW term. It checks the sum of
the signed rates against the recorded equation defect. The rate
fits themselves are shared with the solver.

The six channels are neutral three-body association and its reverse,
electron impact and its reverse, H⁻ and H₂⁺ routes, exchange with HD
and LW. Positive totals form H₂. The rates are integrated over time
in units of hydrogen nuclei in H₂ per hydrogen nucleus. Forward LW
loss is a separate positive gross quantity. The maximum absolute
logarithm of K₂ n(H₂) / n(H)² uses the network's available atomic
density at the actual solved state. It stays below 7.02 × 10⁻⁵ in
both children of shell 22 on both grids. The abundances can change
substantially even while this conditional ratio stays close to unity.

In minmod child 34, the signed neutral term and HD exchange are
approximately +8.66 × 10⁶ and −8.66 × 10⁶, while the stored abundance
changes by −0.429. The [HD cycle](../../../../../../../../../../../../../hd/README.md)
has inconsistent detailed balance. Never interpret the neutral rate
alone as H₂ heating. The column `reaction_defect` sums the H₂ equation
residual in fraction units and `abs_defects` sums its absolute values.
Even with tiny normalized residuals these need not be small relative
to the net change. In the hottest inner shells the sums can exceed
unity. The state difference is the useful net change. The ledger
does not support assigning that difference accurately to individual
channels. No rates were changed.

## Reproduce

Use the [parent environment](../README.md). The first command checks
the saved histories and reactions and rebuilds the tables. The second
also rebuilds all five first steps and reevaluates the reaction records
from pinned Julia sources. Use separate new output paths.

```sh
bash test/verify_ion_mesh_arrival.sh "$OUT/check"
bash test/verify_ion_mesh_arrival.sh "$OUT/cold" "$IV" "$TABLES"
```

The equal-duration drivers are `4dbdc7c2` for flat, `5e9f1bad` for
minmod and `2bd73498` for van Leer. The long minmod history uses
`7c0d9ec4`. Its grid code is identical but two callbacks in the
clock and radiation drivers changed between runs. Using the earlier
driver for the equal-duration state triggered a contract mismatch
in the first cold verification. Both contracts remain intact.
Pass `vanleer` in place of `true`
in the [grid launch command](../../../README.md#reproduction) to use the
last method with its driver. The archive retains the original flat
driver because the later energy correction also changes some
flat-state roundoff. The verification rejects mismatched drivers.

In the mesh explorer choose shell 22 under **Inside the original shell**
and select **2× endpoint**. The cell CSV retains native indices, each
time word, mass bounds, gas values, integrated work and direct LW loss.
Only samples with both clock words matching get a breakdown. The two
2× grids there retain the archived flat and minmod solutions. The
first-step van Leer trials are separate. Run the browser test with
Playwright and the URL of the server with a trailing slash.

```sh
node test/ion_phase_view.cjs "$URL" "$DENSITY/at-density.csv" "$DENSITY/endpoint/arrival/channels/children.csv"
```
