# Resolving energy exchange in the compressed gas

The [adaptive follow-up](clock/README.md) starts from the same cloud,
then chooses timesteps from pressure, compression and dissipation.
It also identifies which radiation group limits the last Newton correction.

[Step histories](results/steps.csv) · [Newton limits](results/limits.csv) ·
[Matched refinements](results/comparison.csv) · [Heating and H₂ losses](results/heating.csv) ·
[Individual increments](results/front.csv) · [Runtime](runtime.csv) ·
[Cloud trials and checkpoints](runs.tar.xz)

These experimental trajectories start independently from Run 69 at
clock 260. They use the [weighted work formula](../README.md) from
solver `22a621b3`. No state is imported from the earlier integration
that lost precision. The checks use the same physical equations,
16-epsilon test on the gross radiation terms and 10⁻⁸ acceptance
target as the [paired study](../../README.md). No LW waiver is active.

## Does the LW row cost more Newton corrections?

All three integrations covered 280,078.95 s. All 302 accepted substeps
passed the independent checks, including the region of the seven prior
failures. The largest scaled radiation energy error was 9.990 × 10⁻⁹
or less. The largest gas energy error was 9.776 × 10⁻⁹ or less. The
maximum scaled discrepancy between the reported and independently
reconstructed radiation divergence was 1.87 × 10⁻¹⁶.

| Nominal subdivisions | Accepted substeps | Newton corrections | LW largest | Only LW above tolerance | Elapsed (s) |
|---:|---:|---:|---:|---:|---:|
| 1 | 44 | 600 | 307 | 0 | 424 |
| 2 | 86 | 783 | 288 | 0 | 571 |
| 4 | 172 | 1,255 | 361 | 0 | 978 |

The full-step trial also spent 64 corrections on a rejected attempt
from 272. The smallest recorded non-LW error in that attempt exceeded
0.87. Altering the final LW threshold alone offers no earlier stop in
these histories. Changing the iteration path or saving intermediate
evaluations is a separate question. Peak resident memory was below
1.67 GB per Julia process.

The largest cumulative direct LW destruction in a shell was
4.07 × 10⁻⁶ of hydrogen nuclei or less. Restricting contributions to
endpoints at 10–10,000 K gives at most 4.93 × 10⁻¹¹. These forward
totals omit reverse chemistry and indirect heating. The [intermediate
predictor tests](../../../../../../../../../../lw-predictor/README.md)
also guard thermal exchange, force, cumulative exposure and the onset
of illumination.

## What still changes under refinement?

At 303, compare the [same mass](../../README.md) of 3.36027 × 10²⁷ g
in the inner gas. The heating columns refer to the separate compression
region at shell 21. Positive velocity points outward.

| Parts | Central T (K) | Marked velocity (m/s) | Viscous heating (erg/g) | Pressure work (erg/g) | Gas energy change (erg/g) |
|---:|---:|---:|---:|---:|---:|
| 1 | 59,660 | −0.60 | 3.139 × 10¹² | 5.378 × 10¹² | 8.516 × 10¹² |
| 2 | 56,172 | −80.04 | 3.923 × 10¹² | 4.747 × 10¹² | 8.671 × 10¹² |
| 4 | 54,451 | +11.02 | 4.123 × 10¹² | 4.363 × 10¹² | 8.486 × 10¹² |

The highest substep-averaged viscous heating rates in shell 21 occur
in the intervals beginning at 288, 286 and 285 respectively. Halving
the timestep from two to four parts changes cumulative heating there
by 5.1%. At 303 the pressure difference in shell 21 is 47.4% of the
four-part value. The largest H₂ fraction discrepancy is 0.0312 in
shell 22. The sign of the marked velocity is still sensitive to
resolution. The timing of the compression, its spatial structure and
energy partition need further refinement before a physical reversal
can be claimed.

## Controls and scope

For the one-part and two-part controls, compare every shell at the
43 common output times with its original counterpart. Across both
controls the maximum changes were 3.24 × 10⁻⁹ K in temperature,
8.76 × 10⁻⁸ cm/s in velocity and 2.67 × 10⁻¹⁵ in H₂ nucleus fraction
or less. These compare solver revisions at the same time resolution.
The difference between distinct temporal resolutions measures a
different source of uncertainty.

These remain prescribed time intervals with independent starts, the
same initial zero H⁻ and H₂⁺ and 100 moving shells. They provide no
measurement of the production timestep controller or a continuous
trajectory from the original low density cloud. The column definitions
follow the [previous study](../README.md) with all cumulative
diagnostics and heating medians now taken through 303. Process times
include compilation and disk output. The three processes each had
one thread and ran concurrently.

## Reproduce

From the verification checkout, use the [paired environment](../../README.md).
The first command checks all archives, recovers the previous seven
failures and regenerates the new tables without any expected failures.
The second also rebuilds the corrected integrations serially from
the pinned Julia drivers and solver and compares their files.

```bash
bash test/verify_ion_refined.sh "$OUT/check"
bash test/verify_ion_refined.sh "$OUT/rebuild" "$IV" "$TABLES"
```
