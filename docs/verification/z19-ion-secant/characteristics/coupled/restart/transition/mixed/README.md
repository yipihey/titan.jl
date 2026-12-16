# Time-dependent mixed IR transport experiment

This branch starts at one intact Run 66 checkpoint. It leaves the
reference trajectory and its pure streaming guard unchanged. The new
checkpoint contract identifies the original bundle, solver, driver
and numerical methods. It stores the extra angular energy change
alongside the usual extinction and source history. A native Titan
restart alone cannot reproduce this trial.

## Four steps from the original 230

The [recorded steps](leg/steps.csv) span 8,057,662 s to the nearest
second, about 93.26 days. The [restart records](leg/restart.csv)
show zero timestep rejections. This is an experimental branch
that retains a discrepancy introduced by earlier two-pass solves.
The [central states](checked/states.csv) and [interval
ledgers](checked/intervals.csv) give the following endpoints.

| Step | T (K) | Density (g cm⁻³) | H nuclei in H₂ | Largest pair depth | Mixed faces | New fractional difference |
|---|---:|---:|---:|---:|---:|---:|
| 231 | 2211.66 | 3.0641 × 10⁻⁸ | 0.93646 | 0.1042 | 2 | 7.87 × 10⁻⁷ |
| 232 | 2258.40 | 4.4748 × 10⁻⁸ | 0.93290 | 0.1782 | 8 | 6.80 × 10⁻⁷ |
| 233 | 2325.72 | 6.6260 × 10⁻⁸ | 0.92321 | 0.3170 | 11 | 6.15 × 10⁻⁷ |
| 234 | 2404.01 | 9.8541 × 10⁻⁸ | 0.90975 | 0.5783 | 14 | 6.00 × 10⁻⁷ |

The last column subtracts each shell's incoming scalar–angular
difference before normalizing by the local terminal angular energy
including the bath. It reports the maximum absolute change over
shells in the **second** interval. The total discrepancy still
reaches 1.074% at 234. The peak difference between the implicit
and explicitly integrated [mean corrections](checked/mixed.csv)
is below 6.78 × 10⁻¹³ relative to the local unprojected mean
including the bath, across all eight intervals. This checks the
algebra at these particular states. It does not bound gas error.

Replaying from the original history reproduces every raw interval
endpoint, mean, pressure and ray power and the [angular digests](checked/history.csv)
of the four retained fields. At 234 there are 451,460 linear
pieces and 282 source intervals. The checkpoint stores the source
intervals and shifts. The [cost records](leg/cost.csv) give
40.7–47.5 seconds per step after the first step, with peak process
RSS of 6.97 GB including compilation. The [IR work counts](leg/work.csv)
include all requests during the nonlinear solves. These timings
come from a shared host and a 100-shell verification calculation.

## Local balance and angular shape

The [isolated absorption test](../acceleration/README.md) evaluated
how quickly the material absorbs a change of radiation energy flux.
Here the same local balance determines the mean used for pressure
and material exchange, and the angular field retained for the next
interval. The calculation uses Titan's original mixed face momentum
equation. Let P be the characteristic power, L the power in the mixed
energy equation, V the shell volume and h = c Δt for this interval.
Define F as the inward excess of L − P, multiplied by Δt/V. The
code stores those powers divided by c.

For fixed coefficients, a constant difference in the divergence
produces a change w F at the endpoint and v F in the interval mean,
where w and v are the [absorption weights](../acceleration/README.md#local-response-at-a-mixed-face).
The absorption depth uses the light travel distance h. The momentum
closure continues to use spatial optical depth across adjacent shells.

During Newton iteration the face powers depend on the pressure.
Let ds be the scalar energy increment, dr the unprojected angular
increment and e = h σ (S − J) the signed defect in the scattering
source. Both increments are relative to their own incoming fields.
For the first interval the scalar endpoint is the extrapolated
BDF history. On a mixed shell solve for the mean correction m using

    m = (v / w) (ds − dr + e)
    ds − dr + e = F − τ m

The second equation follows from subtracting the characteristic
energy balance from the scalar row at a root. Since w + τ v = 1,
the mean correction is v F. Its evaluation uses the existing scalar
unknown. This keeps the pressure term in the Jacobian. In a fully
streaming shell the correction is exactly zero. The criterion is
the existing flux weight at either neighboring face.

The angular closure retains the normalized distribution I/J as
in Titan's `TimeRays.split_streaming!`. For an accepted interval
the extra endpoint energy is calculated from actual face powers.
Each total intensity in a shell is multiplied by the same positive
factor. Invalid projected intensities reject the candidate. The
operation preserves the pressure factor K/J and changes neither the
raw angular powers nor the earlier checkpoint. The full projection
is replayed during restart. It is an approximation to angular
redistribution. The tests below check discrete consistency. They
do not establish physical validity in the diffusion limit.

## Reproduction

Use the [parent setup](../README.md#commands), one Julia thread
and one thread per numerical library. The examples use the original
step 230 checkpoint and `LAST` is the final completed trial step.
Each output directory must be fresh.

```bash
export PYTHONPATH=test:scripts
LAST=234
trial="$OUT/mixed"
"${j[@]}" test/test_ir_mixed_increment.jl
"${j[@]}" scripts/ir_mixed_trial.jl "${inputs[@]}" "$LEG/checkpoint-230" "$LAST" "$trial"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$trial" 230 "$LAST" "$OUT/mixed-check"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$trial" 230 "$LAST" "$OUT/mixed-check/history.csv"
cmp "$d/mixed/leg/steps.csv" "$trial/steps.csv"
cmp "$d/mixed/leg/work.csv" "$trial/work.csv"
for name in intervals mixed history; do
    cmp "$d/mixed/checked/$name.csv" "$OUT/mixed-check/$name.csv"
done
```

File digests in `states.csv` identify the saved containers. HDF5
metadata can differ across processes. To recheck these exact hashes
use the archived `$d/mixed/leg` as `trial` with a new output folder.
