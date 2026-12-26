# Neutral three-body reverse rates in Run 108

The [coupled replay](step/README.md) found no reduction in iterations
or runtime on this step despite the local arithmetic improvement.

At step 640 some reverse reaction increments exceed 10¹² in species
fraction units before cancellation. An error of a few times 10⁻¹⁵ in
ln K can then move a conservative species residual by 0.01. The
[original states](errors.csv) cover shells 59–66 at both stages.
The comparison uses the archived solver throughout. The 128 and 256
bit references give identical reported numbers after Float64 rounding.

For the neutral reverse product with molecular density x, the archived
code uses exp(log(x) + ln K). The direct trial uses x exp(ln K) as in
the newer solver for this range. The factored trial keeps the thermal
volume ratio A outside the exponential. It computes

    K = A exp(2 ln Z_H − ln Z_H₂ + Δμ_H₂ − 2 Δμ_H − D₀/(k_B T))

with the original dimensionless shifts and species binding energies.
HD shares the H₂ prefactor in the archived model. This tests the
arithmetic of that assumption only. Each reconstructed ln K must
match the original exactly. The probe requires ordinary representable
products and does not implement the cold or extreme density limits.

## Signed errors on saved states

For each species take h times the complete Float64 chemical fraction
rate minus h times its high precision value at identical inputs.
Here h is the stage coefficient times the accepted dt in seconds.
The field x in the CSV is the stage fraction and eval_x is the
reaction input fraction. T is the reaction temperature in kelvin.
Replace only the neutral three-body contribution, adding its change
in high precision to isolate it from rounding of the other channels.
The table sums absolute errors over 16 samples per species.

| Species | Archived | Direct | Direct with compensated products | Factored | Factored with compensated products |
|---|---:|---:|---:|---:|---:|
| H₂ | 0.06456 | 0.03797 | 0.03776 | 0.00656 | 0.00701 |
| HD | 0.09782 | 0.05143 | 0.05128 | 0.00824 | 0.00856 |

Compensated products use two fused multiply-adds. The rounded column
also supplies a correctly rounded reference K. Wide evaluates the
product difference in high precision with Float64 ln K. ExactK further
supplies high precision ln K. Their signed difference is approximately
−reverse × expm1(log_error), where reverse uses reference inputs.
Other replaces the entire normalized neutral channel in high precision.
Residual errors include other reactions and summation. The factored
trial improves on direct in 13 H₂ and 10 HD cases.

## Conditional rows

The [second sample](rows.csv) uses the central rounded paired trials
from the [parent replay](../README.md) in shells 60–63. Subtract the
signed errors above from the high precision row at the same rounded
reaction point (target). This estimates the effect of replacing one
term while retaining the original storage, transport and field values.
The absolute row sums across both species and stages are 0.0970027
original, 0.0494964 direct, 0.00765744 factored and 0.00147865 target.
The factored result worsens final HD in shell 61 from +0.000466 to
−0.001221 relative to the archived formula.

These sums describe numerical defects only. They have no interpretation
as integrated abundance or energy changes. A coupled replay must check
rounding in the full rate sum, Jacobians, convergence, timestep history,
conservation and runtime before adopting a solver change.

## Reproduce

Use the parent archive instructions and solver 682e39d6 with a fresh
output directory and separate Julia process. Omit Run 107 steps 1041
and 1043 from timing analysis because the worker yielded its CPU slot.

```sh
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_reverse.jl "$tables" "$run108" "$cache" "$out" 59 66 60 61 62 63
python3 -B -m unittest test.test_graded_reverse test.test_graded_pair_replay
```
