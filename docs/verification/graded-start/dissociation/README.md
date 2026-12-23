# Where do the molecular destruction rates disagree?

At higher densities the [direct tracer residual audit](core/README.md)
finds unreliable net rates on both grids. Do not extrapolate the
agreement of integrated sources at 10¹⁹ cm⁻³ into the hot core.

The peak of net destruction is in the same common shell on both grids.
The integrated rate differs. This distinction survives matching the
central density in the same physical sphere. It leaves open smaller
shifts within a shell and differences in the prior thermal evolution.

| Density (cm⁻³) | Peak shell | 101 shells | 137 shells | Full-grid relative difference |
|---|---:|---:|---:|---:|
| [10¹⁹](profile19.csv) | 24 | 5.645e47 | 6.780e47 | 14.70% |
| [10²⁰](profile20.csv) | 20 | 1.242e48 | 1.607e48 | 25.58% |

The two rate columns sum max(−R,0) across common shells in molecules/s.
R is the signed net chemical source after summing the corresponding
fine shells. Peak refers to the most negative R. The last column uses
all shells, including those with net formation. It divides the sum of
absolute differences by the coarse sum of absolute rates. It is a
grid sensitivity measure, not an error bound.

At 10¹⁹ cm⁻³ the magnitude of net destruction in shells 17–30
increases by 8.940e46 molecules/s. Every common shell in that range
has a more negative source. For gas mass m in g and s = R/m, split
the difference exactly into mean(s) Δm and mean(m) Δs, using the
arithmetic means across the two grids. Mass differences account for
30.4% of the increase and changes in specific rates for 69.6%.
The latter includes changes in gas conditions and subcell structure.
The rate coefficients are identical in the two calculations.

At 10²⁰ cm⁻³ the fine run crosses 237,193 s earlier by linear
interpolation. The [central sphere](central20.csv) is 36.72 K hotter,
xH₂ is lower by 0.00842 and the outer face moves inward 14% faster.
The [first pair](inputs19.csv) and [second pair](inputs20.csv) record
checkpoint hashes, brackets, interpolation weights and delays. As in
the [common-volume analysis](../README.md), form ratios only after
interpolating extensive quantities. The 10¹⁹ table reproduced the
previous full matched.csv byte for byte. This procedure does not
require the fine calculation to reach the coarse clock time.

## Local timestep sensitivity

At coarse step 545 and fine step 547 separately, repeat the last
accepted interval with one, two and four steps. Each single step
reproduces its own archived endpoint exactly. The two original
intervals differ in start, end and duration. They straddle the same
density milestone. Their budgets are distinct from the interpolated
endpoint rates above.

| Grid | Seconds | One step | Two steps | Four steps |
|---|---:|---:|---:|---:|
| [101](coarse/resolution.csv) | 24843.58 | −2.135767 | −2.136011 | −2.135849 |
| [137](fine/resolution.csv) | 22744.00 | −2.497687 | −2.497584 | −2.497586 |

Values are integrated chemical changes in the gas-mass tracer m xH₂
over shells 17–30 divided by the duration, in 10²⁴ g/s. They omit
the hydrogen mass fraction. The spread is below 0.012% on each grid.
The largest difference in final xH₂ across common shells decreases
from 5.07e−6 to 1.26e−6 on the coarse grid and from 4.87e−6 to
1.22e−6 on the fine grid across successive halvings. This tests
local time integration only. It does not exclude accumulated time
error or differences introduced by the discrete initial pressure fit.

In the [budget](budget.csv), sum stage fluxes and shell tracer masses
before dividing by the common final mass. Subtract initial xH₂ times
net gas inflow from tracer inflow to isolate advection. Positive
advection offsets much of the destruction. Mixing is zero in these
intervals. The closure column includes both tracer and mass residuals.
The largest absolute closure in xH₂ reaches 4.29e−5 in shell 17 on
the two-step coarse solve. Local chemical changes need this caveat
even though the integrated budget is comparatively stable.

## Reproduce

Use F, J, SRCF, SRCJ and LIT as in the [line solver comparison](../../graded-transfer/options/README.md).
Start with an empty OUT. The density comparison needs Python 3.11 or
later, h5dump, original run metadata, checkpoints and explorer frames.
Use the audit scripts with the original Julia projects for step replays.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for n in 19 20; do
  python3 -B scripts/graded_density_pair.py "$F" "$J" "$OUT/$n" "$n"
  python3 -B scripts/graded_dissociation.py profile "$OUT/$n/matched.csv" "$n" > "$OUT/profile$n.csv"
  cp "$OUT/$n/inputs.csv" "$OUT/inputs$n.csv"
done
awk -F, 'NR==1||$2==1' "$OUT/20/matched.csv" > "$OUT/central20.csv"
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_front.jl "$LIT" "$F" "$OUT/coarse" 545 17 30
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_front.jl "$LIT" "$J" "$OUT/fine" 547 33 60
python3 -B scripts/graded_dissociation.py budget "$OUT/coarse" "$OUT/fine" > "$OUT/budget.csv"
python3 -B test/test_graded_dissociation.py
```
