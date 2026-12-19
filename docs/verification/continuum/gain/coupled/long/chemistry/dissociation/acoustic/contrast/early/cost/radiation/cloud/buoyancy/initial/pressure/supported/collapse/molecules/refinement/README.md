# Temporal resolution during three-body formation

At step 108 of the [pressure-fit sensitivity run](../), the accepted
step is 23.64% of the local H₂ abundance timescale at its endpoint.
Restart the coupled equations from checkpoint 107, holding the radial
mesh fixed. The one-step replay matches checkpoint 108 exactly.
Subdivide the same 1231-year window, leaving the solver free to retry.
All [15 advances](substeps.csv) used TR-BDF2 without rejections.

| Steps | Central ρ (10⁻¹⁵ g cm⁻³) | Central T (K) | Central x(H₂) | Escaped H₂ energy (10⁴⁵ erg) | Imbalance (erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.030774 | 659.6704 | 0.00590669 | 1.270578 | +1.336e42 |
| 2 | 1.029013 | 660.0067 | 0.00587471 | 1.269147 | +3.237e41 |
| 4 | 1.028618 | 660.1092 | 0.00586705 | 1.268794 | +7.790e40 |
| 8 | 1.028521 | 660.1377 | 0.00586516 | 1.268708 | +1.970e40 |

The [original step](resolution.csv) gives 0.708% more central H₂
than the eight-step calculation, 0.219% higher central density,
0.467 K lower temperature and 0.147% more escaped line energy.
The last two levels differ by 0.0322% in central H₂. The two-to-four
difference divided by the four-to-eight difference is 4.06 for H₂,
4.10 for density, 3.61 for temperature and 4.06 for escaped energy.
This is consistent with second-order convergence here. These are
local differences, without a bound on the accumulated or spatial error.

[Integrated central convective heating](transport.csv) increases
from 6.208e16 to 6.248e16 erg. Using only the last endpoint of
each substep would underestimate it by 10.6% and 1.2% respectively.
See [shell terms](shells.csv), [first-face convection](convection.csv)
and [momentum](momentum.csv). The [mass ledger](mass.csv) gives a
maximum absolute error of 1.53e22 g relative to 2.746e32 g supplied.
The old stored clock and the sum of equation durations differ by
0.00205 s or less. Compare the separate [step 99 study](../../refinement/).

[Runtime](cost.csv) includes compilation in the first level. The
eight-step level took 183 s, 1615 GMRES iterations and 5.07 GB
of cumulative allocations. Cumulative allocations include reused
memory over time and do not measure peak resident storage.

## Reproduce

Run in the analysis checkout using Julia 1.12.6, Python 3.12,
h5dump and h5diff. Set SOLVER to revision 26e42dd, TABLES to the
original H₂ data, RUN to Run 39, HERE to this directory and OUT to
a fresh path. The [HDF5 hashes](outputs.sha256) identify the local
files. Compare content with h5diff.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 147 "$HERE/../../../reference"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$OUT" 108 1 2 4 8 --shells
h5diff -q "$RUN/ck/ck_000000108.h5" "$OUT/bins-1.h5"
python3 -B scripts/refinement_heat.py "$RUN" "$OUT" > "$OUT/transport.csv"
python3 -B scripts/refinement_cost.py "$RUN" "$OUT" > "$OUT/cost.csv"
python3 -B scripts/refinement_mass.py "$RUN" "$OUT" > "$OUT/mass.csv"
for f in resolution convection momentum shells transport mass
do
  cmp "$HERE/$f.csv" "$OUT/$f.csv"
done
```
