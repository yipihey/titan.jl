# HD and H₂ in the first 36 shells

[Density comparison](../README.md) · [Powers](powers.csv) · [Crossings](crossings.csv) ·
[Run 100](d8a19c71.csv.xz) · [Run 106](471c4992.csv.xz) · [Age comparison](ages.csv.xz)

At a central primordial hydrogen density of 10⁷ cm⁻³ the newer solver
gives **6.4% less combined HD and H₂ cooling**. The two terms change
in opposite directions. H₂ cooling rises 93.7%, while the dominant HD
term drops 15.5%. Counting HD molecules and evaluating the net loss
per molecule separately explains the HD difference. The sphere holds
37.6% fewer HD molecules and loses 35.2% more energy per HD molecule.
The newer run is warmer at this density. These powers alone cannot
explain its thermal history. Pressure work, advection and other
radiation and gas sources also matter.

| n_H (cm⁻³) | Run | HD loss (erg/s) | H₂ loss (erg/s) | HD share of sum |
|---:|---:|---:|---:|---:|
| 10⁶ | 100 | 2.930 × 10¹⁹ | 4.613 × 10¹⁷ | 98.45% |
| 10⁶ | 106 | 2.914 × 10¹⁹ | 5.750 × 10¹⁷ | 98.06% |
| 10⁷ | 100 | 3.066 × 10²⁰ | 2.807 × 10¹⁹ | 91.61% |
| 10⁷ | 106 | 2.589 × 10²⁰ | 5.437 × 10¹⁹ | 82.64% |
| 10⁸ | 100 | 5.045 × 10²¹ | 5.983 × 10²² | 7.78% |
| 10⁸ | 106 | 5.927 × 10²¹ | 8.001 × 10²² | 6.90% |

Use the same central density brackets and weights as the parent
comparison. Interpolate the two powers and the molecule count before
dividing. Positive values remove energy from the gas. The sphere
extends from the origin to 1.36367 × 10¹³ cm. These are instantaneous
gas losses inside that sphere. They do not measure escaped light
from the cloud or supply an integrated gas energy equation.

## When the histories separate

At the last shared startup clock, step 25, the relative differences
in central temperature and HD fraction are below 3 × 10⁻¹¹. The HD
fraction in shell 82 already differs by 2.95 × 10⁻⁶ fractionally.
Much smaller differences are present at the first evolved sample.
The central differences change sign several times. This comparison
does not establish a wave propagating from shell 82.

For each Run 100 step in the common time interval, bracket its age
using both time words in Run 106. In ages.csv each named field
contains the linearly interpolated Run 106 value minus Run 100,
divided by Run 100. The span is the absolute change across the two
Run 106 endpoints divided by the absolute Run 100 value. The min
and max columns compare the actual bracketing values individually.
The T and xHD columns refer to the innermost shell.

At **all 56 Run 100 steps from 149 to 204**, starting at 3.41019 Myr,
both Run 106 endpoints show a higher central temperature and a smaller
central HD fraction. This is the longest such interval here. It is
insensitive to the linear interpolation weights. The endpoints do
not constrain all substep evolution. These comparisons do not isolate
the different solver changes affecting the two calculations.

Each trajectory switches four times between HD and H₂ having the
larger loss through step 224. The last change to H₂ in this sample
occurs between 1.445 and 1.538 × 10⁷ cm⁻³ on Run 106 (steps 192–193)
and between 1.935 and 2.058 × 10⁷ cm⁻³ on Run 100 (steps 196–197).
The records give adjacent saved endpoints, with no inferred substep
crossing or assertion that H₂ will always dominate thereafter.

## Checks and definitions

At every checkpoint through step 224 on both runs, reevaluate
`_molecular_ir` from solver 471c4992 with explicit H₂ transfer and
deuterium chemistry. HD then supplies the molecular emissivity in
group one. Atomic contributions are separate. H₂ uses its own line
transfer and its saved net gas loss includes the continuum return.
The HD fit and Planck routines and the molecular source function are
unchanged between the two solvers. This is a diagnostic on the stored
state. It uses the primary IR energy as in the local molecular source
and does not replay the global transport solve.

The Python check compares the saved Explorer temperatures, densities
and molecular abundances against all 37,800 shell records inside the
initial support radius, with the Explorer's Float32 rounding. It
checks the shell volumes, both clock words, the pinned checkpoint
hashes and the H₂ power against the earlier density comparison. It
evaluates the two HD fits separately, uses their harmonic combination
and independently integrates the Planck tail for the group balance.
The maximum relative discrepancies in HD emission and absorption
and the maximum net loss difference divided by emission are below
2.46 × 10⁻¹³. This checks numerical implementation. The physical accuracy of the
fitted rates remains a separate question.

## Reproduction and Explorer

Use the parent runs, the prebuilt F project at 471c4992, Julia 1.12.6,
Python 3.12 and HDF5 tools. Set w to a new directory name. The local
checkpoint manifests must match the runs being inspected.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
g=docs/verification/infrared-recovery/cloud/nested/graded/hd
(cd "$g" && shasum -a 256 -c SHA256SUMS)
python3 -B -m unittest test_graded_hd test_inner_density test_common_time
python3 -B test/check_graded_collapse.py "$RUN100" "$RUN106" "$w" --through 8
cmp "$g/../brackets.csv" "$w/brackets.csv"
julia --project="$F" --startup-file=no -t1 -O2 --compiled-modules=existing \
  test/graded_hd.jl 224 "$RUN100" "$w/d8a19c71.sha256" "$w/d8a19c71.csv" \
  "$RUN106" "$w/471c4992.sha256" "$w/471c4992.csv"
python3 -B test/check_graded_hd.py "$RUN100" "$RUN106" "$w" "$w/results"
for table in crossings powers; do cmp "$w/results/$table.csv" "$g/$table.csv"; done
for table in d8a19c71 471c4992 ages; do
  xz -dc "$g/$table.csv.xz" | cmp - "$w/results/$table.csv"
done
```

To inspect the checked powers in a local Explorer, use

```bash
bin/titan explore "$RUN100" "$RUN106" \
  --ir-replay "$RUN100" "$w/d8a19c71.sha256" "$w/results/d8a19c71-explorer.csv" \
  --ir-replay "$RUN106" "$w/471c4992.sha256" "$w/results/471c4992-explorer.csv"
```

Select **Compare HD and H₂ cooling**. Hover or tap the two curves
to inspect their powers and ratio. The replay is limited to accepted
steps 1–224. Initial and later frames have missing replay values.
The history CSV includes the replay identity only on covered rows.
The standalone history tables above include the initial sample.
