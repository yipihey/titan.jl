# Resolving LW shielding across a shell

In Run 66 shell 99 a local pulse removes **5.687% of H₂ with the
current inclusive column and 6.374% with the column mean**. These
values follow the same chemical network, external illumination and
temperature for 6.10354 × 10⁸ s. They probe the spatial sampling of
the shielding law at one saved cloud state. They are independent
of the [weak predictor experiment](../README.md).

| Sampling through shell 99 | Initial direct dose of added light | H₂ loss, 128 substeps | H₂ loss, 256 substeps |
|---|---:|---:|---:|
| Full column | 0.058187 | 5.6864% | 5.6869% |
| Midpoint | 0.065316 | 6.3455% | 6.3462% |
| Integral mean | 0.065633 | 6.3737% | 6.3744% |

The difference in loss between the full column and the mean is
0.688 percentage points. At the finest resolution the weak-field
change in H₂ differs by less than 2 × 10⁻¹⁴ of the initial abundance.
See [all time refinements](cell.csv) and the raw [full](../../primordial-cell/light.csv.gz),
[midpoint](mid.csv.gz) and [mean](mean.csv.gz) results.
The last three LW losses give time convergence orders of 0.9994
to 0.9996, consistent with the implicit Euler test. The controls
include an optical pulse that depletes H⁻.

## What the calculation measures

Use an external ray with a common incident spectrum and Doppler
parameter within each shell. Let N be the overlying H₂ column and
dN the local H₂ column, both in cm⁻². The original rate samples the
shielding f(N+dN) at the far edge. The mean per molecule along the
ray is [J(N) − J(N+dN)] / dN where J is the integral of f from its
argument to infinity. This is the [v1 slab integral](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/through254/README.md#what-v1-can-test).
The [implementation](../../../../scripts/lw_shell_mean.jl) evaluates
the loss of each of its two terms using log1p and expm1, so thin
shells do not require subtracting nearly equal integrals.

The [600 samples](shells.csv) come from steps 170, 200, 230, 254,
259 and 260. All temperatures lie within 10–10,000 K. In shell 99
at step 170 the outer column is 3.727 × 10¹⁴ and the local increment
is 4.603 × 10¹⁴ cm⁻². The full-column bias is −11.34% and the
midpoint bias is −0.483%. [Subdividing the same column](refinement.csv)
into 256 pieces reduces those errors to −0.0481% and −0.00000752%.
The largest relative full-column error, 52.4%, occurs in shell 60
at step 200, where the mean shielding factor is only 2.29 × 10⁻⁸.
This percentage does not measure a large absolute chemical effect.

For the [pulse](pulse.csv), retain the original overlying column
and update the local column at each chemical Newton iterate. Apply
the same coefficient to both directions and retain the existing
HD coupling. The atomic columns and the column used by the other
reactions are unchanged. This uses prescribed, spatially uniform
illumination within the cell and fixed T. It cannot establish a
volume mean in spherical geometry, assign a source direction inside
a star, or account for photon depletion or fluorescence. The
[missing exchange](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/through254/README.md#does-the-chemistry-have-a-matching-photon-term)
still prevents adopting the result as a coupled transport solution.

## Checks and reproduction

[Direct evaluation at 256 bits](derivatives.txt) independently checks
the mean and its logarithmic derivatives in N, dN and T. The
outer-column sensitivity at N = 0 uses N times the derivative.
For the short products and differences allow 32 machine epsilons
for the relative mean and 64 for the absolute slope discrepancy
scaled by the mean. Maximum differences were 6.67 × 10⁻¹⁶ and
3.28 × 10⁻¹⁵ respectively. The [165 local checks](cell.txt) passed
and the full-column pulse reproduced the stored output byte for byte.

Use the [single-threaded Julia setup](../../primordial-cell/gates/README.md)
with solver checkout IV at `a101e4bc`, a fresh OUT and the verification
checkout as working directory. Inputs are already in the repository.

```bash
set -eu -o pipefail
export PYTHONPATH=test:scripts
d=docs/verification/lw-predictor/columns
python3 -B test/check_lw_shells.py "$OUT/slabs"
for name in shells refinement pulse
do
    cmp "$OUT/slabs/$name.csv" "$d/$name.csv"
done
"${ij[@]}" test/check_lw_shells.jl "$OUT/slabs/shells.csv"
"${ij[@]}" "$IV/test/test_primordial_cell.jl"
"${ij[@]}" test/lw_shell_pulse.jl "$OUT/column"
python3 -B test/check_lw_shell_pulse.py "$OUT/column" "$OUT/cell.csv"
cmp "$OUT/cell.csv" "$d/cell.csv"
for name in mid mean
do
    gzip -dc "$d/$name.csv.gz" | cmp - "$OUT/column/$name/results.csv"
done
```

## Solver test status

[All 518 production checks](production.txt) passed on the unchanged
solver source of `1eda8dad` with the test-only update `4207a125`.
The files match the previously verified `cdef0fca` production tests.
The [earlier suite](../../primordial-cell/spin/gates/production.txt)
failed four of 399 assertions. The [selected derivative tests](../../production-slopes/README.md)
separate finite differences that switch radiation limiters from
derivatives of the selected branch. They also check the locations
of cancellation-sensitive front rows and remove the leading cubic
finite-difference error in the temperature check. The ordinary
cross-switch measurements remain in the log. No tolerance was changed
in the integrator. The later column argument only affects an offline
script. Run the production checks from IV with a private scratch path.

```bash
cd "$IV"
export TITAN_GATES_SCRATCH="$OUT/production-scratch"
"${ij[@]}" -e 'using Titan; include("test/test_production_gates.jl")'
```
