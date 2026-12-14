# Temporal refinement at the red-density crossing

Start four independent diagnostic advances at Run 60 step 68.
Retain all solver settings. The first advance must match step 69
in every HDF5 dataset and attribute. Divide the free step into 2,
4 and 8 intervals at identical final time, including the low part
of the clock. All [15 solves](substeps.csv) used TR-BDF2 with no
rejections. None of these advances replaces any state of Run 60.

## Does this step explain the cool gas?

At the innermost measured red mass coordinate for temperature
(0.01016249 M☉) the discrepancy remains **148 K**. Dividing the
step by eight changed the result there by +0.322 K. The original
step spans 1.676 free-fall times at the target density. One eighth
spans 0.2095. This test covers one step with shared previous errors.
It cannot exclude earlier timestep error or establish spatial
convergence.

| Substeps | Central T (K) | T at measured mass (K) | Central density (10⁻¹⁸ g/cm³) | Integrated H₂ escape (10⁴⁶ erg) |
|---:|---:|---:|---:|---:|
| 1 | 101.924 | 104.329 | 2.18822 | 1.018226 |
| 2 | 102.182 | 104.567 | 2.19162 | 1.018135 |
| 4 | 102.252 | 104.631 | 2.19269 | 1.018113 |
| 8 | 102.273 | 104.651 | 2.19307 | 1.018108 |

Temperature at the [measured vertex](vertices.csv) changes by 0.238,
0.064 and 0.020 K on successive doublings. The red input gives
252.918 K. H₂ mass fraction and temperature were interpolated in
logarithmic plotting coordinates. The velocity uses km/s. All
samples lie inside the simulated mass range.

The [energy imbalance](resolution.csv) drops from −6.925e38 to
−8.676e37 erg. The sum of absolute [continuum residuals](continuum.csv)
varies nonmonotonically from 9.35e36 to 1.45e37 erg across the four
levels. Reducing the timestep improves some diagnostics while other
errors persist. [Timings](cost.csv) include compilation in the first
advance only.

## Convective heating

[Shell heat](transport.csv) uses the two solver stages with weights
1/√2 and 1−1/√2 and positive heating into the gas. The signed sum over
the mesh at one step is 1.89e−11 erg against a sum of absolute shell
integrals of 2.37e5 erg. At eight steps the corresponding numbers are
−8.02e−12 and 1.84e5 erg. This measures redistribution. Its magnitude
is negligible compared with H₂ energy loss here.

The strict **snapshot versus stage check fails** at seven of the 100
shells, starting at shell 1. The one-step records report both rates
in erg g⁻¹ s⁻¹ at Float32 precision. The largest fractional difference
is 1.58e−4 in shell 15, corresponding to 1.23e−13 erg/s. The explorer
reconstructs moments of the accepted angular history. The BDF
diagnostic repeats the final stage using its old state and time
increment. These follow separate paths in `_ir_sweep!`. An isolated
comparison of the angular and pressure terms would be needed to
attribute the difference.

The reporting mode leaves the original equality check available
and explicitly records mismatches. It checks both faces of every
snapshot shell, recovering each power from mean luminosity and
specific heating and comparing against the saved outer-face flux
times its spherical area. The two boundaries have zero convective
power. Rounding uses the same Float32 bounds as `cloud_heat.py`.
All 9,700 shell checks passed on Run 60 steps 0–96. This establishes
internal consistency of the displayed data. A snapshot rate times
a step duration cannot substitute for the two-stage energy integral.

## Reproduce

Use [Run 60](../../README.md) and the same single-thread environment
with Julia 1.12.6. Set R to a new directory. Run from the verification
checkout. The measured wall times and allocations in substeps.csv
and cost.csv are specific to this run.

```bash
set -euo pipefail
p=docs/verification/z19-gravity-time/crossing/step69
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$Z" "$R" 69 1 2 4 8 --radiation --shells --momentum-face=77
python3 -B scripts/refinement_cost.py "$Z" "$R" > "$R/cost.csv"
python3 -B scripts/refinement_abn02.py "$Z" "$R" | cmp - "$p/vertices.csv"
python3 -B scripts/refinement_heat.py --compare-snapshot "$Z" "$R" | cmp - "$p/transport.csv"
python3 -B test/check_refined_radiation.py "$R" "$p/.." | cmp - "$p/continuum.csv"
for f in resolution radiation momentum convection
do
  cmp "$R/$f.csv" "$p/$f.csv"
done
PYTHONPATH=scripts python3 -B - "$Z" <<'PY'
from compare_cloud_forces import snapshot
from refinement_heat import check_snapshot_flux
from pathlib import Path
import sys
for step in range(97):
    s=snapshot(Path(sys.argv[1]),step)
    check_snapshot_flux(s.frame,s.state["r"][1:],s.mass)
PY
```
