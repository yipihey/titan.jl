# Finite-volume balance around Run 108's sonic crossing

The [three-grid comparison](refinement/README.md) checks how the
width and integrated artificial heating change under refinement.

During step 689 the two cells sharing face 59 **lost** 4.985e27 g
over 502.562 s. The inner face passed 2.007e28 g inward while the
outer face supplied 1.509e28 g. This storage change accounts for
the unequal mass transport in the fixed shell. The [thin jump test](../README.md)
instead compares flux densities in the moving sonic frame. Its
mismatch is not a measure of mass lost by the simulation.

## Energy and momentum

The selected cells span 0.711–0.809 solar radii. The larger intervals
show sensitivity to the sampling width. The last interval extends
from the slow edge through the local infall speed maximum.

| Shells | Mass change (g) | Gas internal energy change (erg) | Advected energy (erg) | Pressure work (erg) | Artificial viscous heating (erg) |
|---|---:|---:|---:|---:|---:|
| 58–59 | −4.985e27 | +3.731e40 | +1.596e40 | +1.336e40 | +9.143e39 |
| 57–60 | −9.730e27 | +7.191e40 | +3.295e40 | +2.753e40 | +1.328e40 |
| 52–62 | −1.725e28 | +1.497e41 | +5.049e40 | +8.770e40 | +1.395e40 |

The EOS includes binding energy. To remove sensitivity to a constant
specific energy offset, compare viscous heating with the gas energy
change **after subtracting advected internal energy**. This gives
42.8%, 34.1% and 14.1% respectively. Shells 57–60 account for 95.1%
of artificial viscous heating within 51–64. This is evidence of
localized dissipation. The dissipative width and total heating still
need a refinement check before interpreting it as a physical shock.

For the inner pair the compatible gravity correction was −1.155e39 erg,
convective flux convergence +7.752e36 erg, turbulent exchange −4.407e36 erg,
continuum and atomic exchange −4.617e33 erg and the separate H₂ line
term +2.257e27 erg. The summed gas equation residual was +1.590e26 erg.
These are signed contributions to the gas row. The gravity correction
is only the difference required to make transport compatible with
gravitational work. The momentum equation separately includes gravity.

On the dual volume at face 59, pressure delivered +1.058e34 g cm/s,
gravity −5.340e33, advection −4.231e33, viscosity +4.888e32 and
radiation +1.773e27. The net impulse of +1.500e33 g cm/s acts
outward. The momentum volume is bounded by cell centres and differs
from the two-cell volume used for mass and internal energy.

## Verification

The [replay](substeps.csv) exactly reproduced checkpoint 689 from 688.
The [archive](archive.toml) pins both checkpoints, the internal stage
and the held H₂ fields used by Newton. Checked_step re-evaluates both
complete residual vectors before extracting terms. For each [shell](shells.csv)
and [face](faces.csv) the columns already include the stage duration
h. Multiply by factor and sum the two stages to recover the step.
The first factor is 1 + B_BDF and the second is one. The [independent
changes](changes.csv) come from the two accepted states, including
compensated density and gas storage. Momentum in row k refers to
face k. Only faces between two selected shells enter faces.csv.

Outward mass transport is positive at both boundaries. Subtract
mass_out from mass_in. All remaining contributions have the sign
with which they enter the change. The gas residual removes continuum
rows once where the thermal equation includes them. The line field
enters separately. Kinetic includes the temporal and spatial terms
for compatible kinetic energy, history the BDF stage correction.
The checks reproduce the stage equations to within 1e−14 of the sum
of absolute terms and checkpoint changes to within 1e−12 relative.
These are observed arithmetic checks on this sample. They do not
bound the discretization error or change any acceptance criterion.

## Reproduction

Use the Run 108 solver 682e39d6, Julia 1.12.6, original Manifest and
tables, one Julia and BLAS thread, and fresh destinations. Each command
uses a separate process. Regenerated HDF5 hashes may differ. Keep the
local archive together with its manifest. Exclude Run 107 step 1068
from timings because that worker yielded its CPU slot.

```sh
julia --project="$srcQ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_field_archive.jl "$LIT" "$Q" "$cache" 689
julia --project="$srcQ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_layer.jl "$LIT" "$Q" "$cache" "$out" 51 64
python3 -B -m unittest test.test_graded_layer test.test_graded_jump
```
