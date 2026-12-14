# Infrared momentum in opaque gas

This research branch starts at the Run 56 solver, commit
`6bb989bcb042146bcce9dcf988691628e89d4d52`. Keep its results
separate from the original trajectory. Use a fresh output path
and check source provenance when comparing runs.

## Change under test

A constant-source angular sweep has a spatial error on an opaque
mesh. Each side of a cell boundary sees the adjacent cell source
across a hemisphere. The resulting jump flux approaches c ΔS/4.
For smooth sources and a mean free path short compared with a
shell width, diffusion instead gives c ΔS/(3 Δτ). The spurious
material force can exceed gravity even for very small source jumps.

Use the same interior flux equation selection in all groups.
Group 1 still computes the time-dependent angular history and
Eddington factors. Its transparent constraint uses the lab power
from the angular sweep including the incident bath. The opaque
branch solves the existing comoving first moment equation, including
the temporal term. The interface optical depth and the configured
smooth transition are shared with other groups. The default weights
change from the angular to the moment equation between optical
depths 0.1 and 1. This is an inherited numerical choice. Its effect
at intermediate depth needs verification. The outer boundary
uses the angular constraint as before.

The energy equation and material force share one solved flux.
The angular sweep predicts an auxiliary flux which may differ in
opaque material. The equality between its mean energy and the
evolved moment previously relied on using *its* face powers in
the energy equation. Check this assumption independently. A small
energy ledger error alone cannot validate the closure.

## Assembled flux row

[The diagnostic](../../../scripts/ir_opaque.jl) uses the original
[grey sphere](../../../scripts/background_balance.jl) at half radius.
The static source in units of the incident bath energy B is
2 − (r/R)². The diffusion prediction at half radius is cB/(3χR),
with extinction χ in cm⁻¹. Set the old and new flux equal to remove
its time derivative. Two evaluations of the residual give the
zero of the affine equation in this fixed medium. The table shows
that flux divided by the diffusion prediction. Each row prescribes
the **per-shell** optical depth, so changing the mesh in this table
also changes the total depth. The [regression](../../../test/test_opaque_ir.jl)
separately checks spatial refinement at fixed total depth.

| Shell depth | [Original](archived.csv), n = 16 | [Trial](trial.csv), n = 16 | Trial, n = 128 |
|---:|---:|---:|---:|
| 1 | 1.1593 | 0.98613 | 0.99976 |
| 8 | 6.0007 | 0.99291 | 0.99988 |
| 64 | 48.0003 | 0.99458 | 0.99991 |
| 65,536 | 49,152 | 0.99482 | 0.99992 |
| 10¹⁰ | 7.50004e9 | 0.99482 | 0.99992 |

For motion the gas temperature and radiation energy are uniform,
with homologous velocity and surface speed ±1 km/s. The response
column measures the residual at zero comoving flux relative to
the change produced by 4uB/3. A stationary lab bath requires
a comoving flux of −4uB/3 to first order in u/c. In the opaque
limit a field comoving with the gas should exert no force.
The original equation still gives a response near −1 at depth 64.
The trial gives zero. This test isolates the flux equation at fixed
gas properties. The energy equation need not be stationary.

## Smooth coupled transition test

The [thermal impulse](../../../scripts/ir_transition.jl) starts
from an isotropic lab bath with a smooth rise in gas T⁴ toward
the centre, an ideal equation of state, constant opacity and
homologous inflow. The total optical depths are 0.08, 4, 8, 64 and
512. Each test runs on 8, 16 and 32 shells. All 15 cases accepted
three TR-BDF2 steps and reproduced the second state exactly from
a checkpoint with a fresh nonlinear workspace.

At the third step the largest [storage difference](transition.csv)
is 3.71e−8 of the incident bath energy density in the 16-shell
case at total depth 4. This is 1.94e−4 of the peak absolute
angular energy perturbation. Comparisons here are between two
representations at the same state. The 15 adaptive simulations
stop at different physical times, so this table cannot establish
spatial convergence. The energy ledger column is the signed
imbalance divided by the initial radiation energy of the sphere.

The full cloud is more demanding. In a paired replay from step
239 at the original 100-shell resolution, shell 30 has a gap of
0.443% of its local IR energy. The separate angular and moment
flux divergences account for it. This trial is unsuitable for a
flagship continuation. Retain the results for comparison with a
discretization that transports one conserved radiation energy.

## Repeat

Set ARCHIVE to a separate checkout of the stated solver with the
same Julia 1.12.6 environment. Run from the root of this checkout.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
run_probe() {
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$1" scripts/ir_opaque.jl
}
run_probe "$ARCHIVE" | cmp - docs/verification/ir-momentum/archived.csv
run_probe . | cmp - docs/verification/ir-momentum/trial.csv
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_opaque_ir.jl
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_transient_ir.jl
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_boundary_pressure.jl
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/ir_transition.jl \
  | cmp - docs/verification/ir-momentum/transition.csv
```
