# Hydrogen and temperature under revised material transport

Use the same saved state at step 2332 and end at the same two-part
clock as Run 104 at 2336, an interval of 356,264.70 s. The previous
[chemistry-only replay](../../graded/README.md) changed the reconstruction
of advected chemical fractions. Revision 471c4992 also uses the graded
interpolation for density, specific energy and nuclear abundances and
the same mass flux in gravitational work. This is a local test. Earlier
steps accumulated errors from the old fluxes and the state at 2332
cannot serve as the starting point of a corrected physical trajectory.

## Solver and clock comparison

[Solver work](work.csv) · [Shell 32 at the original times](comparison.csv)

The adaptive replay (n = 0) uses the 275,506.78 s proposal from the
checkpoint and targets only the last time. Two error rejections reduce
the first accepted timestep to 40,214.75 s. The other runs target each
original time (n = 1) or each half interval (n = 2). Each permits
additional steps. The clocks match exactly at shared targets. The
last adaptive step is only 5,108 s, so its controller state should
not be compared directly to the others. The realized intervals do
not provide a uniform refinement ratio.

All 68 recorded stages have positive free hydrogen in every shell.
The runs use TR-BDF2 throughout. Neither the error estimates nor the
nonlinear convergence criteria were relaxed.

| Measure | Adaptive | n1 | n2 |
|---|---:|---:|---:|
| Steps | 7 | 9 | 18 |
| Error retries | 2 | 1 | 0 |
| Newton iterations on accepted attempts | 58 | 73 | 139 |
| GMRES iterations including retries | 427 | 395 | 598 |
| Minimum free H across stages (ppm) | 8.726 | 8.949 | 7.551 |
| Final free H in shell 32 (ppm) | 195.846 | 195.897 | 196.041 |
| Sum of absolute energy imbalances / sum of absolute flux work | 5.77 × 10⁻⁷ | 2.66 × 10⁻⁷ | 8.36 × 10⁻⁷ |
| Maximum gross radiation residual / shell radiation energy | 0.00180 | 0.00156 | 0.000626 |

The maximum absolute n2 versus n1 differences at the four shared times
are 0.0253 K and 0.145 ppm free H. The relative difference in integrated
H₂ escape is 9.7 × 10⁻⁹. The gross radiation residual decreases but
the relative energy imbalance increases. The peak scaled H₂ residual
also increases from 2.38 × 10⁻¹² to 5.04 × 10⁻¹⁰. Finer sampling
does not guarantee a smaller nonlinear residual.

The sequential adaptive, n1 and n2 solves took 332, 251 and 404 s
inside the stepper. The first includes 76 s of compilation. Peak
process RSS was 3.14 GB. These timings exclude the separate stage
audit. They measure a short interval from an inherited state with
one Julia thread, one BLAS thread and a second calculation sharing
the laptop.

## Accounting for the change in molecular hydrogen

[Material replay](material/inventory.csv) · [Chemistry-only replay](chemical/inventory.csv)
· [Fixed-state and stationary-flow checks](mass.md)

For gas mass M and the fraction x of hydrogen nuclei in H₂, integrate
each term in the solver equation for Mx. Each midpoint contribution
uses its stage duration multiplied by 1 + B, where
B = (1−γ)²/[γ(2−γ)] and γ = 2−√2. Each endpoint uses its own
stage duration. This includes the TR-BDF2 history of the conserved
product. A backward Euler step would contribute its full duration once.

Subtract x₀(M₁ − M₀) from the advection integral and divide all
terms by M₁. This identity explains the finite change in x. The
adjusted transport term includes any residual of the mass equation
and uses the initial abundance throughout. It does not isolate the
instantaneous material derivative. The separate storage gap compares
the two checkpoint products against integrated storage. The remainder
compares Δx against the sum of the three contributions and the
integrated nonlinear residual. Neither is subtracted from the result.

At matched original output times, the chemistry-only n1 solution ends
at 1,264.196 K and the material n1 solution at 1,433.908 K. The revised
adaptive run ends at 1,433.934 K. The chemistry-only n1 shell gains
0.243% mass, while material n1 loses 0.382%. The chemical source changes
from net formation to net destruction. The table gives contributions
in parts per million of hydrogen nuclei.

| n1 replay | Transport adjusted for mass | Mixing | Chemistry | Δx |
|---|---:|---:|---:|---:|
| Chemical fractions only | −75.94 | −11.99 | +26.07 | −61.85 |
| All revised material fluxes | −78.36 | −11.84 | −104.94 | −195.14 |

The change in the integrated chemical source explains most of the
difference in x. This is a coupled response. The data cannot separate
which flux change produces the heating or certify the shock structure.
The [mass-flow benchmark](mass.md) shows why that requires a finer grid.

## Reproduction

Use the verification checkout with Python 3.12 and HDF5 tools. Set d to
this directory and w to a scratch directory. The compact inputs include
saved stage ledgers and the checkpoint fields used by the independent
endpoint test.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
(cd "$d" && shasum -a 256 -c SHA256SUMS)
ref="$d/../../graded/raw"
python3 -B -m unittest test_material_inventory test_material_transport test_graded_retry
python3 -B test/check_graded_retry.py "$d/raw" "$ref" "$w/check"
for name in comparison work; do cmp "$w/check/$name.csv" "$d/$name.csv"; done
python3 -B test/check_material_inventory.py "$ref" "$ref" "$w/checkC" 1 2 --saved "$d/chemical/endpoints.csv"
python3 -B test/check_material_inventory.py "$d/raw" "$ref" "$w/checkF" 0 1 2 --saved "$d/material/endpoints.csv"
diff -r "$w/checkC" "$d/chemical"
diff -r "$w/checkF" "$d/material"
```

For new solves use the [verified interval](../../README.md) in
"$w/input", the same LIT and single-thread settings, Julia 1.12.6
and clean project F at 471c4992f6764ec7adf0d98cc9ce6da837f76fbd.
Use the linked chemistry-only reproduction to generate "$w/graded".
Run the material replay with an existing package image. Compilation,
timing and memory in the archived cost files depend on the machine.

```bash
julia --project="$F" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/graded_retry.jl "$LIT" "$w/input" "$w/material" 2332 2336 32 0 1 2
for k in adaptive n1 n2; do
  for f in audit sequence radiation; do
    xz -dc "$d/raw/$k/$f.csv.xz" |cmp - "$w/material/$k/$f.csv"
  done
done
python3 -B test/check_material_inventory.py "$w/graded" "$w/input/pin" "$w/newC" 1 2 --initial "$w/input"
python3 -B test/check_material_inventory.py "$w/material" "$w/input/pin" "$w/newF" 0 1 2 --initial "$w/input"
diff -r "$w/newC" "$d/chemical"
diff -r "$w/newF" "$d/material"
```
