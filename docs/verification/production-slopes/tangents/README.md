# An independent thermal derivative at the ionization front

The [earlier rounding study](../branches/README.md) only partly
explained the discrepancy. On solver f9eb08e3, the production
five-point derivative at temperature row 15 with convection off
misses by 6.513e−9 at its best spacing, above 2e−9. This is the
prescribed D1 front, separate from the evolving z = 19 solution.

## Why a higher order stencil still misses

For positive displacements Titan uses the weight
P(x) = 1 + x + (x/(1+x))²/2, with P(−x) = 1/P(x). The same
function maps group energies, isotope weights and the weights
before normalization in the chemical simplex. Expansion gives

```text
log P(x) = x − 7x³/6 + 21x³|x|/8 + O(x⁵).
```

The last displayed term changes sign across zero. Ordinary
five-, seven- and nine-point first differences remove smooth
cubic terms but leave an error proportional to h³. For the
five-point stencil the leading contribution is −(7/2) h³ Jq.
Use qᵢ = vᵢ |vᵢ|³ only for positive weights, zero elsewhere.
Here J is the Jacobian and v is the production test direction.
This **prediction** uses a second automatic derivative product.
It never enters the finite difference estimate.

| Spacing | Measured signed relative error | Predicted leading term |
|---:|---:|---:|
| 0.16 | 3.437e−6 | 3.457e−6 |
| 0.08 | 4.325e−7 | 4.321e−7 |
| 0.04 | 5.328e−8 | 5.401e−8 |

The [signed errors](node15.csv) also include wider stencils and
smaller spacings. At small spacings rounding competes with
truncation. The expansion cannot explain every discrepancy.

## Three checks of the same first derivative

1. Take five-point estimates F(h) and F(2h) in Titan's original
   variables. The estimate F(h) + [F(h) − F(2h)]/7 removes the
   cubic error using only residual evaluations. Starting at the
   widest original h = 0.01, double four times. This gives four
   nested estimates, with the largest individual displacement
   below 0.01 for this normalized direction in all four phases.
2. Keep the residual code unchanged. For the positive weights only,
   use Titan's inverse map to realize the smooth ratio exp(x).
3. Independently repeat with the ratio (1+x/2)/(1−x/2). Both
   ratios equal one at zero and have derivative one there.

The [summary](summary.csv) uses all 101 temperature nodes including
the exterior condition. Every native five-point estimate on the
original grid matches the production test bit for bit. All three
paths give identical residuals at zero. For each node take the
smallest relative error and the best maximum over adjacent
spacings, then maximize each statistic over nodes. Original and
extended grids are recorded separately. For the extrapolation,
max_h is the coarsest input spacing. No estimate depends on
an automatic derivative except when measuring its error.

| Original direction without convection | Worst best | Worst adjacent pair |
|---|---:|---:|
| Production five-point | 6.513e−9 | 7.946e−9 |
| Native with cubic term removed | 8.934e−10 | 1.120e−9 |
| Exponential, extended five-point | 2.397e−10 | 1.047e−9 |
| Rational, extended five-point | 7.461e−10 | 7.762e−10 |

The three alternatives meet the original 2e−9 and 1e−8 bounds
for angles 0, π/2, π/4 and −π/4, with convection off and on.
The closest extrapolated best error is 1.833e−9 at node 55 for
−π/4 without convection. This leaves limited margin for changes
in rounding on other systems. No result here certifies the other
equations, nonlinear convergence, or the physical front model.

## Reproduce

Use Julia 1.12.6 and the parent [single-thread settings](../branches/README.md).
Set SOLVER to f9eb08e3, choose a fresh OUT directory and run from
the verification checkout.

```bash
set -eu
mkdir "$OUT"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/front_tangents.jl "$OUT/front.csv"
"${j[@]}" test/test_front_tangents.jl
python3 -B scripts/front_tangents.py "$OUT/front.csv" "$OUT/report"
for file in summary node15
do
    cmp "$OUT/report/$file.csv" "docs/verification/production-slopes/tangents/$file.csv"
done
python3 -B test/test_front_tangents.py
```

The recorded run reused a Julia process after a preliminary spacing
scan. The same production fixture supplied all curves. The
[coordinate tests](../../../../test/test_front_tangents.jl) check
both production weight functions, the inverse and the fourth-order
coefficient with 256-bit arithmetic.
