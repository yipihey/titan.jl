# What set the IR energy differences at steps 231–234?

The [fixed angular comparison](../quarter-check/compared/radiation.csv)
found the largest differences between timestep grids in shells 58–62.
The [direct integration](summary.csv) recovers those differences
from the prescribed source history. Moving a single boundary in time
in the finer replay removes at least 97.4% of each difference at
the eight original maxima. The finite duration assigned to the
endpoint material is the leading effect at these locations.

## Transport checks

All replays use the same fixed spherical mesh and angular quadrature.
The material, including the precomputed scattering source, is external.
Check each input with the [parent procedures](../README.md#reproduction).
The IR energy includes the constant bath for normalization. The
signed numerator uses energy in excess of the bath, in erg cm⁻³.

1. Rebuild the step 230 field and verify its digest. Following the
   prescribed sources with **no subsequent history compression** changes
   the shell energies by at most 2.44 × 10⁻¹⁴ in relative terms across
   all 56 [intervals](capacity.csv) on the three timestep grids. The
   values at the eight target locations are unchanged. This comparison
   retains the earlier history compression and first-moment projection.
2. Independently trace each incoming and outgoing intensity from the
   observation point back to the surface or the initial bath. Integrate
   the affine transfer equation along each segment using the recorded
   extinction and signed emission. When crossing a projection boundary,
   apply the recorded map to the excess, I → (1 + r) I + r B, with
   r the recorded energy shift divided by the total energy before
   projection and B the bath. Keep those factors fixed, including
   in the diagnostic variations. This calculation uses no compressed
   strips. It treats the recovered medium as prescribed, so it cannot
   validate the original scattering iteration or angular closure.
3. For each [quadrature](quadrature.csv) use four Gauss points per
   panel with the same endpoint clustering as the [earlier test](../../../../../bounded/README.md).
   The largest change in a matched difference from 128 to 512 panels
   is 1.47 × 10⁻⁶ or less. The largest discrepancy between the
   512-panel matched differences and the saved values is below
   10⁻⁸. This is a sensitivity study, without a rigorous error bound.

## One time boundary

For the finer member of each pair, let h be c times the last BDF
duration. The previous TR interval is longer than h. Split that
interval h before its end. Use the BDF extinction and emission over
this last h as well as the original BDF interval. This makes the
length over which the last material is held equal to the coarse
one, 2h. Every other coefficient and all projection times and
factors stay fixed. This [duration experiment](duration.csv)
changes the integrated source. It is only a test of the cause.

At the clock of step 234 in shell 58, the quarter-step BDF duration
corresponds to 3.41 × 10¹⁵ cm. The shell spans 4.01–5.19 × 10¹⁵ cm.
Doubling that length changes which core emission reaches this
shell by the endpoint. The half versus quarter difference is
+0.4149%. Extending the final duration changes the quarter-step
energy by +0.4199% of the same local scale. The remaining difference
is −0.00505%. These measurements include all contributing annuli.

## A time-linear diagnostic

Let H be the full step length in cm, with h₁ = H/√2 and
h₂ = H − h₁. For either coefficient z, opacity or excess emission,
construct the line through the recorded values at the actual stage
evaluation times h₂ and H. At distance s back from the end,

    z(s) = z₂ + s (z₁ − z₂) / h₁.

Its integral is h₁ z₁ + h₂ z₂ because H² = 2 h₁².
The [source checks](linear/source.csv) require that identity to
roundoff in every shell. The 16 machine epsilons allow for the sum,
difference, division, and products, using the sum of absolute
contributions to allow cancellation. Extinction and total emission
are nonnegative at both ends of each line. No clipping is used.
A failed check would invalidate this reconstruction.

Along a ray the optical depth is quadratic within each segment.
Integrate the attenuated emission with four Gauss points per panel,
using two and four panels. A two-panel test with χ increasing from
one to two and q = 2χ had 3.45 × 10⁻¹⁰ relative error. It failed the
2 × 10⁻¹⁰ regression check, so the analytic test uses four panels.
The field study separately compares 8 and 32 panels for the shell
integral. Across the [sampled shells](linear/summary.csv) the largest
changes are below 1.43 × 10⁻¹¹ for path integration and 8.18 × 10⁻⁷
for shell integration on the original fixed quarter-step scale.

At the clock of 234 the comparison includes every shell. Both
columns use the same local denominator on each mesh cell.

| Reconstruction | Full vs half | Half vs quarter | Location of finer maximum |
|---|---:|---:|---:|
| Recorded piecewise constant | 0.4451% | 0.4149% | 58 |
| Linear in time | 0.3651% | 0.0860% | 1 |

The central differences barely change between methods. In shell
58 the finer difference with the linear reconstruction falls to
−0.00356%. This test changes the radiation calculation on saved
material only. Preserving integrated coefficients does **not**
preserve the integral of χI. A coupled change would have to use the
same integrated absorption, pressure, face power and history in
both stage equations, and check gas and radiation energy together.

## Reproduction

Use the [parent setup](../README.md#reproduction) with one Julia
thread, a single thread for numerical libraries and a fresh OUT.
Set p to the archived mixed trial folder.

```bash
export PYTHONPATH=test:scripts
a="$OUT/retarded"
"${j[@]}" test/check_mixed_retarded.jl "$r/through230" "$p" "$a" 32 128 512
"${j[@]}" test/check_ir_time_linear.jl "$r/through230" "$p" "$a/linear" 8 32
python3 -B test/compare_mixed_retarded.py "$p" "$a" "$a/summary.csv" "$a/linear" "$a/linear/summary.csv"
for f in capacity duration quadrature summary linear/energy linear/source linear/summary; do
    cmp "$p/retarded/$f.csv" "$a/$f.csv"
done
```
