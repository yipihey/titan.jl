# Non-IR energy corrections inside the coupled solve

Each trial starts from the preceding unmodified Run 60 checkpoint
and covers one complete TR-BDF2 interval. In contrast to the
[fixed-stage sensitivity](../README.md), the BDF history now
contains the newly solved TR state. The trial gas solutions feed
the H₂ transfer iteration. The original midpoint, line closure,
error and step acceptance tests remain active. All control runs must
reproduce their entire archived state before comparison.

## Trial rule

Inside the [offline trace](../../../../../../scripts/cloud_radiation_trace.jl)
only, test a [diagonal correction](../../../../../../scripts/cloud_group_trial.jl)
at an ordinary step convergence exit from each Newton solve. Skip
the angular IR group, masked rows, shells without a combined thermal
equation, and nonfinite or negative predicted roots. The fractional
change must fit in the remaining Newton step tolerance. Evaluate
the complete residual again at fixed line field. Keep the proposal
only when the thermal selection is unchanged, convection remains
admissible, the sum of absolute radiation energy residuals decreases
and the full weighted maximum remains within its original cap.
The next radiation transfer sees the result before stage acceptance.

## Results with the ordinary Newton cap

All 16 proposed batches passed. [Work and budgets](work.csv) use
the same physical times and configuration. No interval had a retry.
The residual ratio sums absolute group energy residuals multiplied
by their quadrature durations across both stages, then divides the
trial by the control. The scaled norm is the larger of the two last
Newton acceptance norms, including all equations.

| Step | Gross ratio | Scaled norm, control | Scaled norm, trial | GMRES, control → trial |
|---:|---:|---:|---:|---:|
| [332](332.csv) | 0.0616 | 2.03 × 10⁻¹² | 1.23 × 10⁻⁹ | 82 → 70 |
| [357](357.csv) | 0.1804 | 2.19 × 10⁻¹¹ | 1.23 × 10⁻⁹ | 49 → 49 |
| [419](419.csv) | 0.1781 | 4.06 × 10⁻¹³ | 7.95 × 10⁻¹⁰ | 66 → 66 |
| [420](420.csv) | 0.2129 | 2.62 × 10⁻¹³ | 7.52 × 10⁻¹⁰ | 68 → 68 |

The [profiles](profiles.csv) differ by at most 2.46 × 10⁻¹¹ K in
temperature and 1.75 × 10⁻¹⁵ in absolute H₂ fraction. The actual
H₂ and HD continuity rows remain highly sensitive to those small
changes. At 419 the integrated central H₂ tracer contribution moves
from −232 to +83, in units of the hydrogen fraction. This diagnostic
excludes the separate mass equation. See the [chemistry
audit](../../refinement/README.md) for the significance of these
numbers. A reduction in gross radiation residual alone cannot certify
the trajectory. In particular, at 419 the signed sum improves much
less, from +3.16 × 10³⁹ to +2.71 × 10³⁹ erg.

## Requiring each correction to preserve the current norm

The [guarded replay](guarded/work.csv) additionally requires that the
largest fractional change and the recomputed weighted residual norm
each stay within the pre-correction norm of that Newton solve. This
tests whether tightening the local acceptance rule can protect the
other equations. Eleven of sixteen batches passed.

| Step | Kept | Gross ratio | Scaled norm, trial | GMRES, control → trial |
|---:|---:|---:|---:|---:|
| [332](guarded/332.csv) | 4/4 | 0.0713 | 1.98 × 10⁻¹² | 82 → 75 |
| [357](guarded/357.csv) | 3/4 | 0.1897 | 2.19 × 10⁻¹¹ | 49 → 51 |
| [419](guarded/419.csv) | 1/4 | 0.6682 | 4.06 × 10⁻¹³ | 66 → 66 |
| [420](guarded/420.csv) | 3/4 | 0.2128 | 4.29 × 10⁻¹³ | 68 → 67 |

The local test cannot constrain a later solve on the changed
trajectory. At 420 the final norm exceeds the control by 64% even
though each accepted change preserved or lowered its own norm.
The [maximum temperature difference](guarded/profiles.csv) stays
below 2.64 × 10⁻¹¹ K. At 419 the signed residual fell from
3.16 × 10³⁹ to 8.10 × 10³⁸ erg, but the gross residual still
amounts to 91% of H₂ escape. The central H₂ tracer contribution
remains near −232. Keep this correction offline. The evidence
supports investigating the conditioning of the coupled equations
before adding an extra residual evaluation to every Newton solve.

## Reproduce

Use the [same solver and input prefix](../README.md) and new folders.
These runs are research diagnostics. Never use trial checkpoints
as input to a managed calculation. The solver source digest is
checked before instrumenting the fresh process.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/candidate/hot/paired
d="$OUT/through421"
t="$OUT/paired"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_radiation_trace.jl "$TABLES" "$Z" "$d/prefix.sha256" "$t" 1 419 357 420 332 --paired
python3 -B test/check_group_trial.py "$Z" "$d" "$t" "$OUT/checked-pair" 332 357 419 420
for f in work profiles
do
  cmp "$OUT/checked-pair/$f.csv" "$p/$f.csv"
done
for k in 332 357 419 420
do
  cmp "$t/trial/$k/corrections.csv" "$p/$k.csv"
done
t="$OUT/guarded"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_radiation_trace.jl "$TABLES" "$Z" "$d/prefix.sha256" "$t" 1 419 357 420 332 --guarded
python3 -B test/check_group_trial.py "$Z" "$d" "$t" "$OUT/checked-guard" 332 357 419 420 --guarded
for f in work profiles
do
  cmp "$OUT/checked-guard/$f.csv" "$p/guarded/$f.csv"
done
for k in 332 357 419 420
do
  cmp "$t/trial/$k/corrections.csv" "$p/guarded/$k.csv"
done
```
