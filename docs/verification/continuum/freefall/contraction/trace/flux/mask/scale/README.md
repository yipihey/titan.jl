# Testing flux corrections in the units actually applied

The Newton update adds s_F δ_F to a face flux. Write A for the larger
of |F| and c E_face, with arithmetic mean energy on interior faces and
the adjacent cell energy on a boundary. The existing column scale s_F
is the maximum of A, 10⁻¹² c ΣE_face and c times 10⁻³⁵ erg cm⁻³.
When A is smaller than either floor the [mask trial](../README.md)
counts only A δ_F in the step test. Its denominator is the larger of
A and 10⁻¹⁰ c max(ΣE_face, 10⁻³⁰ erg cm⁻³).

At 5bbfa87 the numerator uses the column scale. No floor or tolerance
was changed. The test applies a known damped step and independently
measures the flux change in the updated state. It covers both boundaries,
an interior face with unequal energies, a flux-dominated case and both
column floors. The old method failed 12 of 24 checks, underestimating
the normalized change by factors of 5e8 to 1e9 on the weak cases.
All 24 passed after the change. The column scale can exceed the step
denominator in near vacuum.

**This experiment changes more than the step test.** The same weights
enter the residual norm, line search and GMRES. Their effect must be
separated before considering a solver change. Only the smoke checks
and five diagnostic trials were run for this revision.

## Comparison with 1b85847

Each pair started from the same a120310 checkpoint. All five pairs
reached equal times with matching configuration and grid. The first
two numerical columns count GMRES iterations including retries. The
last two columns give the largest pointwise difference divided by
the maximum absolute reference value in group 3 (Lyman–Werner).
The links provide the full field comparisons.

| Proposal | Mask | Scale | Energy difference / peak | Flux difference / peak |
|---|---:|---:|---:|---:|
| [200](equal-200.csv) | 104 | 235 | 0.818 | 0.0112 |
| [148](equal-148.csv) | 160 | 261 | 0.963 | 8.62e−6 |
| [166](equal-166.csv) | 277 | 175 | 0.998 | 3.25e−5 |
| [195](equal-195.csv) | 209 | 592 | 0.974 | 1.09e−5 |
| [115](equal-115.csv) | 717 | 1,026 | 0.558 | 5.60e−7 |

Across all five pairs the largest fractional changes in temperature
and density were each below 2.32e−10. The [mask screen](../weights/mask-faces.csv)
had three interior group 3 faces where |F| exceeded both adjacent cE
values, at proposals 148 and 166. The [scale screen](scale-faces.csv)
had none across all groups. This is a useful diagnostic for staggered
variables. It cannot establish accuracy of a weak band. For example,
at 200 the peak energy changed by less than 1% even though the
largest local change exceeded 81% of the original peak.

[Trial summaries](summary.csv), [attempts](start.csv), [outcomes](finish.csv)
and [digests](trials.sha256) identify the trials. Compilation is included
in the first wall time. The [clock log](compare.csv) uses the original
trajectory as reference. Its endpoints differ from the mask comparison.

Use Julia 1.12.6, one thread including BLAS, the original tables, a
fresh OUT and the independent results from 1b85847 as MASK.

```sh
julia -O2 --compiled-modules=existing --project=. --startup-file=no \
  scripts/trace_cloud.jl "$TABLES" "$OUT" "$ORIGINAL" 200 148 166 195 115 --compare
for i in 200 148 166 195 115; do
  python3 scripts/compare_cloud_states.py "$MASK/trial-$i.h5" "$OUT/trial-$i.h5" > "$OUT/equal-$i.csv"
done
python3 scripts/radiation_faces.py "$OUT"/trial-{200,148,166,195,115}.h5
```

The [isolated correction test](step/README.md) restores the reference
residual weights and checks whether the accepted states change.

The [thin flux audit](closure/README.md) evaluates the unsummed radiation
flux equations directly from these saved states.

The [group-local scaling trial](group/README.md) tests the cost of
removing normalization by the total radiation energy.
