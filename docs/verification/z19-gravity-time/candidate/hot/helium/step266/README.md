# Does the chemistry correction change the 109-iteration step?

The original exact-replay guard failed at step 266 with solver
`7dafa1ed`. The default guard remains in place. An explicit solver
trial saves the new Picard result and compares it with a second
run using the secant predictor. Each starts independently from
the archived 265 checkpoint and reaches the same two-part clock.
The [original experiment](../../../../line-work/README.md) used
the previous solver.

## Earlier effect on a trace species

A second process uses the original solver with the production
direction exception installed in memory. Its state datasets, work
counts, escaped H₂ energy and error estimate match the new Picard
result. All three [qualifying mask decisions](events.csv) are for
He²⁺ in shell 63, two in the predictor and one after GMRES.
The species and shell indices start at one.

The largest [abundance change](profiles.csv) is from 7.04 × 10⁻⁵¹
to 2.77 × 10⁻⁴⁵ of helium there. The sixth radiation group also
changes, with a maximum energy density difference of 1.12 × 10⁻⁵⁹
erg cm⁻³. Temperature, density, velocity and H₂ populations are
identical to the archived step. This particular difference matters
for reproducibility and has no measurable effect on the Newton count.

## Effect of the H₂ iteration

| Updated solver | Gas solves by stage | Newton | GMRES | Line transfers |
|---|---:|---:|---:|---:|
| Picard | 17 + 17 | 109 | 4,002 | 36 |
| Secant | 10 + 10 | 80 | 2,832 | 22 |

The [stage checks](closure.csv) use the same line convergence
tolerance. The [paired results](comparison.csv) include one cold
transfer each. The first includes compilation, so compare work
counts. With secant the maximum temperature difference from the
updated Picard state is 0.000354 K and the maximum absolute
difference in H₂ fraction is 5.23 × 10⁻⁹. These are differences
at one accepted time. They cannot establish the error in the full
collapse. Picard remains the default.

## Reproduction

Use the [helium audit environment](../README.md) and S at `7dafa1ed`.
Omitting `--solver-trial` on S reproduces the original exact-match
failure. Keep trial and probe directories separate.

```bash
t="$OUT/line266"
u="$OUT/probe266"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_line_iteration.jl "$TABLES" "$Z" "$pin" "$t" 266 --solver-trial
"${j[@]}" scripts/cloud_ion_release.jl "$TABLES" "$Z" "$pin" "$u" 266 probe
python3 -B test/check_ion_line.py "$Z" "$d" "$t" "$u" 266 "$OUT/checked266"
cmp "$u/events.csv" "$p/step266/events.csv"
cmp "$t/closure.csv" "$p/step266/closure.csv"
cmp "$OUT/checked266/profiles.csv" "$p/step266/profiles.csv"
```
