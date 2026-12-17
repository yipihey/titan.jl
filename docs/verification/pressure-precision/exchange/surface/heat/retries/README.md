# Why the hot-core timestep halved

[Complete calls](calls.csv) · [Accepted energy budgets](summary.csv) · [Raw trace](retry.tar.xz)

A replay from step 201 reproduced all three Run 92 checkpoints,
timestep decisions, iteration counts and accepted radiation energy
budgets. The solver classified two retries as Newton failures.
All 93 individual Newton solves actually converged. The enclosing
stage exhausted its budget of 25 solves twice in the first TR
stage. Neither rejected stage reached a fresh H₂ transfer after
the initial field. These two stages alone cost 257 of 529 GMRES
iterations.

| Step | Solves | Failed gas checks | GMRES in failed checks | Group 2 share | LW share |
| --- | ---: | ---: | ---: | ---: | ---: |
| 202 | 38 | 34 | 182 | 74.93% | 0.0333% |
| 203 | 9 | 5 | 42 | 79.44% | 0.0377% |
| 204 | 46 | 42 | 217 | 74.14% | 0.0335% |

Counts include discarded work. Group shares use the sum of absolute
energy residuals in the **accepted** stages with TR-BDF2 weights.
The checker independently sums both stage records across all shells
and groups and matches the archived signed, absolute and peak-shell
energies. It also reconciles each retained stage's solve, Newton and
GMRES counts with the H₂ ledger.

## Which constraint is active?

In thermalized shells the solver evolves total gas plus radiation
energy. Before refreshing the H₂ field it subtracts the six radiation
energy residuals from that combined equation to recover the gas
residual. Elsewhere the temperature equation already gives the gas
residual. Every shell must satisfy |Rgas| h / (Δm cₛ²) ≤ 1e-6 using
the local stage duration h. The largest violations occur in shells
1–12. The most recent pre-correction weighted maximum was often LW
energy in a different shell (row 10 on 69 of 81 failed gas checks).
Its location alone gives a misleading explanation of the retries.

For each failed check, hold all variables and the combined row fixed
and set one radiation residual to zero in the subtraction. Test the
maximum over **all** shells again. Group 2 (0.7551–11.2 eV) alone
brings 63 of 81 checks within tolerance, group 4 brings four within
tolerance and LW brings none. The columns `without_g1` to `without_g6`
report these maxima. This is an attribution diagnostic. It cannot
predict a new solution or justify dropping any term.

The [coupled correction trial](../closure/README.md) reduces
retained GMRES work at identical times while keeping every gas
and line acceptance criterion active.

The [heating sensitivity](../../README.md) already constrains LW
accuracy before this interval. The [shielding range](../README.md)
remains a physical limitation in these hotter shells.

## Explorer

The Steps chart and CSV give a lower bound on gas solves without
a subsequent H₂ refresh in **retained** stages. Each retained
stage starts with one transfer request. Every successful gas
check adds a request, including hits in the line cache. Subtract
all requests from the number of retained solves plus the number
of stages, with zero as the minimum possible count. Requests made
on discarded attempts can only reduce this estimate. For steps
202–204 the chart reports at least 8, 5 and 16. The trace counts
9, 5 and 17. The missing two are explained by initial field requests
in the two failed stages. Missing or inconsistent stage data leave
gaps. The bound alone cannot identify which equation caused a retry.

The live test compares the download with the solver and stage files
at 375 and 1300 pixels. Run it on the same published step range.

```bash
node test/explorer_steps.cjs "$URL?run=run92&view=steps&step=204" "$R92"
```

## Reproduce

Restore [the hot interval](../README.md) with its environment. The
probe checks source digests before adding process-local observations.
The archive omits the redundant explorer export.

```bash
r=docs/verification/pressure-precision/exchange/surface/heat/retries
(cd "$r" && shasum -a 256 -c archive.sha256)
tar -xf "$r/retry.tar.xz" -C "$work"
python3 -B test/test_hot_retries.py
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/probe_hot_retries.jl "$work/late" "$LIT" "$work/repeat-retry" 201 204
for run in retry repeat-retry; do
    python3 -B test/check_hot_retries.py "$work/late" "$work/$run" | cmp - "$r/summary.csv"
    python3 -B test/check_hot_retries.py "$work/late" "$work/$run" --calls | cmp - "$r/calls.csv"
done
```
