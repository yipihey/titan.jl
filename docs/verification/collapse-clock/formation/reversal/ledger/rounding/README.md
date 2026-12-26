# How much does a discrete gas energy increment matter?

The earlier [energy ledger](../README.md) found a growing residual in
the outer ten shells during the central density reversal. We replayed
Run 106 steps 835 and 836 at three time resolutions and recovered every
accepted endpoint and both full residual vectors exactly. The trials
below start from each saved stage independently. No temperature change
was fed back into the next step or written to a simulation checkpoint.

## Method

In each of shells 92–101 use the previously measured [EOS probes](../shells.csv)
at fixed density, composition, geometry and radiation. Search temperatures
one, two, four, … Float64 increments away from the accepted temperature
in each direction until the specific energy changes. The search can skip
closer changes. Compare the original value and these two alternatives.
Choose the smallest absolute predicted residual using shell mass times
the change in specific energy. Apply the selected temperatures together
to a copy of the endpoint. Recompute the full equations with the same
radiation field held during the final gas solve.

The endpoint trial targets the gas plus radiation residual of the BDF
stage. The combined trial also includes the weighted TR residual in its
target. Both use the same original TR state and conserved BDF history.
The reported sums include both stages in either case. Each shell
contributes once, including where radiation equations are combined
with the temperature equation.

| Substeps per interval | Original (erg) | Endpoint trial (erg) | Combined trial (erg) |
|---:|---:|---:|---:|
| 1 | 4.244e34 | 2.102e34 | 1.982e34 |
| 2 | 9.938e34 | 3.193e34 | 2.233e34 |
| 4 | 2.154e35 | 6.885e34 | 4.175e34 |

These are signed outer-shell residual sums. On quarter steps the combined
trial also reduced the sum of magnitudes from 3.973e35 to 2.001e35 erg.
It changed 36 of 80 temperatures. Across all trials the largest change
was 2.91e−11 K. The mismatch between predicted storage change and
recomputed local energy response summed in absolute value was below
4e−12 of summed absolute predicted changes. Weighting the absolute
integrated mass residuals by endpoint specific energy gives less than
3e−12 of the original signed outer residual.

The [trial results](responses.csv) pass the held-field gas closure check.
They have not been through another line transfer, Newton solve or time
integration. Minimizing a combined residual can increase a stage
residual. The experiment establishes sensitivity to energy rounding
and leaves the origin of the signed bias open. It does not justify
adjusting temperatures after convergence.

## Records and reproduction

[Zone data](zones.csv) use erg for weighted TR contribution, baseline
and trial endpoint contributions and predicted jump. Offset counts
representable temperature increments. mtr and mend are weighted mass
equation residuals in g. In the [summary](summary.csv), gross sums the
magnitudes of the combined shell residuals. response_error sums
absolute differences between measured and predicted changes.

Regenerate the original reversal with ledger capture as described
[above](../README.md). Use its directory as OUT, then use a new TRIAL
directory. The Python check reads the original ledger tables one
directory above the two new CSV files.

```sh
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing -t1 \
  scripts/graded_rounding.jl "$TABLES" "$F" "$OUT" "$TRIAL" 835 836
mkdir "$LEDGER/rounding"
cp "$TRIAL/zones.csv" "$TRIAL/responses.csv" "$LEDGER/rounding/"
python3 -B scripts/graded_rounding.py "$LEDGER/rounding" > "$LEDGER/rounding/summary.csv"
python3 -B test/test_graded_ledger.py
```
