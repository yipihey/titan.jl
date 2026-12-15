# Resolving the discrepancy at Run 66 step 151

## What changed the solution?

Starting at the original checkpoint 150, repeat the existing
[combined trial](../README.md) with the extra gas check removed.
Keep the recovery search in the computed Krylov subspace. In the
tables this mode is called `fixed` because the proposal is capped
at the reference duration.

The [search alone](fixed/151/fixed/steps.csv) reproduced the
combined trial's native state, profile, angular digest, radiation
source history, 51 Newton iterations and 1,585 GMRES iterations.
Both used the secondary fit once. The gas check added four IR
calls and passed at every exit. This identifies the search direction
as the cause of the improvement on **this step**. The check still
detects a large residual if recovery is unavailable.

The [check alone](../gas/151/held/restart.csv) triggered a failed
attempt followed by a half step. Starting directly at half duration
reproduced all the physical fields, including the radiation
history. The retry used 3,668 GMRES iterations versus 1,329 for
the direct calculation. It also incremented the rejection counter
and proposed 2.96445 × 10⁸ s next, compared with 3.55734 × 10⁸ s
for the direct solve. Their future timesteps need not coincide.

## Equal-clock refinement

Use the original solver with caps of one half and one quarter of
the accepted 5.928904393823625 × 10⁸ s. Both paths reached all
targets without retries. The [clock and work audit](audit/checked.csv)
checks both words of the endpoint time. Every path begins at the same
unmodified state. None feeds the continued calculation.

| Path | GMRES | Sum of absolute imbalances / H₂ escape | Largest ΔT vs quarters (K) | Relative excess H₂ escape vs quarters |
|---|---:|---:|---:|---:|
| Original full step | 971 | 6.81 × 10⁻⁵ | 0.03717 | 1.01 × 10⁻⁵ |
| Full step with recovery search | 1,585 | 4.79 × 10⁻⁷ | 0.000467 | 1.46 × 10⁻⁵ |
| Two half steps | 2,787 | 1.25 × 10⁻⁷ | 0.0000887 | 2.89 × 10⁻⁶ |
| Four quarter steps | 5,445 | 3.08 × 10⁻⁸ | — | — |

The [profile differences](profiles.csv) show why energy balance alone
is insufficient. The maximum absolute LW energy-density difference
divided by the peak on the quarter-step path falls from 25.31 to
0.0858 with the recovery search. Even the half-step value is 0.0206.
For LW flux the corresponding ratios are 5.24, 3.64 × 10⁻⁷ and
1.64 × 10⁻⁷. The peak temperature difference shifts from shell 2 to
47. The [maximum relative density differences](audit/matched.csv)
are 2.80 × 10⁻⁶, 2.61 × 10⁻⁶ and 5.25 × 10⁻⁷, respectively.
The revised full step gets closer to the refined temperature and
radiation profiles while moving farther from the integrated H₂
escape. Four subdivisions are a comparison, with no claim of an
exact solution or a demonstrated convergence order. The half and
quarter paths use the original solver throughout.

## Reproduction

Follow the [parent setup](../README.md#reproduction) including
the unpacked reference and checkpoints 150–152. For an independent
archive audit use the stored directories.

```bash
d="$en/refinement"
audit="$OUT/refinement-audit"
"${j[@]}" test/check_stream_energy.jl "${inputs[@]}" "$ref" "$audit" \
    "$en/gas" "$en/combo" "$d/fixed" --halves="$d/half" --quarters="$d/quarter"
diff -r "$d/audit" "$audit"
python3 -B test/check_stream_gas_work.py "$d/fixed" "$audit" "$OUT/fixed.csv"
cmp "$d/fixed.csv" "$OUT/fixed.csv"
PYTHONPATH=test:scripts python3 -B test/check_gas_refinement.py "$en" "$d" "$OUT/comparison.csv"
cmp "$d/profiles.csv" "$OUT/comparison.csv"
```

To regenerate use an empty directory and one process per solve.
Set `d="$OUT/regenerated"` for the comparison script and use
`audit="$d/audit"` in the Julia command above. Compare the
generated tables with the saved ones under `$en/refinement`.

```bash
d="$OUT/regenerated"
mkdir "$d"
"${j[@]}" scripts/cloud_stream_projection.jl --modes=fixed "${inputs[@]}" "$ref" "$d/fixed" 151
"${j[@]}" scripts/cloud_stream_subdivide.jl "${inputs[@]}" "$ref" "$d/half" 2 151
"${j[@]}" scripts/cloud_stream_subdivide.jl "${inputs[@]}" "$ref" "$d/quarter" 4 151
```
