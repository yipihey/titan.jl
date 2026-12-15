# Recovering the failed step 73 and checking its duration

**The original timestep has a positive solution in this replay.**
The first ordinary material solution put the group 3 (Lyman–Werner)
energy of shell 59 at 1.30 × 10⁻³³ erg cm⁻³. Its first restricted
Newton correction proposed −8.26 × 10⁻²⁶ erg cm⁻³. Starting from
the angular moments instead gave 3.85 × 10⁻²⁵ and converged to
3.63 × 10⁻²⁵ erg cm⁻³ in that first solve. The [shell records](full/shells.csv)
include every subsequent correction.

The [replay driver](../../../../../../../../../../../../../scripts/cloud_lw_retry.jl)
reads the [native checkpoint at 72](../path/checkpoint-72/sha256)
from the original-source branch of the preceding experiment. It verifies
the parent contract before adding its own method digests. The
[unmodified direction](full/before/shells.csv) exactly reproduces
every stored shell value, equation, scale and proposed update of
the failed solve. This preliminary evaluation takes zero updates.
The `budget` label on that evaluation in the refined cases records
that zero budget.

Only the starting point of the restricted solve changes. The
original source, all material equations, the positive-energy
requirement, the full-system check, H₂ coupling and the time
error criterion are retained. The first sweep uses E = 4πJ/c
and F = 4πH as in the [previous study](../README.md). The full
proposal's maximum normalized initial direction drops from
7.59 × 10⁹ to 2.26 × 10³. In the two finer replays the old
starting points give positive proposals and much smaller initial
directions than the angular estimates. Test the predictor as a
fallback for an infeasible update before using it routinely.
There is no evidence here that a different starting point
resolves the [signed endpoint at 93](../../../README.md).

## Time refinement

All three calculations use the same 100 shells and the same
initial state. Divide the original proposal of 2,073,525,955,633.5974 s
into equal intervals using the solver's timestep cap. The adaptive
controller can still reject or shorten a step. Each run reached
both words of the [same final clock](verified/checked.csv)
without rejection. These are independent checks of the experimental
branch. They are separate from Run 66 in the explorer.

| Number of steps | Material Newton | GMRES | Restricted updates | Peak time error indicator | Central T (K) | Central ρ (g cm⁻³) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 18 | 120 | 15 | 0.9315 | 115.4021 | 1.47001 × 10⁻¹⁷ |
| 2 | 37 | 423 | 14 | 0.1958 | 115.5838 | 1.47355 × 10⁻¹⁷ |
| 4 | 44 | 331 | 29 | 0.0451 | 115.6429 | 1.47468 × 10⁻¹⁷ |

The [work totals](results.csv) include the extra material
solves after H₂ updates. Across 16 [full residual checks](full/incoming.csv)
the largest undamped direction was 9.81 × 10⁻⁹ or less at a
tolerance of 10⁻⁶. All seven [endpoint checks](verified/band.csv)
passed the angular flux bound, with peak relative thin flux defect
2.22 × 10⁻¹⁰ or less. The full, half and quarter branches took
459, 483 and 506 seconds respectively inside the instrumented
advances. Each includes about 417 seconds of compilation and
peaked at 6.75–7.40 GB process memory.

The [maximum relative temperature difference](verified/matched.csv)
falls from 0.196% to 0.0512% between successive resolutions. Density
differences fall from 0.291% to 0.0857%. The absolute relative change
in integrated H₂ escape falls from 0.0273% to 0.00631%.
These differences suggest temporal convergence for this one
interval. They do not measure the accumulated cloud error or
establish spatial convergence. The [central values](verified/centres.csv)
include the molecular fraction and signed powers at the first face.

## Reproduction

Use the [preceding setup](../README.md#reproduction) with
`w` pointing to the window archive, the pinned project, input
array and single-thread Julia commands. Verify saved results first.

```bash
set -eo pipefail
verify_retry() {
    local data="$1" out="$2"
    mkdir "$out"
    python3 -B test/check_lw_retry.py "$w/path" "$data" "$out/results.csv"
    "${j[@]}" test/check_stream_lw_retry.jl "${inputs[@]}" "$w/path" "$data" "$out/verified"
    cmp "$w/retry/results.csv" "$out/results.csv"
    diff -r "$w/retry/verified" "$out/verified"
}
verify_retry "$w/retry" "$OUT/retry-check"
```

Regenerate with fresh paths. Each invocation reads the same
parent independently. The extra signed-endpoint diagnostic in
the driver runs only if the positive TR solve fails.

```bash
t="$OUT/retry"
mkdir "$t"
cmd=(scripts/cloud_lw_retry.jl "${inputs[@]}" "$w/path")
"${j[@]}" "${cmd[@]}" "$t/full" 73 73 1
"${j[@]}" "${cmd[@]}" "$t/half" 73 74 2
"${j[@]}" "${cmd[@]}" "$t/quarter" 73 76 4
verify_retry "$t" "$OUT/retry-repeat"
```

## Continuing from the recovered proposal

The [matched-clock continuation](chain/README.md) reached the time
of the reference step 93. Its audit includes all intermediate states.

The separate continuation starts at the full step 73 and aims at
the two-part clock of reference step 93. It first tries the original
restricted solve. Only a failure there triggers the angular estimate.
An ordinary material failure returns to the timestep controller.
The full-system check still applies after the restricted solve.

In the [first four accepted steps](prefix77/centres.csv), the
[22 restricted solves](prefix77/rows.csv) all succeeded without
the angular estimate. Steps 74 and 77 each had one error rejection.
The [audit](prefix77/checked.csv) covers this prefix only. Comparing
step numbers alone would mix different physical times. These results
are separate from the Run 66 explorer history.

Use the unpacked reference through 130 as `series`. Its complete
`steps.csv` digest is part of the trial checkpoint contract. Use the
same parent and settings as above. Keep this output in a fresh path.

```bash
chain="$OUT/chain93"
parent="$w/retry/full"
"${j[@]}" scripts/cloud_lw_chain.jl "${inputs[@]}" "$parent" "$chain" 74 93 "$series/steps.csv"
python3 -B test/check_lw_chain.py "$chain" "$OUT/chain-rows.csv"
"${j[@]}" test/check_stream_lw_chain.jl "${inputs[@]}" "$parent" "$series" "$chain" "$OUT/chain-checked" 93
head -23 "$OUT/chain-rows.csv" | cmp - "$w/retry/prefix77/rows.csv"
head -5 "$OUT/chain-checked/centres.csv" | cmp - "$w/retry/prefix77/centres.csv"
```
