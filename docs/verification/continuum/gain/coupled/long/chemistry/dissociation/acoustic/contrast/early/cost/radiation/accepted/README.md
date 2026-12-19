# Local radiation balance at the first loss of accuracy

The archived first-law cloud (341bbab) passes a global energy check
while one radiation equation becomes inaccurate. At step 358 the
largest local residual moves to the centre and grows by twelve orders
of magnitude. Its leading contribution is the lowest frequency group.

| Step | Largest local ratio | Shell | Signed central group 1 (erg) | Global relative energy imbalance |
|---|---:|---:|---:|---:|
| 357 | 4.83e−16 | 55 | −0.774 | 2.07e−20 |
| 358 | 8.11e−4 | 1 | +5.41e14 | 2.48e−20 |
| 359 | 4.54e−3 | 1 | +3.02e15 | 1.63e−20 |

The local numerator sums the magnitudes of the unweighted continuum
energy equations integrated over the two accepted stages and all
groups. The denominator is the final radiation energy in that shell.
The signed value retains cancellation. Positive means storage plus
outward loss exceeds supply. Large outer shells dominate absolute
roundoff in erg. The older global ledger loses small changes when
subtracting the total energies and reports zero change on all three
steps. Neither ratio estimates the physical discretization error.

## Independent checks

The diagnostic build a827682 saved the residuals already evaluated
during line transfer. Both an uninterrupted advance from step 356 and
a restart after 357 matched every original checkpoint exactly, including
the controller and H₂ populations. The restart discarded an incomplete
CSV tail in the scratch directory. The [continuum](radiation_budget.csv),
[line](h2_stages.csv) and [global](conservation.csv) records were
byte-identical between paths. See the [16 checks](checks.txt).

The [independent calculation](independent.csv) restores the face area
to the [central replay](../radiation.csv), integrates both stages and
checks signed group 1 on all three steps. It checks the maximum's energy
from the original HDF5 radii and group energy densities. It checks the
gross error and leading group where the centre is the peak. At 357 it
only bounds the central ratio against the reported maximum. This check
does not independently search the full mesh. The comparison allows one
rounding unit per summed term and twelve for quadrature, geometric
conversion and normalization. This allowance applies only to the test.

## Reproduction

Use Julia 1.12.6, the archived manifest and the original line tables.
Run from the analysis checkout. HERE is this directory, AUDIT is a
clean a827682 checkout, TRIAL is the [original run](../../../adiabat/)
and OUT must be a new absolute path. The browser check needs Playwright
with Chromium. Use the local URL printed by the explorer in another shell.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$AUDIT" \
  "$AUDIT/test/check_radiation_budget.jl" "$TABLES" "$TRIAL" \
  "$HERE/../../../adiabat/prefix.sha256" "$OUT" 357 359
python3 -B test/check_continuum_budget.py "$TRIAL" "$HERE/../radiation.csv" \
  "$OUT/continuous/radiation_budget.csv" > "$OUT/independent.csv"
cmp "$HERE/independent.csv" "$OUT/independent.csv"
bin/titan explore "$OUT/continuous" "$OUT/split"

python3 -B scripts/explorer/verify.py "$URL" run1 "$OUT/continuous"
python3 -B scripts/explorer/verify.py "$URL" run2 "$OUT/split"
node test/explorer_continuum.cjs "${URL}?run=run1" "$OUT/continuous/radiation_budget.csv"
node test/explorer_continuum.cjs "${URL}?run=run2" "$OUT/split/radiation_budget.csv"
```

For each path the server check verified four frames and 198,400 profile
bytes. Desktop and phone layouts each reproduced 24 exported continuum
values. These scratch replays lack supervisor provenance. The first
frame has no accepted step in this interval and shows no budget.
