# When a full Newton update can undo a radiation solution

The [multi-step follow-up](window/README.md) tests the original
source from step 67, including a checkpoint restart, and separates
the effect of the initial angular guess from a source change.

At step 93 the [first recheck](../coupled93/check-1/block.csv)
after a full gas update calls for a further **30.7%** correction
to the central LW energy. The [duration study](../duration/README.md)
traces this to small errors in the thin flux equations. The full
Newton solver normally applies an update before testing convergence.
Here we test the incoming radiation solution first. This addresses a
numerical question independently of the physical angular source.

## Procedure

The [experiment](../../../../../../../../../../../scripts/cloud_lw_certificate.jl)
uses the original material Newton solver followed by the restricted
positive LW solve. During its subsequent full-system check it
assembles a fresh Jacobian and computes the ordinary Newton direction.
No cross-stage reuse or wake-up adjustment is allowed on this path.
Before applying the update it requires all of the following.

* Convection passes the solver's admissibility test.
* The full undamped Newton direction in the ordinary solver norm
  is at most the configured tolerance, 10⁻⁶.
* Both the solver's weighted residual and an independent residual
  evaluation including constrained rows pass that same tolerance,
  using the original scales and weights. The ordinary update
  path permits up to ten times this residual after a small step.
* The subsequent LW calculation still requires positive energies,
  its physical flux bound, normalized energy and flux residuals,
  thin flux constraint and relative update test. The material
  iteration budget includes the fresh direction. H₂ closure and
  the time error controller remain active.

If the preliminary test fails the solver applies its usual update
and the alternating procedure continues. All [eight preliminary
tests](checks.csv) pass here. Each radiation solution is identical
across the check in every stored shell energy and outer face flux,
the proposed next values, raw residuals and scales. These two
trials do not test the fallback after a failed preliminary test.

## Unchanged source at step 127

From checkpoint 126 the original trajectory took two steps with
one retry. The [earlier alternating solve](../README.md) and this
experiment each take the same full proposal without a retry. Compare
the two single steps to isolate the effect of testing first.

| Work | Earlier alternating solve | Incoming check |
|---|---:|---:|
| Material Newton iterations | 70 | 49 |
| GMRES iterations | 2,057 | 1,500 |
| Restricted updates | 36 | 11 |
| Full rechecks | 29 | 4 |
| H₂ transfers | 6 | 6 |
| IR calls | 3,539 | 2,031 |

The [same-step comparison](same_step.csv) finds maximum relative
changes of 1.21 × 10⁻¹³ in temperature and 6.62 × 10⁻¹⁴ in density.
The maximum LW energy change is 9.30 × 10⁻²⁹ erg cm⁻³. The
proposed *next* duration rises from 1.500 × 10⁹ to 1.687 × 10⁹ s
as a result of the lower iteration count. Neither experiment has
demonstrated that the next proposal succeeds.

## Matched angular source at step 93

The original source gives a negative central TR endpoint in the
[restricted solve](../README.md#why-the-same-method-stops-at-93).
Changing when to test the full solve cannot by itself correct a
failure before that test. Use the same experimental source as in
the [previous failed attempt](../coupled93/reason.txt). The first
[incoming direction](cert93/incoming.csv) is 1.04 × 10⁻⁷ and the
weighted residual is 6.10 × 10⁻¹². The radiation solution already
passes. This lets both stages complete with 50 material iterations,
16 restricted updates, 1,540 GMRES iterations and six H₂ transfers.
The original reference used 22 material iterations and 541 GMRES
iterations. It did not require a separate radiation check.

The [native comparison](same_step.csv) at the same clock gives a
maximum relative temperature change of 1.61 × 10⁻⁵ and an integrated
H₂ escape change of 8.53 × 10⁻⁷ relative. The maximum LW energy
difference is 4.90 × 10⁻²³ erg cm⁻³. The source and solve have
both changed relative to Run 66. This is evidence for convergence
of one numerical step using that source. It does not establish the
physical suitability of the closure or the accuracy of the gas in
local energy units.

## Independent checks and limits

The checkpoint reader reconstructs the IR history, matches both
clock words and verifies the input and trial methods. It repeats
the endpoint LW evaluation with the applicable source. The
[93 snapshot](checked93/band.csv) reduces the maximum normalized
thin flux defect from 1.005 to 6.63 × 10⁻¹⁰ and eliminates all
three violations of the physical bound. The [127 snapshot](checked127/band.csv)
has a maximum defect of 8.09 × 10⁻¹⁶ over 71 fully thin faces.
The [reference interval](checked127/checked.csv) through original
128 uses 4,664 GMRES iterations. Changing the number of time
steps affects the [physical comparison](checked127/matched.csv).
The maximum relative temperature difference there is 8.53 × 10⁻⁶.

The adjusted absolute imbalance divided by H₂ escape falls from
8.13 × 10⁻⁶ to 1.57 × 10⁻⁹ [at 93](checked93/checked.csv) and
from 8.00 × 10⁻⁶ to 9.28 × 10⁻⁸ over the interval after 126.
The [93](cert93/cost.csv) and [127](cert127/cost.csv) step timers
include 412 and 411 seconds of compilation in 557 and 565 s.
Peak process RSS was 6.64 and 6.81 GB. Each allocated about 38 GB
cumulatively including compilation. Compare work counts here.
Measure warm time and allocation per physical interval before
claiming a speedup.

The [earlier failure at 67](../README.md#angular-source-consistency)
with the matched angular source occurs during the restricted solve,
before this new check can help. Do not install this source or either
trial checkpoint into Run 66. The evidence favors testing the fresh
incoming direction and residual in longer trials with the original
source, starting before the first discrepancy in the [history](../duration/history.csv).

## Reproduction

Use the [parent setup](../README.md#reproduction) with the pinned
solver, merged series and native checkpoints including 126–128.
Keep each command in a separate process with one Julia and one
BLAS thread. Check the archived trials first.

```bash
set -eo pipefail
i="$m/incoming"
for k in 93 127; do
    if [ "$k" = 93 ]; then mode=matched; target=93; else mode=incoming; target=128; fi
    "${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$i/cert$k" "$OUT/audit$k" "$mode" "$target"
    diff -r "$i/checked$k" "$OUT/audit$k"
done
python3 -B test/check_lw_incoming.py "$i" "$m" "$series" "$OUT/paired"
for t in same_step checks; do cmp "$i/$t.csv" "$OUT/paired/$t.csv"; done
```

To repeat the two solves, use fresh output paths. The first
command uses the experimental angular source and the second
uses the original one. File metadata, memory and timing may vary.

```bash
trial=(scripts/cloud_lw_certificate.jl "${inputs[@]}" "$series")
"${j[@]}" "${trial[@]}" "$OUT/cert93" 93 matched
"${j[@]}" "${trial[@]}" "$OUT/cert127" 127 original
for k in 93 127; do
    cmp "$i/cert$k/steps.csv" "$OUT/cert$k/steps.csv"
    if [ "$k" = 93 ]; then mode=matched; target=93; else mode=incoming; target=128; fi
    "${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$OUT/cert$k" "$OUT/replay$k" "$mode" "$target"
    diff -r "$i/checked$k" "$OUT/replay$k"
done
python3 -B test/check_lw_incoming.py "$OUT" "$m" "$series" "$OUT/repeated"
for t in same_step checks; do cmp "$i/$t.csv" "$OUT/repeated/$t.csv"; done
```
