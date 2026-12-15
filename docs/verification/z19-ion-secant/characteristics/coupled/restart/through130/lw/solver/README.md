# Why an accepted weak group can violate its own flux equation

At step 67 [face 66](weighted/faces.csv), the absolute flux divided
by the speed of light and the larger adjacent Lyman–Werner (LW)
energy density is **355.03**. For this fully thin face the flux tie
uses the upwind energy and a directional factor bounded by unity.
The incident dipole is zero. The ratio cannot exceed one for an
exact solution. This is a local inconsistency in group 3, distinct
from the infrared ray history and the H₂ line transfer iteration.

The raw momentum row is 1.2031 × 10⁸. The Newton solver divides by
8.4277 × 10¹⁴ and multiplies by 1.4275 × 10⁻⁹. The resulting
2.038 × 10⁻¹⁶ contributes very little to the [exit norm](trace/67/exits.csv)
of 9.70 × 10⁻⁹ against a cap of 10⁻⁵. A small global residual gives
little information about the local tie in this weak group. Additional
masking of weak groups, as in the [5c940226 trial](../../../through96/wien/README.md),
needs an independent flux check.

The [replays](trace/verified.csv) of steps 67 and 93 reproduce the full
native states, profiles, solver counts and angular digests. The
[stage audit](weighted/stages.csv) verifies the final held-field
energy and momentum rows for both stages of each step against the
actual Newton exit. Its frozen transport estimate is a separate
linear approximation. The following test recomputes the full angular
field every time it evaluates the nonlinear equations.

## Solving the radiation equations at fixed material state

Vary 100 energy densities and 101 face fluxes. Use fractional energy
increments and scale each flux increment by the larger of its
magnitude and the speed of light times the larger adjacent energy
density. Divide each residual by the sum of absolute derivatives in
these coordinates. This removes dependence on the energy in other
groups. Divide the thin flux defect in energy density units by the
largest of the adjacent energy densities and the absolute flux
divided by the speed of light.

For this test require positive energies, no thin bound failures and
a maximum row residual, thin defect and proposed relative update
all within the existing Newton tolerance of 10⁻⁶. The last check
guards against a small residual in a poorly conditioned system.
Use at most eight corrections as a work limit for comparing methods.
Stop before applying a nonpositive energy proposal. A failed full
Newton direction does not prove that a positive root is impossible.

| Step | Stage | Initial LW field | [Full angular derivative](direct/block.csv) | Maximum thin defect on success |
|---|---|---|---|---|
| 67 | TR | Recorded TR | 3 corrections | 1.54 × 10⁻⁹ |
| 67 | BDF | Recorded BDF | 15 nonpositive proposals | — |
| 67 | BDF | Recorded TR | 4 corrections | 2.82 × 10⁻¹⁰ |
| 93 | TR | Recorded TR | 1 nonpositive proposal in shell 1 | — |
| 93 | BDF | Recorded BDF | 5 nonpositive proposals | — |
| 93 | BDF | Recorded TR | 5 corrections | 1.37 × 10⁻¹³ |

The BDF comparisons change only the starting guess. All use the
original time history, including the recorded TR state. None of these
tests advances the cloud. The normalized gas residual at the step 93
endpoint remains 1.897 × 10⁻⁵ in units of shell mass times sound speed
squared per stage duration. The [gas accuracy question](../../../through120/energy/README.md)
and the first stage remain open.

## Cost of the angular response

[Lagging the angular derivative](lagged/block.csv) failed all six
tests. Five proposed nonpositive energies and one exhausted its
budget. The [split derivative](../../../../../../../../../scripts/stream_lw_response.jl)
retains the angular response. It groups independent local columns
by stencil, differentiates the two angular coefficients locally
and runs the LW Bézier sweep separately for each energy column.
It includes the angular pressure work. Two independent directions
check the local column grouping. Each full matrix is compared
against direct automatic differentiation at the same state.

Across [18 paired assemblies](split/comparison.csv), the largest
absolute row difference summed over columns and divided by the
absolute reference row sum is 1.16 × 10⁻¹⁶. All six stopping decisions
and iteration counts match. At the three resolved states, differences
in energy and flux relative to their respective profile maxima are
below 1.35 × 10⁻¹⁴. Warm single-thread assembly took 174.65 s direct
and 11.98 s split, with 5.34 and 0.47 GB allocated cumulatively.
The 14.6-fold improvement applies only to this restricted matrix.
It excludes compilation, the solve, line transfer and other equations.

## Reproduction

Use the [pinned environment](../../../README.md#reproduce-the-solve)
and a fresh OUT. First check the archived measurements. The native
reader also requires h5dump.

```bash
set -eo pipefail
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
v="$r/through120"
d="$r/through130"
l="$d/lw/solver"
series="$OUT/read130"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$d/cloud.h5" "$series"
cat "$v/restart.csv" > "$series/restart.csv"
tail -n+2 "$d/leg/restart.csv" >> "$series/restart.csv"
cp -R "$v/checkpoint-66" "$v/checkpoint-67" "$r/through96/checkpoint-92" "$v/checkpoint-93" "$series/"
python3 -B test/check_stream_newton.py "$series" "$l/trace" "$OUT/stages.csv"
cmp "$l/trace/stages.csv" "$OUT/stages.csv"
python3 -B test/check_stream_lw_stage.py "$series" "$l/trace" "$OUT/weights"
diff -r "$l/weighted" "$OUT/weights"
python3 -B test/check_stream_lw_blocks.py "$Y" "$l/trace" "$l/direct" "$l/lagged" "$l/split"
```

To regenerate, use one Julia thread and one BLAS thread per process.
Only deserialize stage files just created locally in this environment.
They are disposable diagnostics specific to this Julia version.

```bash
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
trace="$OUT/lw-trace"
"${j[@]}" scripts/cloud_stream_newton.jl --lw "${inputs[@]}" "$series" "$trace" 67 93
python3 -B test/check_stream_lw_stage.py "$series" "$trace" "$OUT/recomputed"
diff -r "$l/weighted" "$OUT/recomputed"
"${j[@]}" scripts/stream_lw_block.jl "$TABLES" "$Y" "$pin" "$trace" "$OUT/direct" 67 93
"${j[@]}" scripts/stream_lw_block.jl --lagged "$TABLES" "$Y" "$pin" "$trace" "$OUT/lagged" 67 93
"${j[@]}" test/check_lw_response.jl "$TABLES" "$Y" "$pin" "$trace" "$OUT/split" 67 93
python3 -B test/check_stream_lw_blocks.py "$Y" "$trace" "$OUT/direct" "$OUT/lagged" "$OUT/split"
```
