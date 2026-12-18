# Mixed IR trial through step 240

The same trial resumed from the [original experimental bundle at
234](../leg/checkpoint-234/sha256). The six [additional steps](leg/steps.csv)
include two [timestep error retries](leg/restart.csv), at 235 and
238. No Newton rejection occurred. Starting from the Run 66 parent
at 230, the ten accepted steps advance 146.69 days. This is still
an experimental continuation. It cannot extend the public reference
trajectory without validating the mixed transport approximation
and accounting for the inherited history.

## Optical depth and gas evolution

The largest adjacent-shell pair depth crosses unity at the first
stage of 236. At this point the optically thick end of the momentum
interpolation is active on at least one face. These depths use
continuum transport opacity. They do not describe shielding in the
LW band or individual H₂ lines.

| Step | Central T (K) | Central density (g cm⁻³) | H nuclei in H₂ at centre | Peak pair depth at endpoint |
|---|---:|---:|---:|---:|
| 235 | 2459.53 | 1.292 × 10⁻⁷ | 0.89972 | 0.889 |
| 236 | 2540.91 | 1.889 × 10⁻⁷ | 0.88435 | 1.608 |
| 237 | 2616.38 | 2.639 × 10⁻⁷ | 0.86938 | 2.697 |
| 238 | 2680.26 | 3.461 × 10⁻⁷ | 0.85631 | 4.108 |
| 239 | 2774.19 | 5.068 × 10⁻⁷ | 0.83663 | 7.360 |
| 240 | 2860.71 | 7.091 × 10⁻⁷ | 0.81836 | 12.453 |

The [native state audit](checked/states.csv) identifies the
checkpoint and angular digest at each clock. The [interval audit](checked/intervals.csv)
includes both stages beginning at 231. At 240 the inherited
scalar versus angular mismatch is still about 1%. The first
interval's peak scalar residual divided by local final angular
energy reaches 5.09 × 10⁻⁶. This diagnostic uses its own scaling.
The newly introduced scalar versus angular increment is below
6.03 × 10⁻⁷ in both stages of every step from 235 through 240.
The [shell records](checked/mixed.csv.xz) report the individual terms.
A small increment does not validate the angular distribution.

The ten [LW estimates](lw.csv) use the current and previous fields
at the current material state. The largest direct dissociation
exposure is in shell 97 on every step. At 240 it is 6.25 × 10⁻¹⁷
per molecule over 516,538 s. The largest change on replacing that
field by its previous value is 8.60 × 10⁻²⁴ in shell 17.
These are frozen local rates multiplied by the accepted duration.

## LW exchange with the gas

The [native rate calculation](native/shells.csv) doubles group
three energy on a copy. The [central values and shell maxima](native/peak.csv)
agree with the independently reconstructed forward product to
1.98 × 10⁻¹⁶ in relative terms or better. As a separate test,
replace both group three energy and flux by the previous endpoint's
values at fixed current gas state and recompute the coefficients.
The [exchange comparison](native/exchange.csv) differences each
source before summing to keep weak contributions visible. For
each group g, use the native specific exchange and acceleration

    Q_g = c κ_E,g E_g − emiss_g − Λ_line,g / ρ
    a_g = χ_mom,g F_g / c

The largest Δt Σ_g |δQ_g| / c_s² is 1.03 × 10⁻¹⁶ in shell 10
at 240. The largest Δt Σ_g |δa_g| divided by the smaller neighboring
sound speed is 1.35 × 10⁻²³ or less at interior face 30 at 233.
Using the smaller speed reports the larger of the two normalized
effects. The first face is the origin. This test uses the native
local diagnostic pass with the H₂ line field held out. It measures
changes to radiative exchange, excluding changes to chemical
binding and subsequent transfer. Near machine precision the numbers
indicate a scale only. A stage with a rising source must still
refresh transport and recheck the coupled system.

## Which term caused the retry at 235?

The [diagnostic replay](retry235/errors.csv) traced the pinned
estimator on a copy starting at 234. Each value is the maximum
dimensionless error estimate over the relevant cells or faces.
The acceptance limit is 1.2.

| Proposal (s) | Density | Velocity | H₂ | IR | LW |
|---:|---:|---:|---:|---:|---:|
| 1,307,605 | 1.24757 | 0.47075 | 0.10222 | 0.08384 | 9.17 × 10⁻¹⁸ |
| 915,324 | 0.53401 | 0.20633 | 0.04097 | 0.09001 | 6.37 × 10⁻¹⁷ |

Central density controlled both attempts. At the first LW maximum
in shell 5 the existing log offset was 0.01157 erg cm⁻³ compared
with 8.85 × 10⁻¹⁸ erg cm⁻³ of LW energy. The radiation weight
was 0.000219. This controller already discounts this weak field.
The small score cannot validate the field's relative accuracy.
Relaxing that score would have left this rejection unchanged.

An independent calculation checks the weighted differences for
each family and each radiation group against the recorded input
triples. The [comparison](equality.csv) requires identical material
data, controller, profiles, angular history and solver work. Both
copies started cold from 234. The file hashes differ because the
HDF5 containers differ. Their decoded values match.

## Cost and restart

The [history replay](checked/history.csv) reconstructs all twenty
intervals from the reference bundle at 230. At 240 there are
517,052 angular pieces and 294 history entries. The checkpoint uses
472,825 bytes. Across all ten steps the [original](../leg/work.csv)
and [additional](leg/work.csv) legs used 14,511 full angular sweeps
in 4,542 requests. The [single-thread step timers](leg/cost.csv)
range from 27.9 to 73.0 s after the cold start of the new process.
Peak RSS including compilation was 7.08 GB. Each process shared
the host with other calculations.

## Matched half steps

The [twenty-step trial](half/steps.csv) covers the same ten
intervals from 230. Each accepted duration is exactly half the
corresponding recorded duration. Both clock words match at every
coarse endpoint. The [first eight steps](half-prefix.csv) also
reproduce the earlier four-interval refinement. Check both full
checkpoint contracts separately because the longer reference
changes the digest of the schedule. All remaining fields including
the native material data agree exactly.

At the clock of 240 the [largest density difference](half-check/compared/profiles.csv)
is +1.65% in shell 2. The original temperature is 0.236% higher
at the centre and the H₂ fraction is 0.265% lower. Angular energy
differs by 0.560%. The [peak LW energy difference](half-check/compared/lw.csv)
is 6.79% of the refined field maximum. Its estimated direct effect
on fractional H₂ destruction remains below 1.35 × 10⁻²⁴ at this
endpoint. The [pair depth](half-check/intervals.csv) reaches
12.12 compared with 12.45 in the original experiment.

## Matched quarter steps

The [40-step integration](quarter/steps.csv) matches every
original clock. The [first sixteen subdivisions](quarter-prefix.csv)
also reproduce the shorter quarter-step trial through the clock
of 234. The [common reference norm](quarter-check/compared/order.csv)
uses the quarter-step solution in both denominators.

| Field at the clock of 240 | Full vs half | Half vs quarter | Observed order |
|---|---:|---:|---:|
| Density | 1.660% | 0.374% | 2.15 |
| Temperature | 0.236% | 0.0541% | 2.13 |
| H₂ fraction | 0.265% | 0.0608% | 2.12 |
| Velocity | 1612 cm/s | 382 cm/s | 2.08 |
| Angular IR energy | 0.561% | 0.128% | 2.13 |

These are spatial maxima at one time. The angular error grows
under refinement through 233. At 234 the largest half versus
quarter difference is still in shell 58. By 238 the centre
dominates both maxima. The later apparent second order does
not clear the [earlier radiation error](../retarded/README.md).
At 240 the [LW energy difference](quarter-check/compared/lw.csv)
is 8.26% of the quarter-step peak. The direct effect on the
frozen dissociation exposure is below 1.62 × 10⁻²⁴ there.

## Reproduction

Use the [parent environment](../README.md#reproduction) and set
`p` to the archived mixed trial directory. Start in a fresh output
folder. To repeat the simulation use the first command. To check
the archived copies use the remaining commands with the archived
step 234 parent. The contents of each HDF5 file determine its hash.

```bash
"${j[@]}" scripts/ir_mixed_trial.jl "${inputs[@]}" "$p/leg/checkpoint-234" 240 "$OUT/through240"
v="$p/through240"
a="$OUT/collected"
python3 -B scripts/stream_series.py "$p/leg" "$v/leg" "$p/leg/checkpoint-234" 240 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 230 240 "$OUT/checked"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$a" 230 240 "$OUT/checked/history.csv"
python3 -B test/verification_csv.py "$v/checked" "$OUT/checked"
python3 -B test/check_mixed_lw.py "$a" "$OUT/lw.csv"
cmp "$v/lw.csv" "$OUT/lw.csv"
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$a" "$OUT/native" 231 240 "$r/through230"
diff -r "$v/native" "$OUT/native"
"${j[@]}" -L scripts/stream_error_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$p/leg/checkpoint-234" 235 "$OUT/retry235"
cmp "$OUT/retry235/errors.csv" "$v/retry235/errors.csv"
python3 -B test/check_ir_restart.py "$v/leg" "$OUT/retry235" 235 "$OUT/repeat.csv"
python3 -B test/check_ir_restart.py "$v/leg" "$v/retry235" 235 "$OUT/saved.csv"
cmp "$OUT/saved.csv" "$v/equality.csv"
"${j[@]}" -L scripts/ir_mixed_refine.jl scripts/ir_mixed_trial.jl "$a/steps.csv" 2 \
    "${inputs[@]}" "$LEG/checkpoint-230" 250 "$OUT/half240"
h="$OUT/half240-check"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$v/half" 230 250 "$h" "$a" 2
python3 -B test/compare_ir_trials.py "$a" "$v/half" 2 10 "$h/compared"
python3 -B test/check_mixed_lw.py "$a" "$v/half" 2 "$h/compared/lw.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$v/half" 230 250 "$h/history.csv"
python3 -B test/check_ir_restart.py --half-prefix "$p/half" "$v/half" "$p/leg" "$a" "$OUT/half-prefix.csv"
python3 -B test/verification_csv.py "$v/half-check" "$h"
cmp "$OUT/half-prefix.csv" "$v/half-prefix.csv"
"${j[@]}" -L scripts/ir_mixed_refine.jl scripts/ir_mixed_trial.jl "$a/steps.csv" 4 \
    "${inputs[@]}" "$LEG/checkpoint-230" 270 "$OUT/quarter240"
e="$OUT/quarter240-check"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$v/quarter" 230 270 "$e" "$a" 4
python3 -B test/compare_ir_trials.py "$a" "$v/half" 2 10 "$e/compared" "$v/quarter"
python3 -B test/check_mixed_lw.py "$a" "$v/quarter" 4 "$e/compared/lw.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$v/quarter" 230 270 "$e/history.csv"
python3 -B test/check_ir_restart.py --quarter-prefix "$p/quarter" "$v/quarter" "$p/leg" "$a" "$OUT/quarter-prefix.csv"
python3 -B test/verification_csv.py "$v/quarter-check" "$e"
cmp "$OUT/quarter-prefix.csv" "$v/quarter-prefix.csv"
```
