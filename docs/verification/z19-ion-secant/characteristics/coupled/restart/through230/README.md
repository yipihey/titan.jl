# Run 66 through step 230

## A stop at the IR transition

The ten new [accepted steps](leg/steps.csv) advanced 1.87223 years
to 4.35189794 Myr. The centre reached 2,182.39 K and
2.10771 × 10⁻⁸ g cm⁻³. Central H₂ first declined and then rose.
The [density error at 226](../retry226/README.md) required one retry.
The [next proposal](../transition/README.md) reached a regime where
the direct substitution of IR ray power in the energy equation is
invalid. The archive ends at 230. The later experiments use copies
and contribute no state. This is a numerical stop during collapse.

The original job requested 240 steps. Its driver only writes
`parent-stages.csv` on a clean return. To verify the accepted prefix
we replayed step 220 from 219 and 221 from 220 in a separate process.
The two stages of 220 matched the preceding leg. The accepted step,
stage and restart records and all profile datasets of 221 matched
the interrupted output. We added the replayed parent stage records
to a copy of that output. All ten new checkpoints and their recorded
costs come from the interrupted job.

## Central molecular chemistry

Positive rates below produce H₂, in molecules cm⁻³ s⁻¹.
The [HD exchange](hd/cycle.csv) consumes H₂ while producing HD.
The last column includes all chemical channels and excludes transport.

| Step | Hydrogen fraction in H₂ | Neutral three-body pair | HD exchange contribution | Net H₂ rate |
|---|---:|---:|---:|---:|
| 225 | 0.920435 | +5,243,639 | −5,367,030 | −116,857 |
| 226 | 0.920607 | +11,406,992 | −11,226,769 | +189,952 |
| 230 | 0.934722 | +374,870,846 | −369,054,390 | +5,881,798 |

At 230 the exchange consumes 98.45% of the net formation by the
neutral three-body pair. HD itself dissociates through the neutral
association pair at 369,054,135 molecules cm⁻³ s⁻¹. The net HD rate
is only +166 molecules cm⁻³ s⁻¹. The [rounding audit](hd/balance.csv)
changes the neutral H₂ channel by less than one molecule cm⁻³ s⁻¹
at 230. The [fixed-pool calculation](hd/pool.csv) still finds a
current of 3.69 × 10⁸ molecules cm⁻³ s⁻¹.

The underlying [detailed balance problem](../through220/README.md#a-chemical-consistency-problem)
persists. The [thermal comparison](hd/thermal.csv) at 230 gives
2.1464, against 1.2098 from the neutral association pairs and
4.0778 from the exchange rates. The reversal is conditional on
these kinetics. The percentage above describes channel cancellation.
It does not estimate the abundance error. No rate was changed.

The [central line term](chemistry/power.csv) changes from a gas
loss of 18.26 erg g⁻¹ s⁻¹ at 227 to heating of 32.76 erg g⁻¹ s⁻¹
at 230. The whole cloud still has positive H₂ line escape of
1.9014 × 10³⁶ erg s⁻¹ at that endpoint. The neutral three-body
binding estimate omits HD exchange and cannot be interpreted as
total chemical heating. Do not add it to the gas energy equation.

## Radiation and verification

The [central LW weight](lw/coverage.csv) drops below one at 222
and reaches zero at 230. The [thin comparison](lw/history.csv)
therefore has nine missing central values. The replay verifies the
measured optical depth and weight behind each gap. It still
requires complete data for every fully tied face. The 300 new
[thin face measurements](lw/summary.csv) show no violations of
the flux bound. A separate [direct photodissociation audit](../lw-exposure/README.md)
finds negligible chemical sensitivity. Weak chemistry alone gives
no constraint on the accuracy of a diffusive flux.

The [local IR energy check](coherence.csv) measures the signed
difference between scalar and characteristic energy densities
divided by the total characteristic energy density, including
the bath. The table reports the shell with the largest absolute
value, using the first shell in a tie. The first angular interval
ends at the effective BDF history. That comparison uses the
extrapolated scalar state. The second compares the two endpoints.

| Interval | First step above 1% | Peak through 230 | Maximum at 230 |
|---|---:|---:|---:|
| First | 213 | 16.90% at 229 | 16.26% in shell 1 |
| Endpoint | 214 | 2.56% at 222 | 1.59% in shell 37 |

One percent is a reporting level only. At the first interval of
step 230 the central excess of scalar over angular energy was
2.246 × 10²⁶ erg. The inherited difference contributed 7.512 × 10²⁴
erg, and the two-pass scattering defect contributed 2.171 × 10²⁶
erg. The energy row residual contributed −1.336 × 10¹⁶ erg.
This local inconsistency predates the first mixed IR faces.
It is not an estimate of the gas temperature error.

The sum of absolute [adjusted step imbalances](energy/closure.csv)
divided by H₂ line escape is 7.90 × 10⁻⁹ on these ten steps and
7.86 × 10⁻⁷ cumulatively. The [step timers](leg/cost.csv) sum to
441.04 s with peak process RSS 6.81 GB. There were 250 accepted
Newton iterations, 2,975 GMRES iterations, 4,628 IR calls, 101
line transfers and nine reuses. The exploratory runs are excluded.

The desktop and mobile checks covered 231 frames including the
initial state. They checked the missing thin comparisons and the
chemical and radiation exports. One chemical peak shell in this
leg is ambiguous at stored profile precision. The packed profiles
use 3,769,882 bytes. The published replay has no provisional live
log attached while the reference calculation is stopped.
The history selector includes both IR peak discrepancies, their
shell numbers and maximum pair depths, plus the LW depth and
weight at the innermost interior face. The history values are
computed before profile rounding. Use `view=ir-first`, `view=ir-gap`
or `view=lw-weight` with `run=run66` for direct access.

## Reproduction

Follow the [step 220 setup](../through220/README.md#reproduction)
with one thread per numerical library. To rebuild a clean leg,
start from the complete verified `through220` series in the work
area. Set the stop to 230 to write the parent record directly.
Use a fresh verification history with its previous archives.
For the HD benchmark use the same verified supplementary tables.

```bash
export PYTHONPATH=test:scripts
v="$r/through230"
python3 -B test/check_stream_archive.py "$v"
python3 -B test/test_lw_coverage.py
"${j[@]}" scripts/stream_hd_cycle.jl "${inputs[@]}" "$v" "$OUT/hd"
python3 -B test/check_hd_cycle.py "$OUT/hd/cycle.csv" "$v/chemistry/centre.csv" 221 230
python3 -B test/check_h2_rounding.py "$OUT/hd" "$v/chemistry/centre.csv" > "$OUT/hd/balance.csv"
python3 -B scripts/cloud_neutral_pool.py "$OUT/hd/cycle.csv" > "$OUT/hd/pool.csv"
python3 -B scripts/hd_partition.py "$OUT/isotopes.zip" "$OUT/hd/cycle.csv" > "$OUT/hd/thermal.csv"
diff -r "$v/hd" "$OUT/hd"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$WORK/through220" "$WORK/leg230" 220 230
python3 -B test/verify_stream_leg.py "$WORK" 230 --history "$HISTORY" verify \
    "$S" "${inputs[@]}"
python3 -B test/verify_stream_leg.py "$WORK" 230 --history "$HISTORY" browser "$URL"
```
