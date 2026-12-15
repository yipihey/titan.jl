# Run 66 through step 140

This is the original thin infrared experiment continued from
[130](../through130/README.md), with the same solver and physics.
It is still a collapsing cloud. The prescribed comparison clocks
through 23 and the discrepancy with the ABN02 red profiles still
apply. The output limit has no physical significance.

## Collapse

At 4.350794 Myr the [central gas](checked.csv) is at 701.83 K and
1.23268 × 10⁻¹⁴ g cm⁻³. The fraction of hydrogen nuclei bound in
H₂ has risen from 0.06532 at 130 to 0.08890. The ten steps advance
265.36 yr. The last step spans 38.80 yr or 0.0647 times the central
gas free-fall reference of 599.55 yr. Over the leg, the change in
log density per reference time rises from 0.762 to 0.807. These
are [fixed-volume measurements](../through130/README.md), using
the density at the end of each step. The reference neglects halo
gravity and pressure support.

## Is the radiation solution accurate?

The frame test reconstructed 84,000 infrared profile values and
560 history entries. The largest normalized shell defect was
7.19 × 10⁻¹⁶. The sum of absolute adjusted step energy imbalances
divided by H₂ escape was 7.98 × 10⁻⁷ through 140. These checks do
not establish local accuracy of the Lyman–Werner (LW) band.

All 698 additional [thin faces](lw/summary.csv) passed the necessary
flux bound. The prior 20 failures among 12,363 samples persist.
A separate check of the [first shell's outer face](lw/history.csv)
found **four more sign disagreements**, at 131, 132, 138 and 139,
bringing the total to 24. At 139 the measured luminosity is +0.589
erg s⁻¹ while the angular solution requires −23.61 erg s⁻¹. Both
are small absolute powers. The mismatch persists even at 140,
where the signs agree but the values are +0.621 and +7.574 erg s⁻¹.
A relative defect normalized to the available energy can be small
when the required flux is near zero. The signed powers matter.
Use `?run=run66&view=lw-centre&step=139` in the explorer.
The separate [radiation experiments](../through130/lw/solver/moments/README.md)
never supply states to this history.

## Timestep and work

[Step 133](history/restart.csv) is the first counterexample to the
[earlier recovery pattern](../through130/recovery.csv). The original
controller held the accepted duration after a Newton retry.
Step 134 then retried again. Of 14 recoveries with a following
step, 13 succeeded at the held duration. Reducing the proposal by
10% as in the recovery clause of `5c940226` would yield 7.87219 × 10⁸ s
after 133. That value remains untested here. The [screen](recovery.csv)
cannot predict convergence at a different duration.

The [three steps 133–135](leg/steps.csv) span the initial proposal
at 133, 1.749375693 × 10⁹ s. Together they required 9,263 GMRES
iterations including retries, 144 Newton iterations on accepted
attempts, 22 H₂ transfers excluding hits and 11,541 IR calls.
Their time error estimates on accepted attempts were all below
0.011. The two stage retries account for both new rejections.
There were no new time-error rejections.

### Where the iterations went

The [exact single-step replays](newton/verified.csv) reproduce
the material states, profile datasets, angular digests and step
rows. Their [stage records](newton/stages.csv) explain the difference
between total linear iterations and the retained H₂ stages in the
explorer's `?run=run66&view=steps` view.

| Step | Failed stage | GMRES in failed attempt | GMRES in accepted attempt | Total |
|---:|---|---:|---:|---:|
| 133 | BDF | 2,652 | 1,940 | 4,592 |
| 134 | TR | 1,991 | 1,224 | 3,215 |

In the failed attempt at 133 the first stage passed, costing 969
linear iterations. In each failed stage, the second gas solve after
an H₂ field refresh exhausted all 25 iterations. All 50 linear calls
in each of these two failed solves met their own targets. All 300
line search trials per solve missed descent. The largest discrepancy
from the predicted reduction was always in a constrained LW energy
row, in shell 5 for 288 trials at 133 and shell 1 for all 300 at 134.
The free rows alone would have met descent in 274 and 250 trials.
The constrained rows are part of the physical system and remain
in the acceptance test.

The [Cauchy test](stall.csv) explains why small corrections and a
small peak residual did not suffice. All 25 fallback steps in each
failed solve decreased the Euclidean merit. The net decreases were
only 0.86% and 0.79%. The final merits were 6.44 × 10⁻⁶ and
2.19 × 10⁻⁶. Neither cleared the existing fallback gate of twice
the configured tolerance (2 × 10⁻⁶), so a final max-row test
could not establish convergence. The earlier [step 127 failure](../through130/growth/README.md)
has the same signature. Requiring strictly decreasing merit alone
would retain these fallback steps.

The [BDF starting estimate experiment](endpoint/README.md) covers
the same elapsed time as 133–135 in a single step. It reduces
linear work but the peak LW energy changes by 20%.

The [ten step timers](history/cost.csv) sum to 2,096 s, including
392 s of reported compilation. Total allocated memory was 68.6 GB,
peak process RSS 7.06 GB. This is a single-threaded Julia experiment
under concurrent load. The [restart checks](bundles.csv) recovered
the source histories and angular digests at 131 and 140. The final
[restart bundle](checkpoint-140/sha256) contains 94 source intervals.
The [analysis archive](cloud.h5) and [141-frame explorer](view/snapshot.json)
serve different purposes. The compressed profiles occupy 2,295,552
bytes from 8,065,200 raw bytes.

## Reproduction

Use the [previous setup](../through130/README.md#reproduction)
through the creation of `$OUT/through130` and the earlier stage traces.
Keep one thread in Julia and BLAS. Use a new output path. To check
the stored data without advancing the cloud, use the first block.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
a="$r/through140"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$a/cloud.h5" "$OUT/read140"
cp "$a/history/"*.csv "$OUT/read140/"
python3 -B test/check_stream_frames.py "$OUT/read140" "$a/view" "$a/lw" "$OUT/summary140.csv"
cmp "$OUT/summary140.csv" "$a/lw/summary.csv"
PYTHONPATH=test:scripts python3 -B test/check_stream_continuation.py \
    "$OUT/read140" "$a/checked.csv" "$a/lw/faces.csv.gz" "$OUT/cont140"
cmp "$OUT/cont140/history.csv" "$a/lw/history.csv"
cmp "$OUT/cont140/recovery.csv" "$a/recovery.csv"
```

For a fresh calculation, read the original parent bundle and keep
the continuation separate. The analysis archive alone cannot restart
the streaming field.

```bash
anchor="$OUT/through130/checkpoint-130"
leg="$OUT/leg140"
series="$OUT/through140"
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=140 --resume="$anchor" \
    "${inputs[@]}" "$leg" 128
cmp "$a/leg/steps.csv" "$leg/steps.csv"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles140.csv" \
    "$leg/checkpoint-131" "$leg/checkpoint-140"
cmp "$a/bundles.csv" "$OUT/bundles140.csv"
python3 -B scripts/stream_series.py "$OUT/through130" "$leg" "$anchor" 140 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames140" 140
cmp "$a/checked.csv" "$OUT/frames140/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series140.h5" ray "$pin" 140
h5diff -q "$a/cloud.h5" "$OUT/series140.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw140"
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$series" "$OUT/newton133" 133 134
python3 -B test/check_stream_newton.py "$series" "$OUT/newton133" "$OUT/newton133/stages.csv"
cmp "$a/newton/stages.csv" "$OUT/newton133/stages.csv"
python3 -B test/check_stream_stall.py "$Y/config.toml" "$OUT/stall.csv" "$OUT/late" "$OUT/newton133"
cmp "$a/stall.csv" "$OUT/stall.csv"
python3 -B scripts/pack_stream_frames.py --lw="$OUT/lw140" "$series" "$OUT/frames140" \
    "$OUT/view140" "$z" "$OUT/pair120" "$OUT/newton114" "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view140" "$OUT/lw140" "$OUT/lw140.csv"
cmp "$a/lw/summary.csv" "$OUT/lw140.csv"
```

## Continuing with stage counts

For a new leg use the [observing driver](../../../../../../../scripts/cloud_stream_observe.jl)
with the same pinned inputs. It replays the final parent step from
its predecessor in a temporary directory. It requires the same step
row, material state, profile datasets, angular digest and stored
angular source history before it will read the original parent
checkpoint for continuation. The temporary replay cannot become
the new parent. Solver scratch and the line cache start fresh.

```bash
"${j[@]}" scripts/cloud_stream_observe.jl "${inputs[@]}" "$series" "$OUT/leg150" 140 150
```

The recorder reads the two accepted H₂ stage reports already
returned by the integrator. Its hash belongs to the measurement
rows. It has no role in the physical checkpoint contract. Each
row includes both clock words and the digest of the accepted
angular state. The difference between total GMRES and the two
retained stages includes discarded endpoints and failed attempts.
The Newton difference uses the accepted attempt only.

After validating the new leg, supply
`--recorded="$OUT/leg150/stages.csv"` after the LW option when
packing the extended series. The additional `parent-stages.csv`
covers only the exact replay of 140. It can be given separately
with the same option if no other trace covers that step. Never use
an overlapping replay to fill in missing measurements.
