# Adaptive LW predictor over 309.37 years of collapse

This trial starts at the [Run 66 checkpoint at 160](../../through160/checkpoint-160/sha256)
and ends at the exact clock of [170](../checkpoint-170/sha256).
Its step numbering diverges immediately. Keep these checkpoints
separate from the continuous run.

## Cost and time grid

The [trial](leg/steps.csv) took five unconstrained proposals. The
last two durations split the remaining time because a single
Float64 increment could not hit the [target clock](audit/timing.csv)
exactly. Both clock words match. The [reference](../leg/steps.csv)
took ten steps with three Newton retries. Each process used one
Julia thread and one BLAS thread on a shared machine.

| Measurement | Run 66 | Partitioned LW |
|---|---:|---:|
| Accepted steps | 10 | 7 |
| Newton retries | 3 | 0 |
| Newton iterations in accepted attempts | 600 | 206 |
| GMRES iterations over all attempts | 26,660 | 2,550 |
| IR calls | 32,414 | 5,911 |
| H₂ transfers | 119 | 71 |
| Sum of step timers (s) | 2,468.55 | 946.93 |
| Compilation within timers (s) | 0.20 | 414.20 |
| Peak process RSS (GB) | 6.71 | 7.01 |

The [trial timers](leg/cost.csv) include cold compilation in the first
step. The [reference timers](../leg/cost.csv) follow a cold restart and
reproduction of the preceding step outside this interval. The measured
ratio is 2.61. Subtracting compiler time suggests a ratio of 4.63.
That subtraction is an estimate. Neither includes startup, checkpoint
output or offline verification. The saving combines fewer steps and
retries, a different prediction method and less work per solve. See
the [equal-duration trial](../partition/README.md) for a comparison
that isolates holding LW inside the predictor.

The [work per step](work.csv) separates 419 predictor GMRES
iterations from 2,131 for the full joint checks. Those checks
account for 83.6% of the remaining GMRES work. This percentage
does not measure wall time. The separate radiation solves made
seven initial and 41 subsequent updates outside GMRES.

## Accuracy

[Equal-clock profiles](audit/matched.csv) differ by at most 0.04486 K,
0.000148 in the fraction of hydrogen nuclei in H₂, and 0.0284% in
density. The maximum LW energy density difference is 0.570% of
the reference peak. Integrated H₂ escape increases by 0.01223%.
The sum of absolute step energy defects after correcting the IR
boundary flux, divided by integrated H₂ escape, is
[4.28 × 10⁻⁹ versus 3.28 × 10⁻⁹](audit/checked.csv).
This measures internal balance. It cannot rule out a biased solution.

At each stage only the inner material predictor holds LW energy and
flux fixed. The solver updates the band with current material and
checks the full Newton system at the original tolerance. All
[63 checks](leg/incoming.csv) passed on the first evaluation.
The largest scaled residual or update was 2.01 × 10⁻⁸ against
10⁻⁶. At the seven endpoints all [465 tested thin faces](audit/band.csv)
satisfied the necessary flux bound. The first face at the last
endpoint carried 2.884771 erg s⁻¹ against 2.884770 required by
the angular solution. Run 66 gives 2.88 against 13.30 at this
clock. A small luminosity alone cannot establish angular accuracy.

## What the temporary LW error means for H₂

The [held-field audit](held.csv) reconstructs the energy actually
held in the predictor. For the second stage this is the result of
the initial restricted solve. The subsequent correction starts
again from the midpoint. Using that midpoint as the held value
would measure a different error.

The largest change between held and corrected LW energy was 9.63%
of the corrected peak. Applying the [unshielded rate coefficient](../../through160/retry/weak/README.md)
to the largest absolute change in any shell gives at most
5.80 × 10⁻¹⁰ in direct loss exposure over one full step at frozen
conditions. The largest corresponding exposure from the whole
corrected field was 6.51 × 10⁻⁹. Multiple predictors within one
step must never be added as physical time. Neither estimate
bounds indirect effects on other reactions, heating or pressure.

A separate rate test uses 800 K gas, 3 × 10⁻¹⁴ g cm⁻³, H₂ nuclei
fraction 0.2 and a nominal 10⁹ s interval. It checks the actual
network's change in the LW term for three shielding columns and
unshielded exposures from 10⁻⁹ to unity. It exercises the direct
reaction when the field brightens. Coupled transport during the
appearance of an intense source still requires a dedicated test.
No weak-field switch or looser final tolerance was used.

## Restart

A fresh single-thread process read [trial checkpoint 164](leg/checkpoint-164/sha256)
and reproduced [all three remaining steps](audit/restart/checked.csv).
The comparison requires identical step rows, native material states,
radiation source slabs, angular digests, configurations and both
saved stage datasets. Cache counts, memory and timings can vary.
The first trial step also reproduced the standalone step 161 from
the original reference checkpoint.

## Reproduction

Follow the [parent setup](../README.md#reproduction) through the
unpack and history copy. In a fresh output directory add the native
checkpoints below. The two runs share only checkpoint 160 and the
target clock. The trial records a digest of the whole reference
step table. The standalone [161 trial](../../through160/retry/weak/partition.md)
is the independent first-step control.

```bash
d="$v/interval"
series="$OUT/read170"
cp -R "$prior/checkpoint-160" "$v"/checkpoint-{161..170} "$series/"
full="$prior/retry/weak/partition161"
export PYTHONPATH=test:scripts
python3 -B test/check_lw_endpoint.py - "$d/leg" "$OUT/updates.csv"
python3 -B test/check_lw_endpoint.py - "$d/replay" "$OUT/restart-updates.csv"
python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held.csv" "$d/leg"
python3 -B test/check_lw_partition.py --work "$d/leg" "$OUT/work.csv"
cmp "$d/work.csv" "$OUT/work.csv"
for name in updates restart-updates held; do cmp "$d/$name.csv" "$OUT/$name.csv"; done
"${j[@]}" test/check_lw_endpoint_series.jl --partition "${inputs[@]}" \
    "$series" "$OUT/interval-check" 161 170 "$full" "$d/leg" "$d/replay"
diff -r "$d/audit" "$OUT/interval-check"
"${j[@]}" test/test_lw_exposure.jl
```

To repeat both solves, run these commands in order. Repeat the
checks above using the new directories. Solver step records should
reproduce, while timing, memory use and file metadata may vary.

```bash
"${j[@]}" -L scripts/partition_interval.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$series" "$OUT/interval" 161 170 "$series/steps.csv" reference
"${j[@]}" -L scripts/partition_interval.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$OUT/interval" "$OUT/interval-replay" 165 170 "$series/steps.csv" restart
cmp "$d/leg/steps.csv" "$OUT/interval/steps.csv"
cmp "$d/replay/steps.csv" "$OUT/interval-replay/steps.csv"
```
