# LW predictor cost at the first mixed IR faces

This isolated trial starts at the reference checkpoint at 230.
It uses the same mixed IR equations and adaptive scattering as
the [parent trial](../README.md), with the native LW predictor
and angular preconditioner from the [earlier speed test](../../../through210/native/README.md).
The LW block is corrected after material prediction. Every
candidate must still pass the full Newton solve and LW check.

## Decision

Keep the ordinary coupled solver for this interval. At the
[one matched step](checked/breakdown.csv) the material predictor
used 20 Newton iterations and 176 GMRES iterations. The eight
coupled solves added eight Newton and 105 GMRES iterations.
H₂ transfer requests remained at ten.

| Work at 231 | Ordinary | Predictor |
|---|---:|---:|
| Newton iterations | 20 | 28 |
| GMRES iterations | 187 | 281 |
| IR requests | 308 | 753 |
| Full angular sweeps | 1,081 | 2,626 |

Both steps started cold. The next proposal differs by
2.35 × 10⁻⁶ s, so the timing test rejects a comparison of the
warm sequence. The [operation counts](leg/work.csv) include
IR evaluations during the LW residual and derivative checks.
They do not assign individual sweep times to specific routines.
The [32 joint checks](leg/verification.csv) all resolved on
the first pass. Across the four steps only one of the
[109 local linear solves](checked/counts.csv) resulted from
a second correction. Skipping that correction would not
remove the material prediction or final verification. The
[irradiated test](../../../through210/pulse/README.md) needed
an additional correction. Relaxing its check is a poor trade.

At the identical 231 clock the [largest H₂ fraction change](checked/compare.csv)
is 3.80 × 10⁻¹⁴. The peak absolute LW energy difference is
1.55 × 10⁻⁸ of the original field maximum. Independent
[thin-face checks](checked/flux/band.csv) cover 29 faces at
every endpoint in each branch. None violates the flux bound.
The largest relative flux discrepancy is below 1.58 × 10⁻¹⁵
in either sequence. The recorded [clocks](checked/flux/clocks.csv)
identify each check. The angular replay verifies both the
transport and retained history of the predictor trial.

## Reproduction

Use the [parent environment](../README.md#reproduction).
Set `LW` to a clean project at `436ed0f4` with the same
Manifest.toml. Execute the first Julia command to repeat the
trial, or use the remaining commands on the archived outputs.
The ordinary timing comparison must refuse the clock split at
232. The breakdown compares work only at matching clocks.

```bash
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    -L scripts/ir_mixed_lw.jl scripts/ir_mixed_trial.jl "${inputs[@]}" \
    "$LEG/checkpoint-230" 234 "$OUT/lw234"
n="$p/lw-trial"
b="$OUT/verify-lw234"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$n/leg" 230 234 "$b" --lw-project "$LW"
python3 -B test/check_lw_native.py "$Y/config.toml" "$p/leg" "$n/leg" "$b/compare.csv"
python3 -B test/check_lw_timing.py --breakdown "$p/leg" "$n/leg" "$b/breakdown.csv" "$b/counts.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$n/leg" 230 234 "$b/history.csv"
"${j[@]}" test/check_ir_mixed_lw.jl "${inputs[@]}" "$LW" "$p/leg" "$n/leg" "$b/flux"
diff -r "$n/checked" "$b"
```
