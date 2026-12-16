# When the LW solver changes the next timestep

The two calculations start at reference checkpoint 216. The
[adaptive experiment](trial/steps.csv) uses the native LW predictor
through step 220. It does not supply any state to Run 66.

Step 217 has the same duration and final clock in both calculations.
Across 100 shells the [largest differences](compare.csv) are
6.93 × 10⁻¹⁰ K in temperature and 2.66 × 10⁻¹³ in H₂ fraction.
The time error estimates are 0.548450012569 and 0.548450012549.

The controller in `src/solver/Trbdf2.jl` at `7dafa1ed` also limits the
next timestep using the maximum Newton count across the two stages.
At this error and these iteration counts its limiting factor is 16
divided by that count. The [reference stages](../leg/stages.csv) used
21 iterations each. Summing the material predictor and coupled Newton
iterations for each stage in the [trial](trial/verification.csv)
gives 18 and 19. The separate LW block work is excluded from that
count. The two proposals reproduce the measured timestep ratios exactly.

| Solver | Step 217 duration (s) | Factor | Step 218 duration (s) |
|---|---:|---:|---:|
| Reference | 15,412,162.15 | 16/21 | 11,742,599.73 |
| Trial | 15,412,162.15 | 16/19 | 12,978,662.86 |

This explains the 10.53% increase at 218. It does not establish
that the longer step resolves the evolution equally well. The
[trial fluxes](audit/centres.csv) point inward on the first
interior face throughout. Since the clocks differ from 218 onward,
comparing corresponding step numbers cannot test the reference
sign reversals or establish a speedup. The [timing comparison
through 210](../../through210/native/README.md) has matching clocks.

## Isolated proposal from reference checkpoint 217

Starting again from the reference state gives an [identical duration
and clock](step218/audit/checked.csv) for step 218. Newton work
falls from 40 to 33 iterations and GMRES work from 580 to 174.
The cold replay used one additional H₂ transfer. The largest
[H₂ fraction difference](step218/compare.csv) was 1.32 × 10⁻¹⁴.
The largest LW energy difference was 5.42 × 10⁻⁴ of the peak.

The [reference power](../lw/history.csv) at the first interior face
was −2,859 erg s⁻¹ against a target of +526,311 erg s⁻¹.
The [trial power](step218/audit/centres.csv) and its own target
were both −1,152.12 erg s⁻¹, differing by 9.95 × 10⁻⁷ erg s⁻¹.
All [37 thin faces](step218/audit/band.csv) passed the flux bound.
The angular target depends on the solved field. This establishes
better local consistency in the trial. It does not independently
establish the physical direction of the flux.

The [independent proposal at 219](step219/audit/checked.csv)
starts from reference checkpoint 218. Newton iterations fall from
43 to 32 and GMRES iterations from 536 to 176. The [maximum H₂
fraction difference](step219/audit/matched.csv) is 7.66 × 10⁻¹⁴.
The [trial power](step219/audit/centres.csv) and target at the first
interior face agree to 1.98 × 10⁻⁶ erg s⁻¹ at −783.53 erg s⁻¹.
The reference power was +179,258 erg s⁻¹ against a target of
−40,385,071 erg s⁻¹. All 36 thin trial faces passed the flux bound.

The [step 220 replay](step220/audit/checked.csv) from 219 used
28 Newton and 155 GMRES iterations, compared with 31 and 435.
All [35 thin faces](step220/audit/band.csv) passed the flux bound.
The [largest LW energy change](step220/compare.csv) in shell 3
was 6.26% of the reference peak across shells. The largest H₂
fraction change was 2.40 × 10⁻¹³. The gas agreement cannot validate
either radiation solution. These are cold, independent proposals,
so only the work counts and equal-clock states are compared.

## Reproduction

Use the [parent setup](../README.md#reproduction), the [native
project](../../through210/native/README.md) at `436ed0f4` and a
fresh output folder. Use one thread per numerical library.

```bash
export PYTHONPATH=test:scripts
v="$r/through220"
d="$v/native"
a="$OUT/reference"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$a"
cp "$v/history/"{restart,cost}.csv "$a/"
cp -R "$v"/checkpoint-{216,217,218,219,220} "$a/"
python3 -B test/check_lw_native.py "$Y/config.toml" "$a" "$d/trial" "$OUT/compare.csv"
cmp "$OUT/compare.csv" "$d/compare.csv"
"${j[@]}" test/check_lw_native.jl "${inputs[@]}" "$a" "$LW" "$d/trial" "$OUT/audit" 217 220
diff -r "$d/audit" "$OUT/audit"
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    -L scripts/native_lw_window.jl scripts/cloud_lw_native.jl \
    "${inputs[@]}" "$v" "$OUT/trial" 217 220
cmp "$d/trial/steps.csv" "$OUT/trial/steps.csv"

for k in 218 219 220; do
p="$d/step$k"
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    scripts/cloud_lw_native.jl "${inputs[@]}" "$a" "$OUT/step$k" "$k"
cmp "$p/trial/steps.csv" "$OUT/step$k/steps.csv"
python3 -B test/check_lw_native.py "$Y/config.toml" "$a" "$p/trial" "$OUT/compare$k.csv"
cmp "$p/compare.csv" "$OUT/compare$k.csv"
"${j[@]}" test/check_lw_native.jl "${inputs[@]}" "$a" "$LW" "$p/trial" "$OUT/audit$k" "$k"
diff -r "$p/audit" "$OUT/audit$k"
done
```
