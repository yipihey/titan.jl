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
```
