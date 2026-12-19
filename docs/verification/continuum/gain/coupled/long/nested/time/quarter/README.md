# Second time refinement at 523,364.75 years

All three 100-shell runs reached 16516135376983.941 s. The second
halving reduced the change in central temperature from 1.813 K to
0.709 K. The [two tighter solutions](half-fields.csv) still differ by
0.842% in density at shell 78 and 572 cm s⁻¹ in velocity at its outer
face. The [largest temperature change](fields.csv) relative to the
original run occurs at the centre.

| Quantity | 0.005 | 0.0025 | 0.00125 |
|---|---:|---:|---:|
| Accepted steps | 93 | 128 | 173 |
| GMRES iterations | 4,636 | 6,301 | 8,563 |
| Newton / error rejections | 5 / 6 | 8 / 8 | 5 / 10 |
| Central temperature (K) | 112.090 | 110.276 | 109.568 |
| Central density (g cm⁻³) | 2.36349e−21 | 2.39862e−21 | 2.39935e−21 |
| Peak density shell in exported profiles | 81 | 80 | 82 |
| Escaped H₂ energy (erg) | 9.309908e45 | 9.309873e45 | 9.309888e45 |
| Recomputed imbalance / escaped energy | 5.439e−7 | 2.442e−7 | 1.313e−7 |
| Pressure / absolute gravity moment, inner 80 | −3.2522 | −3.2581 | −3.2221 |
| Pressure / absolute gravity moment, inner 85 | +0.8780 | +0.8812 | +0.8831 |

The [energy integral](intervals.csv) changed by −3.67 ppm then
+1.58 ppm relative to each preceding run. The central density
changed by +1.49% then +0.0303%. The small second change at the
centre does not describe the entire density profile. The small
signed imbalance can also conceal cancellation between
[steps](increments.csv).

For the inner 80 shells the [last sampled reversal](fixed.csv) lies
between 459,416 and 465,192 yr. This overlaps both [earlier
brackets](../README.md). At the outer face of shell 74, the
[pressure acceleration](forces.csv) went from −1.701e−9 through
−4.037e−10 to −6.917e−10 cm s⁻² as the tolerance decreased. Net
acceleration stayed inward, ending at −3.417e−9 cm s⁻². The local
pressure response is nonmonotonic. Adaptive timesteps, the final
shortened step and the fixed spatial mesh preclude an inference
of convergence order from these data.

The [solver records](solver.csv) include pauses in steps 136 and 164.
The 2,774 s after the first call include this idle time. Omitting
those two steps as well gives 1,988 s for the remaining 170 calls.
Use the iteration counts for cost comparisons. Step 165 alone used
1,722 iterations. Peak process RSS was 6.13 GB including compilation.

## Reproduction

Use solver 601792e with the [original and half-tolerance runs](../../../README.md)
and the [quarter-tolerance command](../README.md). Use analysis
a953cf1 with Python 3.11+, h5dump and a fresh OUT directory.
The [digests](checksums.sha256) cover the configuration, provenance,
manifest, boundary and checkpoints 0–173.

```sh
BASE="$D/z19-spectral-100"
HALF="$D/z19-spectral-r93-t0025"
Q="$D/z19-spectral-r93-t00125"
julia --project=. scripts/compare_clouds.jl --reference-step=93 --refine-time "$OUT" "$BASE" "$Q"
python3 -B scripts/compare_cloud_forces.py "$BASE" 93 "$Q" 173 > "$OUT/forces.csv"
python3 -B scripts/force_window.py "$Q" 1 173 --shells 80 85 88 > "$OUT/fixed.csv"
python3 -B scripts/cloud_centre.py "$Q" 1 173 > "$OUT/centre.csv"
python3 -B scripts/compare_cloud_states.py --refine-time "$BASE/ck/ck_000000093.h5" "$Q/ck/ck_000000173.h5" > "$OUT/fields.csv"
python3 -B scripts/compare_cloud_states.py --refine-time "$HALF/ck/ck_000000128.h5" "$Q/ck/ck_000000173.h5" > "$OUT/half-fields.csv"
cp "$Q/solver.csv" "$OUT/"
(cd "$Q" && shasum -a 256 Manifest.toml config.toml boundary.toml provenance.json ck/ck_*.h5) > "$OUT/checksums.sha256"
```
