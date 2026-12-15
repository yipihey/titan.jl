# Run 66 reaches the density of the ABN02 red cloud

The [continued trajectory through 96](../through96/README.md)
includes the later stage failures and an expanded binary replay.

Starting from the [verified step 40 checkpoint](../checkpoint-40/sha256),
the experimental cloud reaches 4.099 Myr at step 73. The baseline
solver uses the detailed time-dependent infrared sweep for every
Newton evaluation. The [33 additional steps](leg/steps.csv) took 282
accepted Newton and 949 GMRES iterations. There were no retries through
73. The largest of the two H₂ closure tests in either stage was
6.315 × 10⁻⁷, below the unchanged 10⁻⁶ threshold. Line escape over
these steps was 2.946 × 10⁴⁷ erg. Timing in [step 41](leg/cost.csv)
includes compilation after restarting.

At 73 the central gas has reached 115.40 K and 1.470 × 10⁻¹⁷
g cm⁻³. The [reader](checked.csv) replays 146 angular intervals.
The original 41 frame records and 2,279,600 binary profile bytes
remain identical. The updated replay contains 74 frames and
compresses 4,114,400 profile bytes to 1,068,399. The largest
normalized shell transport defect is 4.83 × 10⁻¹⁶. The [same
adjusted ledger](../README.md#checks-and-cost) gives a sum of
absolute step imbalances of 2.673 × 10⁻⁸ of total H₂ escape.

## A comparison at similar density

Using the same density target as the [Run 60 measurement](../../../../../z19-gravity-time/crossing/README.md),
the [peak and central gas densities](red/bracket.csv) cross
1.85161 × 10⁻¹⁸ g cm⁻³ between 3.7285 and 3.8105 Myr after the
z = 19 blue initial condition. The red ABN02 profile corresponds to
about 9 Myr after that initial condition. No shift to the clock or
change in cloud concentration was applied.

| Innermost measured mass | Red curve | Step 69 |
|---|---:|---:|
| Temperature at 0.01016 M☉ | 252.92 K | 104.33 K |
| H₂ mass fraction at 0.01016 M☉ | 0.001401 | 0.001112 |
| Radial velocity at 0.01000 M☉ | −14.66 m/s | −8.03 m/s |

The [vertex comparison](red/vertices.csv) uses the native gas mass,
radius, temperature, H₂ and speed from [68](checkpoint-68/sha256)
and [69](checkpoint-69/sha256). Interpolate in the plotted coordinates
only within the modeled range. The [median absolute difference](red/summary.csv)
in velocity at 69 is 0.134 km/s over 47 vertices. Molecular mass
fraction includes the primordial hydrogen fraction. The explorer
field xH2 is the fraction of hydrogen nuclei in molecules.

The new transport recovers the earlier large temperature discrepancy.
The central temperatures at both ends of the bracket differ from
Run 60 by less than 2 × 10⁻⁸ K. This makes an early IR arrival error
an unlikely explanation of the gap for these inputs. The step spans
1.676 uniform-sphere free-fall times at the target gas density.
The [earlier refinement](../../../../../z19-gravity-time/crossing/step69/README.md)
examined one step of Run 60. The complete evolution still needs
independent resolution tests. Agreement across these two numerical
treatments cannot establish agreement with the 3D evolution.

## Reproduce

Set r, S, OUT and j as in the [parent experiment](../README.md).
The first block uses only versioned files, including the [packed
explorer](view/snapshot.json) and [Float64 data](cloud.h5).

```bash
set -eo pipefail
d="$r/continuation"
python3 -B test/test_abn02_compare.py
python3 -B test/check_stream_red.py "$d" "$OUT/red"
diff -r "$d/red" "$OUT/red"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$d/cloud.h5" "$OUT/read73"
python3 -B test/check_stream_frames.py "$OUT/read73" "$d/view"
python3 -B bin/titan explore "$d/view"
```

For the evolution and browser export, reproduce the first 40
checkpoints and inputs in the parent experiment. For this archive
the first process and the versioned step 40 file are identical.
Use the exact step 40 file from the first process during a fresh
rerun so the checksum includes the same HDF5 metadata. The reader
checks both clock words and reconstructs every angular transition
through the restart. The collection step just copies files, with
checks on step numbering, checksums and the restart boundary.

```bash
anchor="$OUT/full/checkpoint-40"
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=73 --resume="$anchor" \
    "${inputs[@]}" "$OUT/leg" 128
cmp "$OUT/leg/steps.csv" "$d/leg/steps.csv"
python3 -B scripts/stream_series.py "$OUT/full" "$OUT/leg" "$anchor" 73 "$OUT/through73"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$OUT/through73" "$OUT/frames73" 73
cmp "$OUT/frames73/checked.csv" "$d/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$OUT/through73" "$OUT/series.h5" ray "$pin" 73
h5diff -q "$d/cloud.h5" "$OUT/series.h5"
python3 -B scripts/pack_stream_frames.py "$OUT/through73" "$OUT/frames73" "$OUT/view73"
python3 -B test/check_stream_frames.py "$OUT/through73" "$OUT/view73"
```
