# Explorer comparison of the chemistry trials

The two [continued trajectories](../schedule/README.md) cover the
same 180,501.997 seconds. Compare by time. Step 335 is their shared
initial checkpoint. The last samples are trial steps 369 and 384.
Both end at the clock of Run 60 step 357. There is no inference
about the original cloud before the diagnostic restart.

| Replay | Frames | Profile bytes | Packed profile bytes | Checkpoint hashes | Input identity | Packed file hashes |
|---|---:|---:|---:|---|---|---|
| Balanced | 35 | 1,862,000 | 434,484 | [CSV](balanced-checkpoints.csv) | [JSON](balanced-inputs.json) | [JSON](balanced-snapshot.json) |
| Half intervals | 50 | 2,660,000 | 584,334 | [CSV](2-checkpoints.csv) | [JSON](2-inputs.json) | [JSON](2-snapshot.json) |

Each frame records 133 Float32 radial fields on the 100-shell
mesh. The original checkpoint stays in native precision. The
packing operation preserves every byte of the exported profiles.
The three new central time histories retain Float64 H⁺, He⁺ and
He²⁺ from the checkpoint. Other sites and older runs can derive
histories from the radial values. Very small fractions may round
to zero there. The log plot leaves zero values blank.

The budgets and work counts start on the first advance. No
unrecorded stage counts are inferred. The first duration measured
on the host includes compilation. Read [the source audit](../sources/README.md)
before interpreting net chemistry in the hot core. The direct rate
and the change in abundance over a full step can differ in sign.

## Reproduction

Use the [same setup and input paths](../sources/README.md), with
`JULIA_NUM_THREADS=1` and a clean S checkout. Keep the original
checkpoints. Export to fresh directories.

```bash
f="$OUT/trial-frames"
"${solver[@]}" scripts/cloud_trial_frames.jl "$TABLES" "$Z" "$pin" "$f" "$n" 335 357 "$a" 369 "$b" 384
pack=(python3 -B scripts/pack_trial_frames.py "$S" "$Z" "$pin" "$n")
"${pack[@]}" "$a" "$f/ion-357-balanced" 357 'Helium correction · balanced intervals' "$OUT/packed-a"
"${pack[@]}" "$b" "$f/ion-357-2" 357 'Helium correction · half intervals' "$OUT/packed-b"
python3 -B bin/titan explore "$OUT/packed-a" "$OUT/packed-b"
```

The packer checks the source commit, checkpoint digests,
configuration, clocks, mesh size, energy arithmetic and all six
radial species arrays. The exporter uses the solver's H₂ population
replay checks. Repeating the calculation changes timings and can
change file metadata. Use the original hashes for the original files.

Set `url` to the printed loopback URL including the trailing slash.
In a second terminal with Playwright and Chromium available, run

```bash
node test/explorer_trial.cjs "${url}?run=run2&compare=run1&view=helium" "$b"
node test/explorer_trial.cjs "${url}?run=run1&view=helium" "$a"
```

The shared link selects the central He⁺ fraction. Negative seconds
count back from the common endpoint. At intermediate times profile
overlays can be offset by the nearest available saved frame. Check
the displayed time difference before comparing individual shells.
