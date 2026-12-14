# Five H₂ lines above unit optical depth

At [step 250](diagnostics.csv) Run 60 is still a cloud. The
protostar flag is zero. Its [central gas](central.csv) has reached
813.49 K and 1.898e10 hydrogen nuclei per cm³. The fraction of H
nuclei in H₂ is 0.2624. This continues the blue-profile calculation.
It is separate from the red initial condition studies.

The [systemic diameter](chords.csv) now has five transitions with
absolute optical depth at least one. The count rose to two at
step 243, three at 248, four at 249 and five at 250. The largest
depth is +2.6422 at 9.66491 µm, line 23, from (v,J) = (0,5) to
(0,3). The upper bound for any ray and frequency is 2.7481, with
six transitions that could reach unity. The bound alone cannot
establish the sixth crossing. The independent reconstruction
matches the peak-normalized depth and spontaneous power spectra
to within 9.34e−16 over these 30 steps. The [earlier angular and
frequency refinements](../thick/README.md) stop at step 220.

At 250 the [neutral three-body binding power](binding.csv)
is 91.64% of H₂ line loss at the centre and 43.27% across the
grid. The signed gas loss integrated over the grid is 2.31158e35
erg/s. These ratios compare two channels only. The last
[step](acoustics.csv) spans 0.150 of the central free-fall
time and 0.117 of the chemical time, so time refinement is still
needed. The interval [cost](cost.csv) was 1,716 s to advance
257.95 years, including five retried steps and 198 H₂ transfers.
The sum of absolute [energy imbalances](lines.csv) is 0.592 ppm
of escaped line energy.

## Reproduce

Use the [pinned solver and inputs](../README.md), single threaded.
OUT is an unused working directory. Keep the reference CSV files
for the independent spectrum check.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/trapping"
dir="$OUT/through250"
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py "$Z" 250 "$dir" --extend
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback,recovery,thick,trapping}/prefix.sha256 | cmp - "$dir/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/line_depths.jl "$TABLES" "$OUT/depth250" "$Z" 0 250
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth250" --chords > "$dir/chords.csv"
for k in solver diagnostics h2_stages conservation radiation_budget radiation_midpoints lines chords
do
  awk -F, 'NR==1 || $1+0>220' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
python3 -B scripts/cloud_cost.py "$dir" 220 250 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 221 250 | cmp - "$p/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 221 250 --zone binding | cmp - "$p/binding.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 221 250 | cmp - "$p/molecular.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 221 250 | cmp - "$p/acoustics.csv"
pin="$dir/prefix.sha256"
depth="$dir/depth-replay.csv"
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth250" --explorer > "$depth"
shasum -a 256 "$depth"
```

The expected replay digest is
`a86b2b49731a6f25841ee0f46385aa85c3482bd3bb55701aa36f54663bef1cce`.
Use this pin and depth in the [mobile replay and packing
commands](../thick/README.md#explorer-replay). Both live Funnel
and packed tests passed at 252 frames with 3,514 H₂ and 2,750 HD
numeric checks. The last frame has no optical depth sample. The
snapshot occupied 3,798,866 bytes including metadata. Its 3,308,159
compressed profile bytes decoded to the same 13,406,400 bytes as
the writer prefix with SHA-256
`68dd13217c9f6b305d11f68f7d968e2cd1d910d33810db22adb19e1f2501eb62`.
