# A predominantly molecular centre in Run 60

The central fraction of H nuclei in H₂ passed one half between
[steps 257 and 258](central.csv), from 4,351,553.69 to 4,351,582.73
years after the blue output. This is a 29.05 yr bracket. At step
258 the connected region contains 49 shells out to 5.078e14 cm,
with 0.03727 solar masses of gas. The [protostar flag](diagnostics.csv)
is still zero. Neither this chemical threshold nor the hydrostatic
mass estimate identifies a stellar surface.

## What changed inside the same radius?

Use the outer face of shell 49 for both runs. This is the first
resolved core edge in [Run 57](../../z19-density/molecular/README.md).
Run 60 has the same radius there. The samples below straddle each
run's own crossing. The epochs and step durations differ.

| Run and step | Central fraction | H-weighted fraction inside face 49 | Gas (M☉) | H₂ (M☉) |
|---|---:|---:|---:|---:|
| [57, 162](comparison57.csv) | 0.49360 | 0.47265 | 0.03070 | 0.01088 |
| 57, 163 | 0.53984 | 0.51627 | 0.03710 | 0.01436 |
| [60, 257](molecular.csv) | 0.49523 | 0.47465 | 0.03095 | 0.01102 |
| 60, 258 | 0.54067 | 0.51750 | 0.03727 | 0.01447 |
| [60, 259](growth.csv) | 0.59087 | 0.56453 | 0.04596 | 0.01946 |

The moving threshold selects zero shells at 257 and 49 one step
later. The gas mass inside the fixed radius grew by only 0.00632 M☉.
Compute this inventory from density times spherical volume. At 258
it agrees with the enclosed face mass to the precision recorded.
The origin is at exactly zero radius. The formal interior mass
residual is −9.75e−299 g at this step. The H₂ inventory uses twice
the molecule count times Titan's hydrogen mass. The mean fraction
weights each shell by its number of hydrogen nuclei. Both chemistry
and transport can change a fixed-volume inventory. Endpoint rates
alone cannot separate the cumulative contributions.

At the next accepted step the selected outer face moves from 49
to 51. The new radius is 8.513e14 cm. The mass inside the moving
boundary increases by a factor of 5.08 to 0.18941 M☉. Over the
same step the mass inside face 49 increases by a factor of 1.23.
This difference is a direct consequence of the moving selection.
The [next checkpoint](next.sha256) is included for the inventory
comparison only. The energy and line audits below end at 258.

## Gas and radiation

At 258 the centre is at 948.20 K. Neutral three-body binding power
is 93.59% of [central H₂ cooling](binding.csv) and 64.89% of the
volume-integrated loss. Inside face 49 the respective powers are
6.166e33 and 6.599e33 erg/s. The binding energy is already present
in the EOS. The fixed-sphere rates use the signed explorer sources,
including heating, checked against the gas state at each radius.

The [systemic diameter](chords.csv) passes from 5 transitions above
unit depth at 250 to [19 at 258](lines258.csv). The independent
reconstruction gives 10.9762 for line 23 at 9.66491 µm. The upper
bound for any ray and frequency is 11.7172. At this time the bound
excludes all 212 remaining transitions from crossing unity individually.
The optical depths alone do not measure cooling accuracy.

We repeated the [fixed-gas transfer test](../thick/README.md)
on both sides of the crossing. Each [grid](refinement.csv) starts
with the same saved gas and continuum for the given step. The
base uses 100 rays and 63 frequency bins, the finest uses 400 and
243. With 100 rays, increasing from 63 to 123 bins changes the
shell loss profile by less than 7e−13 in the summed absolute
norm divided by the base norm. Changes with angle are larger.

| Step | Profile change, 200 rays and 63 bins | Finest vs base | Escape change | Loss change inside face 49 |
|---|---:|---:|---:|---:|
| 257 | 0.1119% | 0.1479% | −0.1447% | −0.0719% |
| 258 | 0.1280% | 0.1697% | −0.1652% | −0.0878% |

For the last column, sum signed [shell losses](profile.csv) up
to and including zone 49 on each grid and divide the difference
by the base sum. With 200 rays and 123 bins the remaining profile
difference relative to the finest norm is 0.0361% and 0.0417%
respectively. At 258 the shell with the largest net loss is 55,
outside the selected molecular core. The measured sensitivity
has grown since step 220. This checks the transfer at fixed gas
states and does not bound accumulated error along an evolution.

The last step spans 0.166 of the [central free-fall time](acoustics.csv)
and 0.0876 of the local H₂ production time. Across steps 251–258,
[1,047 wall seconds](cost.csv) advanced 261.43 yr with one retry and
123 line transfers. The summed absolute [energy imbalance](lines.csv)
was 0.0757 ppm of escaping H₂ energy.

## Reproduce

Use the [Run 60 environment](../README.md), fresh OUT, and the
verified Run 57 directory RUN. Use one thread for each library.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/molecular"
dir="$OUT/through258"
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py "$Z" 258 "$dir" --extend
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback,recovery,thick,trapping,molecular}/prefix.sha256 | cmp - "$dir/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/line_depths.jl "$TABLES" "$OUT/depth258" "$Z" 0 258
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth258" --chords > "$dir/chords.csv"
awk -F, 'NR==1 || ($1==258 && ($9>=1 || $9<=-1))' "$OUT/depth258/lines.csv" | cmp - "$p/lines258.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/line_refinement.jl "$TABLES" "$Z" "$dir/prefix.sha256" "$OUT/refinement" 257 258
cmp "$OUT/refinement/refinement.csv" "$p/refinement.csv"
cmp "$OUT/refinement/profile.csv" "$p/profile.csv"
for k in solver diagnostics h2_stages conservation radiation_budget radiation_midpoints lines chords
do
  awk -F, 'NR==1 || $1+0>250' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
python3 -B scripts/cloud_cost.py "$dir" 250 258 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 251 258 | cmp - "$p/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 251 258 --zone binding | cmp - "$p/binding.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 251 258 | cmp - "$p/acoustics.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 251 258 --fixed-shell 49 | cmp - "$p/molecular.csv"
next_pin="$PWD/$p/next.sha256"
(cd "$Z" && shasum -a 256 -c "$next_pin")
python3 -B scripts/cloud_molecular_core.py "$Z" 259 259 --fixed-shell 49 | cmp - "$p/growth.csv"
base="$PWD/docs/verification/z19-density/molecular"
(cd "$RUN" && shasum -a 256 -c "$base/prefix.sha256")
python3 -B scripts/cloud_molecular_core.py "$RUN" 161 164 --fixed-shell 49 | cmp - "$p/comparison57.csv"
python3 -B test/test_cloud_molecular_core.py
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth258" --explorer > "$dir/depth-replay.csv"
node test/explorer_molecular.cjs "${URL}?run=run60" "$p/molecular.csv"
```

The [mobile setup](../thick/README.md#explorer-replay) uses the
through-258 prefix and replay with SHA-256
`0e40e4bb7078eeffb2c809f13dbfc7dc6051d86f234707f55506e75531e15247`.
The public molecular view matched the zone counts, rounded masses,
radii and clocks for all eight added samples at 259 frames.
The live check at 260 frames also compared 3,626 H₂ and 2,750 HD
values with the verified replay tables, including the gap after
the depth audit and the exported history.
