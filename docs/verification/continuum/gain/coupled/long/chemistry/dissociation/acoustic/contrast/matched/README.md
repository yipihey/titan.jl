# Where the two collapse calculations differ at 4.336636 Myr

The [pilot and diffusion trial](../../../../../README.md#diffusion-comparison)
both reached 136853835481474.06 s. They started independently at z = 19
with the same initial state, boundary, line tables, solver 601792e,
100-shell Eulerian grid and time tolerance 0.005. The trial uses the
v1 value of the turbulent diffusion coefficient α_t. The pilot took 330
steps to this time. The trial took 261, with its last step shortened
to land at the requested time. Neither calculation has a protostar here.

| Quantity | Pilot, α_t = 1 | Trial, α_t = 0.01 |
|---|---:|---:|
| Central temperature (K) | 3,959.42 | 719.15 |
| Central density (g cm⁻³) | 1.587e−15 | 6.584e−15 |
| Fraction of central H nuclei in H₂ | 1.734e−6 | 0.03331 |
| Shell of maximum density | 40 | 1 |
| Mass of first shell (solar masses) | 3.039e−20 | 1.261e−19 |
| First shell convective heating (erg g⁻¹ s⁻¹) | 203,813 | 0.0007343 |
| First shell net H₂ gas loss (erg g⁻¹ s⁻¹) | 0.09473 | 3.319 |
| First face material velocity (cm s⁻¹) | +213.59 | −0.02317 |
| First face pressure acceleration (cm s⁻²) | +1.380e−3 | +3.691e−12 |
| First face gravity (cm s⁻²) | −9.260e−13 | −3.842e−12 |
| Mass-weighted temperature through shell 40 (K) | 730.68 | 719.33 |
| H₂ luminosity (erg s⁻¹) | 9.991e34 | 8.656e34 |
| Total escaped H₂ energy (erg) | 2.95673e47 | 2.95010e47 |

## Gravity, pressure and heat

The pilot centre is hot and depleted of H₂. Its first interior face
has a large outward [pressure acceleration](forces.csv) relative to
gravity. By shell 40 the [whole-sphere pressure moment](regions.csv)
divided by the magnitude of the gravity moment is 0.938 in the pilot
and 0.941 in the trial. Including advection and all other terms gives
−0.361 and −0.333 respectively. Both are dynamical. See the
[boundary weighting](../../../../../nested/regions/README.md#whole-shells-and-the-boundary-term).
Outward is positive. Shell numbers start at one.

The [integrated powers](powers.csv) explain how the large central
heating rate can coexist with a modest difference in bulk temperature.
Only 1.23e19 erg/s enters the pilot's tiny first shell by convection.
The [profile differences](differences.csv) normalized by the trial
give 0.0119% in mass-weighted absolute temperature, 0.0475% in
volume-weighted absolute density and 15.55% in volume-weighted
absolute H₂ gas loss. Local maxima appear in [states.csv](states.csv).

## Origin of the line luminosity difference

Sum `delta_erg_s` in the [radial table](lines.csv) over the indicated
shells. Each value is trial minus pilot for that shell's change in
outward H₂ line luminosity. Negative values reduce the surface flux.

| Shells | Difference (erg s⁻¹) |
|---|---:|
| 1–40 | −2.210e27 |
| 41–60 | −2.910e33 |
| 61–80 | −1.044e34 |
| 81–100 | +2.054e28 |

The trial luminosity is 13.36% lower. Shells 61–80 account for 78.2%
of this deficit. The largest change is −1.971e33 erg/s in shell 63,
with outer radius 8.122e15 cm. There the gas temperatures are 798.4
and 784.1 K, densities are 3.306e−15 and 2.928e−15 g cm⁻³, and the
H₂ fractions are 0.01114 and 0.01034. The net neutral channel,
including reverse dissociation, supplies 2.180e−4 and 1.547e−4
molecules cm⁻³ s⁻¹. The H⁻ channel supplies 3.020e−6 and 2.268e−6
in the same units. Joint changes in these quantities do not isolate
the cause of the luminosity difference.

The radial table uses `trial_` for the second run. `line_erg_s` is the
saved divergence times shell volume. The cumulative sum agrees with
the independently stored face luminosity `outer_erg_s` to at most
6.67e−8 of the accumulated absolute power, including the surface.
The check allows one Float32 rounding per profile plus Float64
accumulation. `gas_loss_erg_s` is the gas loss after continuum return.
`neutral`, `hm` and `net` are signed molecular rates per cm³ per second.
`dt_over_chem` is the accepted duration times the absolute net rate
divided by the local molecular number density. It is blank at zero
abundance. The two durations are 62,569 s and 1.276e9 s. The largest
ratios are 2.48 in pilot shell 1 and 0.0466 in trial shell 44. A
local endpoint rate cannot establish the error over a step.

The [interval reduction](intervals.csv) gives only 0.224% less
escaped line energy in the trial. The independent ledger residuals
are 6.24e−5 and 8.65e−5 of escaped energy. The advected background
term alone is −2.23e52 erg in both calculations. Check the
[per-step residuals](increments.csv) when assessing cancellation.
Elapsed runtime includes pauses. The coarse mesh and unequal adaptive
histories require separate grid and timestep checks before inferring
a physical diffusion coefficient.

## Reproduce the comparison

Use the managed [pilot and trial](../../../../../README.md#diffusion-comparison)
as RUN and TRIAL, this directory as HERE, an instantiated checkout of
601792e as SOLVER and a fresh OUT. Retain the original run basenames
`z19-spectral-100` and `z19-spectral-alpha001` for byte comparisons.
Run from the analysis checkout with Julia 1.12.6, Python 3.12 and
h5dump. Use one Julia and BLAS thread per process. The archived
[configuration](config.toml), [checkpoint digest](latest.toml) and
[target status](status.toml) were captured before continuation.

```sh
set -e
python3 -B scripts/cloud_prefix.py "$RUN" 377 "$HERE/../../../../.."
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 273 "$HERE/../alpha273"
julia --project="$SOLVER" --startup-file=no scripts/compare_clouds.jl \
  --at-time=136853835481474.06 --vary-diffusion "$OUT" "$RUN" "$TRIAL"
python3 -B scripts/compare_cloud_states.py --vary-diffusion \
  "$RUN/ck/ck_000000330.h5" "$TRIAL/ck/ck_000000261.h5" > "$OUT/states.csv"
python3 -B scripts/compare_cloud_forces.py --vary-diffusion \
  "$RUN" 330 "$TRIAL" 261 > "$OUT/forces.csv"
for kind in regions powers
do
  python3 -B scripts/compare_cloud_forces.py --vary-diffusion "--$kind" \
    "$RUN" 330 "$TRIAL" 261 > "$OUT/$kind.csv"
done
python3 -B scripts/compare_line_profiles.py --vary-diffusion \
  "$RUN" 330 "$TRIAL" 261 > "$OUT/lines.csv"
for kind in increments intervals differences states forces regions powers lines
do
  cmp "$HERE/$kind.csv" "$OUT/$kind.csv"
done
```

These checks reproduce the archived data from the original histories.
Independent runs can differ in elapsed computer time and file digests.

## Checkpoint continuation

After recording the target in an external directory, continue the
trial from the same clean solver 601792e and unchanged line tables.
Run the following once on the target run before verifying the extended history through step 389.

```sh
bin/titan resume "$TRIAL" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 128 --wall 10800
```

The [first accepted step after restart](status262.toml) advanced the
clock by 1.531086919e9 s with coupled line transfer, 18 Newton iterations,
351 GMRES iterations and no rejected steps. The centre was 721.05 K at
6.935e−15 g cm⁻³. The time exceeded the pilot's numerical stop by
1.530966515e9 s. The trial has a different trajectory and no detected
protostar at step 262. The continuation does not repair the pilot.

Extending the [trial record](../alpha273/prefix.sha256) preserved every
input hash, checkpoint hash and history byte through step 261. Selecting
the same epoch again after restart reproduced all eight comparison CSVs
byte for byte. This checks prefix integrity. A side-by-side uninterrupted
integration would be required to establish restart equivalence here.
The public explorer at run27 reproduced the clock, central temperature,
density proxy, timestep and protostar flag for all 263 frames through
262, along with the accumulated energy imbalance per escaped line energy
for all noninitial frames. All 13,044,800 profile bytes matched the
original export.

The [reusable explorer check](../../../../../../../../../../RUNS.md#verify-a-live-or-saved-cloud-in-the-explorer)
subsequently verified all original scalars, solver statistics, budget
terms, cumulative ratios and profiles for 378 pilot frames, 265 trial
frames and 285 frames of the face-opacity experiment. The public
endpoint also passed this check for all 265 trial frames.

The [replay and radiation audit](retry/README.md) checks the work
behind steps 265 and 266, the earlier pilot solves, and the weak UV
field through step 273. Two rejected proposals account for most
of the solver work at step 265.

## Test sensitivity to timestep selection

Repeat the trial from the original cloud with half the controller's
relative error scale, leaving α_t = 0.01 and the final time fixed.
This changes the tolerance, without forcing a factor of two in the
accepted durations. Use a new TIGHT and a new CHECK. The larger
step and wall budgets allow the tighter controller more attempts.
Run the first command from the same solver checkout, then use the
analysis checkout for the second.

```sh
bin/titan run z19 --nz 100 --rtol 0.0025 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 768 \
  --until 136853835481474.06 --alpha-t 0.01 --wall 21600 --out "$TIGHT"
julia --project="$SOLVER" --startup-file=no scripts/compare_clouds.jl \
  --at-time=136853835481474.06 --refine-time "$CHECK" "$TRIAL" "$TIGHT"
```

Compare both central and peak-density conditions, force moments, H₂
luminosity by shell and integrated line energy. A run that fails to
reach the target supplies no equal-time error estimate.

The [completed time refinement](time/README.md) reached the target
at step 348. The central H₂ fraction differs by 10.28% and integrated
escaped energy by 0.0648%. The independent gravity comparison exposed
a mass discrepancy that changes the rounded profile at one face.

### First separation under time refinement

The [tighter trial](tighter30/solver.csv) starts from the same cloud
using solver 601792e. Only solver.dterr_rtol changes from 0.005 to
0.0025. All 30 state groups from step 0 through 29 match. Up to
511332157954.35754 s, all 1,488,000 bytes of published profiles,
diagnostic rows, conservation entries and H₂ stage entries agree.
The force and H₂ shell comparisons at 29 have identical paired values.

The normalized controller value at 29 doubles from 0.11368339 to
0.22736678. The next accepted duration changes from 2.30101271e11 s
to 1.78967655e11 s. Matching profiles before this separation verify
the common starting trajectory. They cannot measure convergence
afterward. Comparing the two step-30 states would mix different times.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$TIGHT" 30 "$HERE/tighter30"
cmp "$TRIAL/Manifest.toml" "$TIGHT/Manifest.toml"
cmp "$TRIAL/boundary.toml" "$TIGHT/boundary.toml"
for k in {0..29}
do
  ck=$(printf 'ck/ck_%09d.h5' "$k")
  h5diff -q "$TRIAL/$ck" "$TIGHT/$ck" /state
done
cmp <(head -c 1488000 "$TRIAL/export/frames.f32") <(head -c 1488000 "$TIGHT/export/frames.f32")
for record in "diagnostics 31" "conservation 30" "h2_stages 59"
do
  read -r name count <<< "$record"
  cmp <(head -n "$count" "$TRIAL/$name.csv") <(head -n "$count" "$TIGHT/$name.csv")
done
python3 -B scripts/compare_cloud_states.py --refine-time \
  "$TRIAL/ck/ck_000000029.h5" "$TIGHT/ck/ck_000000029.h5"
python3 -B scripts/compare_cloud_forces.py "$TRIAL" 29 "$TIGHT" 29
python3 -B scripts/compare_line_profiles.py "$TRIAL" 29 "$TIGHT" 29
```

The [continued trial](late/README.md) covers the entire extension
through step 389 with a force and mass check at each accepted step.
