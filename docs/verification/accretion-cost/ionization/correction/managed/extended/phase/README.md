# Photosphere motion and time sampling in Run 100

The reported grey luminosity fell from 35.937 to 18.693 L☉ on
step 1519. **At the original radius it fell by only 0.00284 L☉.**
The reported photosphere moved inward one mesh face. The accelerated
trial saw the same switch within a longer step. Interpolating the
selected luminosities across this step gives an apparent 10.511 L☉
disagreement. Comparing the flux at each physical radius removes it.

[Face luminosities](photospheres.csv) · [Velocity transitions](turbulence.csv) ·
[Work](warm.csv) · [Peak differences](peaks.csv) · [Final comparison](overlap.csv) ·
[All time samples](alignment.csv.xz) · [Step ledgers](ledgers.tar.xz)

## The photosphere is a selected face

The solver integrates Rosseland optical depth from zero at the outer
boundary. It selects the outermost face above 2/3. The check recomputes
4πr² times the sum of all six continuum fluxes in group order. At the
selected face this reproduced the recorded luminosity exactly in
all 173 snapshots. Face 1 is the origin. Faces 31 and 32 are at
41.59323 and 53.85592 R☉. The values exclude line luminosities
reported separately by the H₂ transfer calculation.

| Run | Step | Change reported (L☉) | Change at face 32 (L☉) | Switch to face 31 (L☉) |
| --- | ---: | ---: | ---: | ---: |
| Run 100 | 1519 | −17.24416 | −0.00284 | −17.24132 |
| Trial | 1478 | −17.24321 | −0.01315 | −17.23006 |

The switch column compares both faces at the end of the step.
For an outward move use the start of the step instead. This always
holds the larger radius fixed for the temporal difference.
The reference brackets the switch between 4,924 and 10,966 s after
the start of this comparison. The trial brackets it between 0 and
28,075 s. Neither resolves the precise crossing time.

The explorer reconstructs the adjacent face power using twice the
intervening shell mean minus the selected face power. The Float32
mean contributes twice its rounding uncertainty to both terms.
The mobile browser check compared 171 intervals against checkpoint
fluxes. The reconstruction uncertainty was below 3.26 × 10⁻⁶ L☉ at
both switches. Open `?run=run100&view=photosphere-step&step=1519`.
Fixed-grid tracks mark the two saved samples around a change in
selected face and leave the interval open.

## Sensitivity to the time grid

The [prior trial](../README.md) resumed at step 1476. Exclude the
first resumed step from cost comparisons. From trial 1477 to Run 100
step 1588 there are 411,649.195 physical seconds in common. Keep both
clock words and compare at the union of 84 accepted times. At each
time, one path is sampled directly and the other is linearly
interpolated on the same radial grid. For the grey luminosity require
identical selected radii at all bracket endpoints. This leaves 79
comparable times. The fixed-face columns are available throughout.

The largest same-face grey luminosity discrepancy was 0.0005783 L☉.
The peak absolute differences at the two fixed radii were below
0.00058 L☉ and 0.00022 L☉ respectively. This does not measure the
spatial uncertainty of locating the photosphere.

| Quantity | Maximum absolute difference at all times | At saved trial times only |
| --- | ---: | ---: |
| Temperature (K) | 2.919 | 0.89 |
| Central temperature (K) | 0.4474 | 0.2207 |
| H nuclei fraction in H₂ | 0.0001290 | 0.0001002 |
| Radial velocity (cm/s) | 1,596 | 241 |
| Turbulent velocity (cm/s) | 1,009 | 36 |
| IR flux (erg cm⁻² s⁻¹) | 74,016 | 52,857 |

The largest temperature discrepancy occurs at reference step 1530
in shell 22. Using the earlier or later third point to form a
quadratic through the same trial bracket changes the signed difference
from −2.919 to about −0.50 or −0.53 K. The H₂ difference near shell 23
persists at about 10⁻⁴. The trial's turbulent velocity at face 20
falls from 2,787 cm/s to zero across 44,860 s. The reference reaches
zero in a 3,786 s interval inside that bracket. At the first zero the
linear interpolant of the trial still gives 1,009 cm/s. This is
**not a saved trial velocity**. The onset of the zero constraint needs
a timestep refinement from the state before the transition. Quadratic
fits are sensitivity checks only. They need not preserve positivity.

The [offline timing check](turbulence/README.md) compares two
forecasts made before the stop and measures how much the inferred
heat depends on when the snapshots were saved.

The alignment table stores trial minus parent at the largest absolute
difference in each field. Indexing starts at one for shells and faces.
`exact` names the path with a saved state. `before_delta` and
`after_delta` use the adjacent third point on the indicated side at
that location. The corresponding `_max` columns search the whole grid
again. `parent_max` is the maximum absolute parent value at that time.
Use the absolute differences for weak bands. E and F are in erg/cm³
and erg/cm²/s, density in g/cm³, H₂ escape in erg/s. Species follow
PrimordialNet order H⁺, H₂, He⁺, He²⁺, D⁺ and HD. These comparisons
use the leading Float64 field values. The reader verifies that the
stored low parts round back to the leading values.

## Work and remaining uncertainty

Counting all steps that touch the common interval gives 71 versus
13 steps, 22 versus zero Newton rejections, 9,488 versus 1,244 GMRES
iterations and 375 versus 65 H₂ transfers. Counting only fully
contained steps gives 70 versus 12 steps and 9,241 versus 1,117 GMRES
iterations. Timing includes validation pauses, especially at trial
step 1490. Work counts are more informative than elapsed time here.

On the covering steps the absolute energy imbalance fraction fell
from 9.57 × 10⁻⁷ to 2.08 × 10⁻⁷. The absolute difference between
held and escaped H₂ energies relative to escape rose from
6.33 × 10⁻¹¹ to 1.34 × 10⁻⁹. The peak local continuum residual
relative to stored radiation was 0.749 versus 0.381. See the
[stage refinement](../../refinement/README.md) for the difference
between this ratio and a field error. Neither solution establishes
convergence here. The trial remains separate from Run 100.

## Reproduce

Use Python 3.12, h5dump and h5diff, plus Node with Playwright Chromium
for the browser. The tracked ledgers reproduce the work comparison.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase
w=$(mktemp -d)
tar -xJf "$d/ledgers.tar.xz" -C "$w"
python3 -B test/test_managed_trial.py
python3 -B test/check_trial_window.py "$w/compare" "$w/counts" 1477 --ledgers
cmp "$d/warm.csv" "$w/counts/warm.csv"
```

The local archive `phase-233/compare.tar.zst` includes the full
comparison inputs. Its SHA-256 is
`a9efeac7bc84b95687e0d94e5fd5a06a8066bf29260f39a731b8b1f0b8b5fa2b`.
To regenerate them, follow the [prior run](../README.md) through
trial 1476, then resume B with the same inputs and one thread per
library. The recorded command requested up to 32 steps. This check
uses only the prefix through trial 1491, including a later neighbour
for the final interpolation. Wait for both runs to reach the stated
steps. Timings and checkpoint file digests can vary on rerun.

```sh
"$B/bin/titan" resume "$TRIAL" --h2-tables "$LIT" --existing-cache \
  --steps 32 --wall 2000 --every 1 --snap 1 --until 3.15576e14
python3 -B test/check_managed_trial.py capture "$RUN100" "$TRIAL" 1588 1491 "$w/new"
```

For exact replay set ARCHIVE to the local archive path.

```sh
mkdir "$w/full"
zstd -dc "$ARCHIVE" | tar -xf - -C "$w/full"
python3 -B test/check_trial_window.py "$w/full/compare" "$w/check" 1477
for name in warm peaks photospheres turbulence overlap; do
    cmp "$d/$name.csv" "$w/check/$name.csv"
done
xz -dc "$d/alignment.csv.xz" | cmp - "$w/check/alignment.csv"
python3 -B - "$w/full/compare" "$d" <<'PY'
import subprocess,sys
from pathlib import Path
from explorer_step_slice import serve_slice
root,d = map(Path,sys.argv[1:])
for name in ("parent","trial"):
    with serve_slice(root/name) as (_,url,_,_):
        subprocess.run(["node","test/explorer_photosphere.cjs",url,d/"photospheres.csv",name],check=True)
PY
```
