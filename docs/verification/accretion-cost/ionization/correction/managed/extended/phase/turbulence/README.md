# When does turbulent motion stop at face 20?

The same physical face becomes stationary on both trajectories in the
[time comparison](../README.md). The trial step is almost twelve
times as long as the Run 100 step at the transition. The clock uses
both stored words. Face 20 at 1.68704 × 10¹¹ cm is the outer face of
shell 19. Its speed is constrained to be nonnegative.

[Forecasts](forecasts.csv) · [Endpoint measurements](frames.csv) ·
[Heat inferred from snapshots](heat.csv)

## Independent timing check

The [Run 99 prediction](../../../../../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/convection/README.md)
uses the earliest positive zero over all presently moving faces
whose speed fell in the last step. Extend the last secant or the
quadratic through three consecutive accepted values, retaining their
unequal time spacing. Proposals come from the preceding checkpoint.
Only after prediction do we check the next solved state.

| Path | Stopping step | Last positive (s) | First zero (s) | Linear (s) | Quadratic (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Run 100 | 1582 | 382500.5 | 386286.1 | 384998.7 | 384995.3 |
| Trial | 1489 | 357673.8 | 402533.3 | 385179.4 | 384968.1 |

Times are relative to trial step 1477. All four estimates fall within
the narrower reference bracket. The two quadratic estimates differ
by 27 s. The bracket is 3,786 s wide, so their agreement cannot
establish 27 s accuracy. On 132 reference and 35 trial steps both
forecasts would have shortened just the stopping proposal on each
path. The 7,571 s proposal on Run 100 was already halved by a retry.
These are two observations of the same event, with no estimate of
false alarms in other regimes. The [longer history](history/README.md)
checks 2,177 proposals, including the low-density startup. The
forecasts are offline only.

## What an endpoint history misses

At trial step 1488 the speed was 2,787 cm/s. The parcel density
deficit was −0.02035 and the heat flux was inward. The buoyancy
acceleration of −0.399 cm/s² is only the local contribution. Drag
is −w²/ℓ, derived here from w and the exported renewal rate 2w/ℓ.
Transport also enters the evolution equation. Zero speed at step
1489 implies zero convective flux then, even though the buoyancy
acceleration remains negative.

To quantify sampling sensitivity, integrate the linear interpolant
of 4πr² times the exported face flux over the 44,859.56 s trial
interval. Clip the two end segments on Run 100 to those same
physical clocks. Eleven segments give −1.26931 × 10³⁹ erg. The
single trial segment gives −2.04087 × 10³⁹ erg, 61% larger in
magnitude. **Both estimates use snapshots.** Neither includes the
internal stage fluxes needed for the actual energy transfer. The
[stage replay](refinement/README.md) recovers those fluxes and
compares one, two and four steps over this same interval. The
[subsequent work comparison](after/README.md) follows the cost and
profile differences through Run 100 step 1629. The
frames table includes the bracketing records and uses seconds
relative to the beginning of trial step 1489. Its speeds are checked
against the full precision checkpoint. Flux and parcel diagnostics
have Float32 export precision.

## Replay the endpoint comparison

Use the [full comparison archive](../README.md#reproduce) in ARCHIVE
and the same Python and HDF5 tools.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence
w=$(mktemp -d)
zstd -dc "$ARCHIVE" | tar -xf - -C "$w"
python3 -B test/test_turbulent_stop.py
python3 -B test/check_turbulent_stop.py "$w/compare" "$w/report"
for name in forecasts frames heat; do cmp "$w/report/$name.csv" "$d/$name.csv"; done
```
