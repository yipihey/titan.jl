# Timing the last moving stage at face 20

For the accelerated trial's step 1489, a two-step replay divided at
the quadratic forecast gives **0.32% less inward heat** and **0.18%
less integrated species diffusivity** than eight equal steps. Two
equal steps give 6.97% and 6.82% more. The eight-step grid is a
comparison point, with no claim of convergence at the subpercent level.

[Stage integrals](energy.csv) · [Work](work.csv) ·
[Endpoint differences](profiles.csv.xz) · [Recovered stages](stages/) ·
[Quadrature check](trial.csv)

## What the split changes

Each schedule starts at the same trial checkpoint and covers exactly
44,859.561525291014 s. The forecasts use the three preceding snapshots
and the earliest decreasing positive face predicted to reach zero.
Their only role is choosing an intermediate target clock. The second
target is the original end of the interval. No speeds were reset.
All attempts succeeded without retries. The physics and solver
tolerances were identical.

| Schedule | Inward heat vs eight | Mixing vs eight | Max temperature difference (K) | GMRES | H₂ transfers |
| --- | ---: | ---: | ---: | ---: | ---: |
| One step | +20.715% | +20.091% | 0.152 | 93 | 6 |
| Two equal | +6.968% | +6.815% | 0.0368 | 134 | 11 |
| Four equal | +1.780% | +1.739% | 0.00769 | 199 | 21 |
| Eight equal | reference | reference | reference | 400 | 41 |
| Split at 27,505.59 s, linear | +0.134% | +0.274% | 0.0414 | 146 | 11 |
| Split at 27,294.35 s, quadratic | −0.322% | −0.175% | 0.0410 | 126 | 11 |

Eight steps bracket the stop between 25,714.55 and 28,037.23 s.
They integrate 1.25849 × 10³⁹ erg inward and 6.00888 × 10¹⁷ cm²
of diffusivity. Both forecasts fall within this bracket and both
first steps end at rest. Linear gives closer heat here. Quadratic
gives closer mixing and uses fewer linear iterations. The projected
speed is only used to choose the time, and a zero at that time
cannot establish that it is the true physical stop.

The maximum H₂ fraction difference from eight steps was 6.79 × 10⁻⁶
for the quadratic split and 2.68 × 10⁻⁶ for four equal steps.
The absolute step imbalance relative to escaping H₂ energy was
9.02 × 10⁻⁷ for the quadratic split and 2.13 × 10⁻⁶ for eight
steps. The global turbulent exchange check closes to within
5.32 × 10²⁵ erg on terms of order 10⁴⁰ erg across all schedules.
This checks an internal accounting identity only.

The [history audit](../../history/README.md) found that a blind cap
would also shorten many steps with negligible motion. The forecasts
remain offline. Before adopting any controller change, test multiple
successive proposals, including missed events, rejected proposals,
nearly stationary faces and heating and mixing on a finer grid.

## Why the time of the last moving stage matters

Take a unit initial speed that declines at a constant rate to zero
at time τ and remains zero. Its exact integral is τ/2. Use the
same τ in every test, set by the quadratic forecast before the
step. This is an offline quadrature experiment. It makes no changes
to the convection equations.

For an interval of length h with trapezoidal stage at γh,
γ = 2 − √2, TR-BDF2 weights the average of initial and
intermediate flux by 1/√2 and the final flux by 1 − 1/√2.
If the straight line reaches zero before the first intermediate
stage, both sampled endpoints beyond the start are zero. The
numerical integral for that step is still h/(2√2) for unit initial
speed. This exceeds τ/2. If the step ends at the zero, the integral
of this piecewise linear test is exact. The concentration of error
near a stop is a consequence of time sampling even with a perfectly
known speed profile.

On this trial, the sampling test gives one-step and four-step excesses
of 20.24% and 1.74% relative to eight samples of the same ramp. The
corresponding computed heat differences are 20.72% and 1.78%.
In the CSV, `sample_vs_exact` compares with the analytic area and
`sample_vs_fine` with numerical integration on the finest grid. Each
difference is a ratio minus one.

The [Run 99 check](run99.csv) uses the same calculation with its
own earlier forecast and 16-step reference. The one-step excess was
15.45% for the sampling experiment and 15.74% for the heat in that
simulation. There the quadratic split differed from the 16-step heat
by −0.44% and the linear split by +5.29%. Similarity between a
quadrature estimate and the measured heat does not establish the
validity of the convection model.

## Reproduce

For the quadrature check use Python 3.12 from the verification checkout.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/refinement/crossing
p=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/convection
w=$(mktemp -d)
python3 -B test/test_turbulent_stop.py
python3 -B test/check_stop_quadrature.py "$p/energy.csv" "$w/run99.csv"
python3 -B test/check_stop_quadrature.py "$d/energy.csv" "$w/trial.csv"
for name in run99 trial; do cmp "$d/$name.csv" "$w/$name.csv"; done
```

Use ARCHIVE and REPLAY from the [previous study](../README.md#replay).
Set EXTRA to local `crossing-240/extra-stages.tar.zst` with SHA-256
`8afff630dfa7b125f2f4cdda22b69442dd978f6e4ac2857fa01a4f505d3e521a`.
This 3,928,250-byte addition holds the three new schedules. The
intermediate states are for analysis only.

```sh
zstd -dc "$ARCHIVE" | tar -xf - -C "$w" compare/trial
zstd -dc "$REPLAY" | tar -xf - -C "$w" resolve
zstd -dc "$EXTRA" | tar -xkf - -C "$w"
input="$w/compare/trial"
python3 -B test/check_precision_convection.py --event 1488 20 \
  "$input" "$w/resolve" "$d/stages" "$w/check" 1 2 4 8 linear quadratic
for name in energy work; do cmp "$d/$name.csv" "$w/check/$name.csv"; done
xz -dc "$d/profiles.csv.xz" | cmp - "$w/check/profiles.csv"
```

To recompute, use the same B checkout, H₂ tables and single-thread
settings as the previous study. Run this in a fresh extraction after
setting input and loading ARCHIVE and REPLAY, before extracting EXTRA. The first driver
creates a new workspace for each schedule. Compare counts and fields
separately from wall time, which includes compilation and pauses.

```sh
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_crossing.jl --event 1488 20 "$LIT" "$input" "$w/resolve" quadratic linear 8
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_convection.jl --event 1488 20 "$LIT" "$input" "$w/resolve" "$w/recovered" 1 2 4 8 linear quadratic
python3 -B test/check_precision_convection.py --event 1488 20 \
  "$input" "$w/resolve" "$w/recovered" "$w/fresh" 1 2 4 8 linear quadratic
```
