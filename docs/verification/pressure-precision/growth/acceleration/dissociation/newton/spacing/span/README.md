# Adaptive exchange replay across 40 original steps

[Verified inputs and checkpoints](over40.tar.xz) · [Work](cost.csv) · [Endpoint comparison](profiles.csv)

Begin at Run 93 step 194. Allow the [revised exchange arithmetic](../README.md)
to choose its own steps subject to the unchanged controller and a stop
at the two-word clock of step 234. This is an offline branch. It does
not continue Run 93. The elapsed interval is 56,287.3684409806 s.

| Measurement | Original | Exchange trial |
| --- | ---: | ---: |
| Accepted TR-BDF2 steps | 40 | 23 |
| Retries | 14 | 8 |
| Accepted Newton iterations | 569 | 366 |
| GMRES iterations including retries | 4,066 | 2,602 |
| H₂ transfers | 210 | 120 |
| Peak time error estimate | 0.249 | 0.858 |
| Sum of absolute energy imbalances / net boundary work | 1.06 × 10⁻⁵ | 4.89 × 10⁻⁶ |

Linear work fell by 36.0% and line transfers by 42.9%. Solver times
were 1,345 and 896 s. The latter includes a cold first step, and both
processes shared the machine. Work counts are the more reproducible
comparison. Peak trial RSS was 3.36 GB.

The escaping H₂ energy of 1.06605 × 10⁴¹ erg differs by 1.54 × 10⁻¹⁰
relative. The central temperature changes from 29,001.56 to 29,002.32 K.
The largest temperature difference is 12.58 K in shell 15 and the
largest fractional density change is 0.1342% in shell 1. The H₂
fraction differs by up to 0.000670 in shell 16. These differences
include timestep changes. Neither trajectory provides a converged
reference. The [shielding extrapolation](../../../hot93/README.md)
and [infrared drift](../infrared/README.md) still apply.

## Reproduction

Use the [parent environment](../README.md), with a fresh work directory,
the original J solver and the same line tables. The archive includes
each reference and trial checkpoint. The checker verifies both clock
words, proposals, profiles, surface diagnostics, conservation and line
ledgers. Compare fresh cost rows excluding wall time (column 8).

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing/span
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/over40.tar.xz" -C "$work"
a="$work/over40"
python3 -B test/check_exchange_span.py "$a" | cmp - "$d/cost.csv"
python3 -B scripts/compare_cloud_states.py "$a/window/ck/ck_000000234.h5" \
    "$a/adaptive/bins-1/step-217.h5" | cmp - "$d/profiles.csv"
mkdir "$work/fresh"
ln -s "$a/window" "$work/fresh/window"
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" -e '
include("test/native_surface_window.jl")
include("test/trial_exchange.jl")
ExchangeTrial.install()
refine_window(ARGS[1:3]...,194,234,35,[1];control=false,final_only=true)
' "$LIT" "$a/window" "$work/fresh/adaptive"
python3 -B test/check_exchange_span.py "$work/fresh" | cut -d, -f1-7,9- | \
    cmp - <(cut -d, -f1-7,9- "$d/cost.csv")
for f in "$a"/adaptive/bins-1/step-*.h5; do
    h5diff -q "$f" "$work/fresh/adaptive/bins-1/${f##*/}"
done
```
