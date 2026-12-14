# Rising H₂ abundance and the cost of convection

## Original calculation

[Run 57](../README.md) stays on 900a318f. [Steps 145–160](solver.csv)
advance 895.87 yr over 1,366.8 timed solver seconds. The controller
rejected one Newton attempt. The [work record](cost.csv) includes
32,956 GMRES iterations and 143 H₂ transfers. The profile and
checkpoint hashes through 144 were rechecked before extending the
[checkpoint list](prefix.sha256).

At 4.354194 Myr the central hydrogen fraction in molecules reaches
[0.39162](central.csv), up from 0.07473 at step 144. The temperature
rises from 687 to 877 K and the central density reaches 7.64e−14 g/cm³.
The ratio of neutral three-body binding power to net H₂ line cooling
at the centre reaches [0.932](binding.csv) at 160. The binding
contribution is already in the gas equation of state. These are
instantaneous rates. The [stage quadrature](lines.csv) gives 4.713e45
erg of escaped H₂ energy over the interval. The sum of absolute
per-step energy imbalances is 6.44e41 erg.

The [largest share of positive H₂ cooling](core.csv) reaches 12.43%
in shell 56. The first two shell temperatures stay within 3.48e−10 K
of each other. The largest step relative to a local net H₂ production
time is [0.2295](integrated.csv) in shell 55 at step 156. At step
160 the accepted duration covers [226,094 central shell sound crossings](acoustics.csv).
The sampled profiles cannot rule out unresolved waves between outputs.

The public Run 57 route matched 161 profiles and 8,565,200 bytes at
this check. Mobile hover, seeking and CSV export matched all 350
available cooling rates from the separate [HD audit](../hd/README.md).
Later frames have no such offline rates.

## Independent timing comparison

Both branches start from the same Run 57 checkpoint at 127, with
fresh Newton and H₂ workspaces. The [control](control.csv) uses
961bb140, which already has fixed wall velocities and a change to
chemical rounding. The [trial](reuse.csv) uses 85a869ba. Neither
branch continues Run 57. Even the control takes different steps
from the original run. Its first accepted solve takes 678 GMRES
iterations compared with 1,277 in the [original profile](../fallback/profile/cost.csv).
No speedup is attributed to this difference.

All three paired outputs agree under h5diff without tolerances. This
includes the controller and radiation history. The [comparison](compare.csv)
also checks accepted durations, Newton and GMRES work, retries and
line transfers and reuses. Exclude step 128 from timing to warm up
the compiler and transient caches.

| Steps 129 and 130 together | Control | Reuse |
|---|---:|---:|
| GMRES iterations | 1,512 | 1,512 |
| Counted dual atomic triplet solves | 413,420 | 262,120 |
| Timed seconds | 72.70 | 61.24 |
| Cumulative allocation (GB) | 3.374 | 3.432 |
| Process peak RSS including warmup (GB) | 6.476 | 6.554 |

The paired sample takes 15.8% less time with 1.7% more allocated
bytes. The two one-thread processes overlapped on the same machine
as Run 57. This is one timing sample of two steps. The count of
saved atomic solves is independent of the timer. No H₂ ray,
angular quadrature, response Hessian or chemical rate was removed.

## Reproduce

Use Julia 1.12.6, RUN and TABLES as in the [previous audit](../fallback/README.md).
Use BASE and TRIAL for the two solver paths above with identical
manifests. From science-red-verification choose a new OUT.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/z19-density
f="$d/thermo"
mkdir "$OUT"
p="$OUT/through160"
python3 -B scripts/cloud_prefix.py "$RUN" 160 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_cost.py "$p" 144 160 | cmp - "$f/cost.csv"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
python3 -B scripts/red_reversal.py "$RUN" 160 --core --z19 --report-origin > "$p/core.csv"
for k in solver core diagnostics conservation radiation_budget h2_stages lines
do
  awk -F, 'NR==1 || $1+0>144' "$p/$k.csv" | cmp - "$f/$k.csv"
done
python3 -B scripts/cloud_acoustics.py "$RUN" 145 160 | cmp - "$f/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 145 160 | cmp - "$f/central.csv"
for k in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$RUN" 145 160 --zone "$k" | cmp - "$f/$k.csv"
done
for k in control reuse
do
  solver="$BASE"
  if test "$k" = reuse; then solver="$TRIAL"; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$solver" \
    scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/$k" 128 130 2.840184e14 --trial
done
python3 -B scripts/compare_cloud_cost.py "$OUT/control" "$OUT/reuse"
python3 -B scripts/cloud_prefix.py "$RUN" 160 "$p"
```
