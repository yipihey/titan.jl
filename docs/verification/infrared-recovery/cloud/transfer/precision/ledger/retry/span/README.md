# Radiation exchange in the hot core of Run 98

Over 5,678.300017361304 s the original calculation used 1,762 GMRES
iterations. Retaining small radiation energy increments reduced the
count to 537 at the same 17 accepted clocks, or 267 with independent
timestep selection. The latter trajectory changes the gas temperature
by up to 1.84 K. Keeping both radiation and density increments is tested
separately on the [Run 99 branch](branch/README.md).

![Cumulative linear iterations and absolute energy imbalance](cost.svg)

[Work](work.csv) · [Accepted clocks](timeline.csv) ·
[Final profiles](profiles.csv) · [Gas checks](stages.csv) ·
[Energy partition](balances.csv) · [LW estimates](exposure.csv) ·
[Archived checkpoints and stage data](measurements.tar.xz)

## What changed

Start from the managed Run 98 checkpoint at step 1042 and end at
the two-part clock of step 1059. Each replay carries forward its
own material, controller and radiation states. The trials labelled
`exchange` use compensated storage and absorption in all six groups.
The trials labelled `density` additionally retain a density remainder
per shell. The incident CMB, chemistry, line transfer, gravity,
convection, error controller and solver tolerances are unchanged.
The two additional arrays require 4,040 and 808 bytes per 101-shell
state respectively, relative to the original transient IR calculation.
These sizes exclude work arrays.

A [previous check](../README.md#which-equation-fails) found repeated
gas energy failures in the hot core. Here the control repeats the
expensive original step 1059 from checkpoint 1058 in the newer solver.
The entire checkpoint matches, including the controller after one
rejection and 331 GMRES iterations. The original 17-step totals below
come from the pinned managed logs. The other four rows are new solves.

| Storage and schedule | Steps | Rejections | Accepted Newton | GMRES | H₂ transfers | Absolute energy imbalance (erg) | Absolute continuum residual (erg) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 17 | 6 | 226 | 1,762 | 92 | 5.69e35 | 3.30e38 |
| Exchange, matched | 17 | 0 | 150 | 537 | 86 | 4.76e35 | 1.52e38 |
| Exchange and density, matched | 17 | 0 | 150 | 545 | 86 | 4.96e35 | 1.19e38 |
| Exchange, adaptive | 8 | 0 | 73 | 267 | 41 | 1.75e35 | 1.04e38 |
| Exchange and density, adaptive | 8 | 0 | 74 | 277 | 41 | 2.83e35 | 1.02e38 |

GMRES includes rejected work. The energy column sums absolute global
imbalances after each step. The continuum column sums absolute integrated
residuals before cancellation between stages, groups or shells.
The gas and radiation rows contain opposite exchange terms. Summing
their magnitudes can therefore give a much larger number than the
global imbalance. Neither quantity is a bound on profile error.

In the matched experiment each accepted duration agrees with the
original. These trials cap each proposal at the next archived time,
so they do not test how the original failed proposals would behave
without those caps. The adaptive trials target only the final clock.
Their first five durations are about 656, 985, 965, 1,158 and 1,399 s.
The last three are about 258, 129 and 129 s because the exact two-part
time difference does not fit in one floating-point duration. The
short steps are due to the endpoint request. No controller changed.

The largest absolute endpoint differences with radiation compensation
at identical clocks are 2.22e−10 K in temperature and 1.61e−14 in the
fraction of H nuclei in H₂. The peak-normalized comoving IR flux
difference is 2.42e−14. Letting the solver choose the steps increases
these to 1.84 K, 2.13e−5 and 1.43e−4 respectively. A fresh process
restarted after the second adaptive step reproduced all six remaining
checkpoints. It recomputed one previously cached H₂ transfer.

## Measuring the lost absorption

At both stages of each accepted trial step, recompute the continuum
exchange rate per gram using the solver's opacity, emissivity and
stored energy. Compare the solver value to an independent calculation
with exact rational representations of the floating inputs. The
reference rounds once after evaluating cκE − η with the two energy
words, including the old-state contribution to the trapezoidal mean.
Repeat using only the high words. This isolates arithmetic at fixed
material conditions. It cannot validate the opacity model itself.

Recover the gas residual from the actual held-line thermal row,
subtracting radiation rows where the solver used the total thermal
equation. Normalize the integrated gas residual by the stage weight
times shell mass, sound speed squared and Newton tolerance. The maximum
magnitude with retained increments is below 0.958 over all 100 trial
stages. The maximum difference between either evaluated exchange
product and its corresponding rounded rational reference, in these
units, is 2.02e−10 or less across 60,600 group and shell samples.

Now omit the remainders in absorption alone, keep all other inputs
and storage terms fixed and recompute that normalized residual. Count
stages where at least one shell exceeds one. These are sensitivity
measurements on accepted states. They are not predicted solver retries.

| Trial | Stages | All groups lose remainders | Only group 2 loses remainder | Largest normalized magnitude with all removed |
| --- | ---: | ---: | ---: | ---: |
| Exchange, matched | 34 | 22 | 17 | 2.56 |
| Exchange and density, matched | 34 | 18 | 14 | 2.15 |
| Exchange, adaptive | 16 | 12 | 10 | 6.10 |
| Exchange and density, adaptive | 16 | 12 | 10 | 5.97 |

Group 2 covers 0.7551–11.2 eV. For LW, the sum of the stepwise peak
shielded exposure estimates within the fit range is below 1.50e−16
per molecule on every trajectory. Seventeen shells exceed that range.
No LW rate, equation or accuracy requirement has been removed.

## Remaining limitations

At matched clocks the signed discrepancy in integrated mass changes
from −1.10e22 g to +1.93e12 g with density compensation. On the adaptive
paths it changes from −1.39e21 g to −6.20e12 g. These measurements
use exact rational differences of the saved density words on the
fixed binary64 shell volumes. Adding density storage increases the
absolute energy imbalance in both comparisons. It is useful for
mass conservation. Its energy consequences need separate monitoring.

The outer ten shells contribute 86.6–88.5% of the sum over stages
and shells of the absolute combined gas and radiation residual.
This measure combines the equations locally before taking absolute
values. It leaves out gravity and momentum. The [earlier envelope
analysis](../../density/inventory/README.md) found sensitivity to
isotope flux arithmetic and the energy reference. The present results
leave that issue open. Measured times include compilation, concurrent
jobs and different cache histories. Compare iteration counts at the
same physical duration before drawing performance conclusions.

## Reproduction

Use the verification checkout at `d55dfc4e7feb7388884bf5238047581b7929be48`
or the version containing this report. Python 3.12, h5dump and h5diff
are sufficient to reproduce the tables and chart. The archive
contains initial states, accepted states, thermal records and TR
stage data. Internal TR files must never be used for continuation.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/retry/span
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/measurements.tar.xz" -C "$w"
python3 -B test/check_hot_exchange_span.py "$w" "$w/check"
for file in "$w/check/"*; do cmp "$file" "$d/${file##*/}"; done
python3 -B test/plot_hot_exchange_span.py "$w/check/timeline.csv" >"$w/cost.svg"
cmp "$w/cost.svg" "$d/cost.svg"
```

For live generation use Julia 1.12.6 with a precompiled solver checkout
T at `9133cb903d2b1bebb0cf9cdc99507b6c53c90cba`. Set LIT to the
[verified H₂ and CIA inputs](../README.md#reproduction). Use the same
Bash session. Run each solve in its own process. The archived interval
was extracted with `python3 -B scripts/cloud_slice.py "$RUN98" 1042 1059 "$u/cloud"`
from a clean Run 98. The following commands reuse that input.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
u=$(mktemp -d)
cp -R "$w/cloud" "$u/cloud"
for storage in exchange density; do
    for schedule in matched free; do
        name="$storage-$schedule"
        "${jl[@]}" test/hot_exchange_span.jl "$LIT" "$u/cloud" "$u/$name" "$storage" "$schedule"
        "${jl[@]}" test/hot_span_balance.jl "$LIT" "$u/cloud" "$u/$name" "$u/budget-$name"
    done
done
"${jl[@]}" test/hot_span_restart.jl "$LIT" "$u/cloud" original "$u/control"
"${jl[@]}" test/hot_span_restart.jl "$LIT" "$u/cloud" "$u/exchange-free" "$u/restart"
python3 -B test/check_hot_exchange_span.py "$u" "$u/check"
for file in balances exposure profiles stages timeline; do cmp "$u/check/$file.csv" "$d/$file.csv"; done
```

Wall time in the work table varies across runs. In `profiles.csv`
the elapsed clock is identified by the exact endpoint checks, while
`time_s` shows the high word. In `balances.csv`, `step` is the target
managed step, `seq` counts accepted trial steps, and `bins` counts
requested time targets. In `stages.csv`, the suffix `_k` indicates the
one-based shell at the maximum magnitude. Stage peaks retain their sign.
