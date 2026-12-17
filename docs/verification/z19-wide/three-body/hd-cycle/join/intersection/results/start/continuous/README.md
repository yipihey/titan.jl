# Crossing 2,000 K in the continuous z = 19 calculation

The [two continuous spectra](spectrum/README.md) compare dissociation
at the same density and molecular fraction, including the first surface
flag in both calculations.

The later [accretion budget](accretion/README.md) follows the first
423 steps after the protostar criterion and separates gas inflow
from changes in which face marks the surface.

The [next 57 steps](dissociation/README.md) show why the central H₂
fraction rises briefly during heating. The same interval tests the
molecular energy levels against thermochemical data and coupled replays.

[Chemistry by step](chemistry.csv) · [Work and energy](work.csv) · [Run 96 early record](early.tar.xz) · [Run 95 crossing attempt](r95.tar.xz) · [Run 96 crossing](r96.tar.xz)

Run 96 first exceeded 2,000 K at the centre on step 437. The
temperature rose from 1,991.188 to 2,000.142 K in 2.3411 × 10⁶ s.
Twenty-five of 101 shells exceeded 2,000 K. Two steps later, the
centre was at 2,017.674 K and 34 shells exceeded 2,000 K. The 53
contiguous central shells with at least half their hydrogen nuclei
in H₂ contained 2.0151 solar masses at step 439. This mass measures
the molecular region and does not identify a protostar.

The calculation starts from the [original z = 19 inputs](../README.md).
There was no restart from the short HD experiments. Step 422 is the
last saved central state below the revised rate join. Its input and
checkpoint digests match between the early record and the crossing
archive. The calculation uses the secant iteration throughout. The
midpoint predictor has only been tested separately.

## Molecular history before the join

The first recorded central H₂ fraction over 0.5 occurred at step 314
with 5.964 × 10¹⁰ hydrogen nuclei cm⁻³ and 947 K. The first fraction
over 0.9 occurred at step 350 with 7.512 × 10¹¹ cm⁻³ and 1,217 K.
The highest central fraction through step 422 was 0.990534 at step
387 and 1,517 K. Fractions count hydrogen nuclei bound in H₂.
Hydrogen density here uses the local proton and deuterium abundances.
The diagnostic logn_c uses the entire mass density divided by the
hydrogen atom mass, then takes the base-ten logarithm.

## Work through the transition

| Recorded interval | Run 95, steps 423–491 | Run 96, steps 423–439 |
|---|---:|---:|
| Physical duration in seconds | 48,549,329.51 | 52,965,775.73 |
| Accepted steps | 69 | 17 |
| Stage rejections | 37 | 0 |
| Time error rejections | 8 | 0 |
| Backward Euler steps | 4 | 0 |
| GMRES iterations including retries | 14,927 | 2,748 |
| Formal H₂ transfers | 398 | 153 |
| Sum of absolute step imbalances / absolute escaped H₂ energy | 1.75 × 10⁻⁸ | 4.63 × 10⁻⁹ |

The two clocks already differ by about 98 s at step 422 and the
intervals end at different times. These counts describe actual work.
The [matched comparison](../../README.md) isolates the rate change
from other solver changes. Run 95 steps 452–455 use a single endpoint
in the H₂ energy integral. The remaining steps in both intervals use
both TR-BDF2 stages. The energy ratios measure closure of the discrete
ledger. They do not bound the error in a reaction rate.

## Why a large apparent H₂ loss needs the HD rate

Central instantaneous chemical rates are in molecules cm⁻³ s⁻¹.
The exchange pair removes one H₂ for each HD produced, or conversely.
Their sum counts the change in the number of H₂ plus HD molecules
from chemistry alone. It excludes compression, advection and mixing.
It gives neither the number of hydrogen nuclei bound in molecules
nor the release of binding energy.

| Run | Step | H₂ net | HD net | Combined |
|---|---:|---:|---:|---:|
| 95 | 451 | −208,433.45 | −3.17 | −208,436.62 |
| 95 | 491 | −1,111,962,044 | +1,111,753,607 | −208,437.06 |
| 96 | 436 | −196,697.1 | −4.82 | −196,701.9 |
| 96 | 437 | −210,463.7 | −5.16 | −210,468.9 |
| 96 | 439 | −236,174.4 | −5.67 | −236,180.0 |

Run 95 advanced only 0.0896 s between steps 451 and 491. During
this interval the large excursion in the H₂ rate almost cancels in
the sum with HD. This diagnostic uses the rates recomputed from the
Float64 checkpoints. The molecular profile export agrees to Float32
precision in the exchange, neutral three-body and net H₂ channels.
Holding the logged equilibrium coefficient fixed, the largest
absolute three-body arithmetic discrepancy from the 256-bit
calculation in either interval is below 10⁻⁴ molecules cm⁻³ s⁻¹.

The [thermal benchmark and nine coupled replays](balance/README.md)
quantify the effect of the [physical balance problem](../../../README.md).
At Run 96
step 437 the neutral exchange equilibrium ratio is 3.185 times the
value required by the two neutral association reactions. The archived
tau_s is the relaxation time of the two neutral D and HD pairs with
hydrogen and ions fixed. It is 1.08 × 10⁻⁴ s there. A timestep much
longer than this can track slow evolution in an implicit solve but
cannot demonstrate accuracy during fast transients. Keep Run 96 as
an experimental lineage. No kinetic coefficient was changed in this
audit.

## Explorer verification

The live verifier checked all Run 96 steps through 439 in three
intervals (0–422, 423–437, 438–439) and Run 95 steps 422–491 against
their original checkpoint files. This covers both time words,
central temperature and log density, and the outer radii, density,
temperature and six species in every shell. Run 95 steps 488–491
share one high clock word. Dropping the low word would hide the
advances between them. Use the [verification command](../../../../../../../../../RUNS.md)
with `--checkpoints FIRST LAST` on a viewer serving the same files.

## Reproduce

Work from the verification checkout with Python 3.11+, HDF5 command
line tools and a fresh directory. The two slices include the complete
HDF5 states, exported profiles, configuration, provenance, checksums,
ledgers, central reaction cycles and arithmetic comparisons. The early
archive holds the Run 96 step 0–422 hashes, ledgers and molecular
history. It does not duplicate those early checkpoints.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
for file in early r95 r96; do tar -xJf "$p/$file.tar.xz" -C "$w"; done
python3 -B test/check_continuous_hd.py "$w" "$w/check"
for file in chemistry work; do cmp "$w/check/$file.csv" "$p/$file.csv"; done
python3 -B -m unittest discover -s test -p 'test_*.py'
```

To regenerate the local rates set J to the precompiled Run 95 solver
`5cca66b4375fc5eb9ce5d0da346754240602c9fc` and X to the Run 96 solver
`6607545c565d626c57a2536a90d3b4e5048c1388`. Use Julia 1.12.6
and LIT pointing to the original H₂ and CIA tables.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
for n in 95 96; do
    if [ "$n" = 95 ]; then solver="$J"; last=491; else solver="$X"; last=439; fi
    dir="$w/r$n"
    julia --startup-file=no -t1 --compiled-modules=existing --project="$solver" -O1 \
        scripts/cloud_hd_cycle.jl "$LIT" "$dir" "$dir/pin/prefix.sha256" "$w/new$n" 422 "$last" --rounding
    for file in cycle rounding; do cmp "$w/new$n/$file.csv" "$w/cycle$n/$file.csv"; done
done
```

For the [original managed runs](../README.md) set R95 and R96 to
their directories. Check the early history and extract fresh slices.
The slices contain no writer state. Continue simulations only from
the managed directories.

```bash
python3 -B scripts/cloud_prefix.py "$R96" 422 "$w/prefix96"
python3 -B scripts/cloud_molecular_history.py "$R96" "$w/prefix96" > "$w/rebuilt.csv"
cmp "$w/rebuilt.csv" "$w/full96.csv"
python3 -B scripts/cloud_slice.py "$R95" 422 491 "$w/original95"
python3 -B scripts/cloud_slice.py "$R96" 422 439 "$w/original96"
for n in 95 96; do diff -r "$w/original$n" "$w/r$n"; done
```
