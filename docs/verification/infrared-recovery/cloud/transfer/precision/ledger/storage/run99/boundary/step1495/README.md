# Why did Run 99 reject step 1495?

The [later test at steps 1552–1556](../../../../../../../../../continuum-work/README.md)
separates the work saved at fixed step lengths from work in discarded
attempts and tests the adaptive schedule under time refinement.

The [isotope inventory and energy comparison](isotopes/README.md)
tests the arithmetic behind the measured conservation differences.

The [trace](stages.csv) reproduces the full HDF5 endpoint after
starting with step 1494 and the controller's proposal. All 43 Newton
solves converged. The first endpoint exhausted the 25-call coupling
budget. Of the 278 GMRES iterations, 223 went into the discarded
attempt. The reduced step passed with a time error estimate of 0.0114.

[States and stage records](window.tar.xz) · [Checksums](inputs.sha256)
· [Earlier example](../step1397/README.md)

| Attempt and stage | Calls | Newton iterations | GMRES | First gas corrections failing |
|---|---:|---:|---:|---:|
| Original intermediate | 12 | 14 | 71 | 10 |
| Original endpoint | 25 | 27 | 152 | 24 |
| Half intermediate | 4 | 6 | 34 | 2 |
| Half endpoint | 2 | 4 | 21 | 0 |

With the H₂ line field held fixed, the solver verifies the gas equation
after subtracting the continuum energy rows. Each failure of this check
can trigger local corrections before another line evaluation. The
[endpoint trace](endpoint.csv) shows the first proposal for each call,
including the one that passed. From calls 20–37 the largest remaining
gas residual alternates between shells 18 and 20 at about 1.342 and
1.370 times the allowance. This is a cycle in the location and size
of the residual. It does not establish equality of the complete states.

Over all failed first corrections in that endpoint, the absolute
group 2 residual divided by the absolute gas residual in the worst
shell ranges from 0.9772 to 1.0134. This band spans 0.7551–11.2 eV.
The corresponding LW ratio stays below 6.82 × 10⁻⁸. The fallback
without an IR update fails on each of those calls. The solver's
iteration count for the accepted attempt omits the discarded work.

## Recovering the original time interval

The [second correction](../correction/README.md) reevaluates the
residual and spends only the remaining Newton update allowance.
The experimental solver differs under src only in ThermalClosure.jl.
It retains the gas, radiation, line, convection and time error checks.
No CMB, abundance, grid or rate changes enter this comparison.

The archived pair 1495–1496 advances 6838.929524 s. The
[one-step replay](retry/work.csv) covers the full proposal with
61 GMRES iterations versus 328 for the managed pair. Its estimated
error is 0.04531. The [second-pass checks](retry/corrections.csv)
include failed proposals. A fresh workspace loaded from the halfway
checkpoint of the two-step trial reproduces its complete endpoint.

Under refinement from one to two and then two to four steps,
the maximum [temperature differences](retry/profiles.csv) fall from
0.001968 to 0.000522 K. H₂ fraction differences fall from 2.92 × 10⁻⁷
to 8.21 × 10⁻⁸. At face 33 the corresponding differences in
[mean comoving IR flux](retry/peak.csv) rise from 29,730 to 51,080
erg cm⁻² s⁻¹. The peak error estimate also rises from 0.01138 to
0.02668 on the first quarter step. Time refinement of the gas alone
cannot validate the transfer. See the [separate infrared tests](../step1397/transport/projection/tracked/local/README.md).

## Following the calculation through step 1502

Start at 1494 and advance 37,870.572238 s without resetting state.
One experiment targets every accepted clock in the managed sequence.
The adaptive experiment targets only the final clock. In each case
the trial can still reject steps and take smaller ones. Independent
starts reproduce all datasets in the corresponding one-step or
two-step short replay up to the end of its interval.

| Path | Steps | Retries | Accepted Newton iterations | Total GMRES | Wall (s) | Sum of absolute imbalances (erg) |
|---|---:|---:|---:|---:|---:|---:|
| Managed | 8 | 2 | 106 | 928 | 433.7 | 2.19 × 10³⁵ |
| Matched times | 8 | 0 | 69 | 348 | 298.4 | 2.95 × 10³⁵ |
| Adaptive | 4 | 0 | 59 | 309 | 252.6 | 1.19 × 10³⁵ |

[Work and budgets](work.csv) include 75.8 s of in-step compilation
in each new process. The managed run was warm. Experiments used one
Julia worker and one BLAS thread each on a shared machine and peaked
at 3.19–3.22 GB RSS including compilation. Timing excludes setup and
checkpoint output. The linear work reduction at fixed times is 62.5%.
These steps were chosen around a retry. This is not a whole-run
speed estimate.

Across [all eight matched times](matched.csv), the largest temperature
difference is 2.92 × 10⁻¹⁰ K and the largest H₂ fraction difference
is 1.14 × 10⁻¹⁴ or less. Against the managed [final profiles](profiles.csv),
adaptive stepping changes temperature by up to 0.01672 K, velocity by
2.53 cm s⁻¹ and H₂ fraction by 1.63 × 10⁻⁶. The [mean IR flux](peak.csv)
changes by 22,064 erg cm⁻² s⁻¹ between the two trials, excluding
advection and pressure work.

The signed energy imbalances are +2.09, +2.24 and +1.19 × 10³⁵ erg
respectively. The absolute sum at matched times increases by 35%.
Relative to the integrated escaping H₂ energy it rises from
2.92 × 10⁻⁶ to 3.95 × 10⁻⁶. That normalization gives scale only.
The local gas test and the total energy balance are different checks.

### How much depends on gas energy arithmetic?

Recompute just the change in stored gas energy on the saved states,
keeping the atomic populations and all other budget terms fixed.
The [per-step audit](storage.csv) pairs every shell with its checkpoint.
At 128 and 192 bits every gas energy correction agrees after conversion
to Float64. This tests evaluation of the stored energy, leaving errors
in the evolution and the rest of the ledger in place.

| Path | Signed imbalance | Sum of absolute imbalances | Sensitivity to isotope changes |
|---|---:|---:|---:|
| Managed | +1.856 | 3.476 | +1.477 |
| Matched times | +2.212 | 2.757 | +1.558 |
| Adaptive | +1.325 | 1.531 | +0.482 |

[Totals](storage_totals.csv) are in 10³⁵ erg. The absolute comparison
reverses, with the matched sum now 21% lower. The signed difference
still favors the managed result. The last column measures the signed
change in the wider calculation if isotope abundances evolve instead
of staying fixed at step 1494. This includes physical changes. It is
a sensitivity test only. The last ten shells supply about 81% of this
term on both eight-step paths, even though no individual isotope
abundance changes by more than 10⁻¹⁵. The source change remains
experimental. Neither ranking establishes improved conservation.

## Reproduction

Use the [Run 99 solver and experimental solver](../step1397/comparison/README.md#reproduction)
at T = d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb and
N = 0db9254212b418d7c7093a24365c0016fb078801 respectively.
Use Bash, Python with assertions, h5dump, h5diff and Julia 1.12.6.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495
w=$(mktemp -d)
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/window.tar.xz" -C "$w"
python3 -B test/check_precision_span1495.py "$w" "$w/check"
for x in "$w/check/"*.csv "$w/check/retry/"*.csv; do cmp "$x" "$g/${x#"$w/check/"}"; done
```

To regenerate with the two source trees and LIT set to the v1 table
directory, continue in this shell. Each trial has its own process
and starts at the saved state. Resource counters can vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
b=(julia --startup-file=no --compiled-modules=existing -t1)
r="$w/new"
mkdir "$r"
ln -s "$w/window" "$r/window"
"${b[@]}" --project="$T" test/precision_newton.jl "$LIT" "$w/window" "$r/trace" 1495
run_window() {
    local name=$1 mode=$2
    shift 2
    "${b[@]}" --project="$N" test/precision_defect.jl --observe "$mode" "$LIT" "$w/window" "$r/$name" "$@"
}
run_window candidate --retry-pair 1496 1 2 4
run_window adaptive --adaptive 1494 1502
run_window matched --matched 1494 1502
for x in "$r/"{trace,adaptive,matched}/trial-*.h5 "$r/candidate/"*/trial-*.h5; do
    h5diff -q "$x" "$w/${x#"$r/"}"
done
for x in "$r/trace/"{closures,returns,residuals}.csv "$r/"{adaptive,matched}/{sequence,radiation,stage}.csv "$r/candidate/"*/{sequence,radiation,stage}.csv; do
    cmp "$x" "$w/${x#"$r/"}"
done
"${b[@]}" --project="$N" -O1 test/precision_storage.jl --window "$LIT" "$r" "$r/storage"
for x in "$r/storage/"*.csv; do cmp "$x" "$w/storage/${x##*/}"; done
python3 -B test/check_precision_span1495.py "$r" "$r/check"
```
