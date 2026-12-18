# Why Run 98 spends many iterations in the hot core

The [17-step comparison](span/README.md) tests the same correction
over 5,678 seconds and links to the Run 99 continuation with both
density and radiation remainders.

The [IR flux refinement study](front/README.md) compares five
timestep schedules and tests angular sensitivity at the transition
between momentum transport and ray matching.

The [surface flux](../README.md#surface-at-step-1038) is outward and
tiny relative to the incident CMB. The expensive solver returns five
steps later involve the separate gas energy balance deep inside the
cloud. The direct Lyman–Werner term is small in the observed failures.

These tests isolate two short intervals of the managed z = 19 cloud.
They do not change the incoming background, H₂ physics, controller or
solver thresholds. All replays are offline. Both the instrumented
original solver and the comparison solver with the option off reproduce
the archived endpoints exactly. The numerical option retains small
increments of all six group energies and includes their low parts
in storage and matter exchange. The control already does this for IR
storage. The option is called `radiation.compensated_exchange`.

## Which equation fails?

At [step 1043](window/audit.csv) the controller proposed 656.378244 s.
The 25 Newton calls for the first midpoint all met their internal
criteria. Each subsequent correction failed to close the gas equation
with the current line field. The proposed step was discarded after
123 GMRES iterations. The two accepted half steps took 39 and 38 more.
These 200 iterations include the failed work. The accepted Newton count
at 1043 alone omits the cost of the failed proposal.

At [step 1049](slow/audit.csv) a 531.666378 s proposal succeeded on
its first attempt. Of 40 Newton returns, 19 at the midpoint and 17 at
the endpoint failed the gas check. Only four corrections succeeded.
Summed Newton iterations were 23 and 21 for the two stages.

For each combined equation the diagnostic reconstructs the gas row by
subtracting the six radiation residuals in solver order from the
temperature residual. Divide the absolute gas residual times stage
duration by the product of shell mass, sound speed squared and the
Newton tolerance (1e−6). Values above one fail. The table counts
only the first correction of a given return. When that fails, a second
proposal holding the IR energy fixed also fails for every case counted.

| Sample | Failed returns | Range of peak ratios | Worst shells | Largest group at peak |
| --- | ---: | --- | --- | --- |
| Failed midpoint at 1043 | 25 | 1.390–2.150 | 1–8 | Group 2 in 24, group 4 in 1 |
| Both stages at 1049 | 36 | 1.052–2.067 | 1–10 | Group 2 in 34, group 4 in 2 |

Recompute the peak over all shells at the same fields, omitting one
group contribution at a time from the subtraction. Omitting group 1
(IR) or group 3 (LW) leaves all 61 failures. Omitting group 2
(0.7551–11.2 eV) leaves five failures at 1043 and none at 1049.
This diagnostic does not establish the response of a modified solver.
All groups were retained throughout every solve.

The peak LW energy share reaches 14.10% locally in the
[step 1049 exposure check](slow/exposure.csv). The estimated shielded
exposure per molecule is 5.28e−7 at its maximum, in shell 11 at about
38,726 K. Seventeen shells exceed the shielding fit range. The peak
within the fit range is 1.21e−17. These are endpoint estimates of
forward photodissociation. They omit feedback on chemistry and heating.
The [method and limitations](../../matched.md#lymanwerner-sensitivity)
matter before interpreting them as error bounds.

## Retaining the energy increments

[Retry costs](window/work.csv) · [Accepted step costs](slow/work.csv) ·
[Retry profiles](window/profiles.csv) · [Accepted profiles](slow/profiles.csv)

| Start and schedule | GMRES | Rejections | Sum of absolute step imbalances / gross H₂ escape | Absolute continuum residual (erg) |
| --- | ---: | ---: | ---: | ---: |
| 1042 control | 200 | 1 | 7.21e−5 | 3.43e37 |
| 1042 compensated full | 36 | 0 | 2.23e−5 | 1.69e36 |
| 1042 compensated halves | 69 | 0 | 2.96e−5 | 2.40e36 |
| 1042 compensated quarters | 119 | 0 | 8.70e−5 | 1.18e38 |
| 1048 control | 185 | 0 | 9.02e−6 | 2.26e37 |
| 1048 compensated full | 26 | 0 | 3.33e−5 | 9.06e35 |

The trial across 1043–1044 accepts the original full proposal. On
the identical accepted half steps it takes 69 linear iterations versus
77 excluding the discarded proposal. Restarting after the first half
reproduces the final checkpoint. At 1049 the Newton iteration count
drops from 44 to 8 at exactly the same duration. All four corrections
succeed. Each solver performs six H₂ transfers. Compilation and
concurrent jobs preclude a wall-time speedup estimate from these runs.

At the same accepted clocks for both experiments, the largest
temperature changes are 8.76e−11 and 9.10e−11 K or less. Absolute
H₂ fraction changes are below 5.4e−15. The total energy imbalance
still increases at 1049, from 9.46e33 to 3.49e34 erg. The continuum
residual and the total ledger are different diagnostics. Neither
bounds the physical error of an individual radiation group.

Changing the actual timestep has a much larger effect. On the first
interval, comparing one to two and two to four equal parts reduces
the maximum temperature difference from 0.04535 to 0.01109 K and
the absolute H₂ change from 2.11e−6 to 3.43e−7. The IR flux difference
divided by the coarser peak only moves from 1.603e−4 at face 33 to
1.396e−4 at face 32. The corresponding relative difference in the
angular history grows from 4.30e−6 to 5.10e−6. The four-part ledger
also worsens. Treat higher precision as a promising way to avoid
wasted iterations. Keep the existing checks, the incident CMB and
the independent angular refinement work. These short trials cannot
validate a new production default or a longer physical trajectory.

## Reproduction

Use the verification checkout containing the
[replay checks](../../../../../../../../test/check_hot_precision.py)
and [single-step experiment](../../../../../../../../test/compensated_single.jl).
The [run slices and offline outputs](checks.tar.xz) include the
original solver source, manifests, boundaries, stage logs and exact
states. The copied Explorer frames are for replay. The slices lack
the writer metadata needed for managed continuation.

From the verification root, with Python 3.12.7 and HDF5 tools installed,
regenerate all tables from the saved data.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/retry
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/checks.tar.xz" -C "$w"
python3 -B test/check_hot_precision.py "$w" "$w/check"
for result in window slow; do
    for f in work profiles radiation exposure audit; do
        cmp "$d/$result/$f.csv" "$w/check/$result/$f.csv"
    done
done
```

To repeat the steps using Julia 1.12.6, follow the
[environment instructions](../../matched.md#reproduce) and set
LIT to the verified H₂ and CIA tables. Use precompiled clean solver
checkouts J at `c65077b53d199de2a43b4af495bbd7a31755e6ea`
and H at `1796675b8337e5604bc442cef8bc46da78a5180b`.
Use a new directory and leave the managed calculation untouched.
The initial files in each case are the original checkpoints. The
precision experiment creates a separate checkpoint with identical
represented energy and additional storage.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
u=$(mktemp -d)
flags=(--startup-file=no --compiled-modules=existing -t1)
for result in window slow; do
    x="$u/$result"
    mkdir "$x"
    cp -R "$w/$result/cloud" "$x/cloud"
    if [[ "$result" == window ]]; then
        step=1042
        method=compensated_exchange
    else
        step=1048
        method=compensated_single
    fi
    julia --project="$J" "${flags[@]}" test/hot_recovery.jl "$LIT" "$x/cloud" "$x/control" "$step"
    julia --project="$H" "${flags[@]}" "test/$method.jl" "$LIT" "$x/cloud" "$x/precision" "$step"
done
python3 -B test/check_hot_precision.py "$u" "$u/check"
diff -r "$w/check" "$u/check"
```
