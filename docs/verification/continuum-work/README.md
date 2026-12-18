# Where does Run 99 spend its linear iterations?

The [earlier gas correction](../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495/README.md)
also reduces work at a second cluster of retries. Over steps 1552–1556
it saves **75 of 318 iterations** compared with the accepted stages
alone, at the same timesteps. A larger apparent gain includes work on
discarded attempts. The solver change remains experimental because
the energy and flux tests below give mixed results.

[Checkpoints and stage records](replays.tar.xz) · [Checksums](inputs.sha256) ·
[Step accounting](linear.csv) · [Trial costs](work.csv) · [Corrections](passes.csv)

## Five steps, two ways to count work

Begin with the unmodified Run 99 checkpoint at 1551. All trajectories
advance 21,587.547335 s to the same two-part clock. The managed solver
used one local correction per candidate. The trial can recompute the
residual and make one more correction inside the original Newton update
limit. It keeps the checks on gas energy, all radiation groups, H₂
transfer, convection and time accuracy. Neither the physical inputs
nor any tolerances change.

| Managed step | Accepted Δt (s) | GMRES in accepted stages | GMRES outside them |
|---:|---:|---:|---:|
| 1552 | 7077.88 | 87 | 155 |
| 1553 | 3538.94 | 59 | 148 |
| 1554 | 3538.94 | 52 | 0 |
| 1555 | 4246.73 | 63 | 0 |
| 1556 | 3185.05 | 57 | 152 |

The three steps with extra work each had one Newton retry. The
difference between total and accepted-stage counts can include repeated
endpoint attempts. It cannot distinguish individual causes of rejection.
See the [earlier full call trace](../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495/stages.csv)
for that distinction.

| Schedule | Steps | Newton in accepted attempts | All GMRES | Retries | Max time estimate | Wall (s) |
|---|---:|---:|---:|---:|---:|---:|
| Managed | 5 | 58 | 773 | 3 | 0.05065 | 336.2 |
| Match each clock | 5 | 44 | 243 | 0 | 0.05065 | 220.6 |
| Adaptive | 2 | 28 | 157 | 0 | 0.19855 | 161.3 |
| Halve adaptive steps | 4 | 43 | 235 | 0 | 0.05065 | 218.3 |
| Quarter adaptive steps | 8 | 65 | 349 | 0 | 0.01532 | 288.6 |

The matched schedule specifies every accepted time in advance. Capping
a proposal can avoid a failed attempt even without a solver improvement.
The 23.6% saving compares 243 with 318. The adaptive replay accepted
the original 14,155.77 s proposal on the first attempt, then cut the
next proposal to land on the final clock. Its 79.7% reduction against
773 counts the different step sequence and retries. This is a selected
difficult interval. The managed solver was warm. Each trial includes
75.6–76.7 s of compilation and peaks at 3.21–3.32 GB RSS. All used
one Julia worker with single-threaded BLAS.

In the adaptive replay, 19 of 20 second corrections including IR reduced
the maximum gas error, and 8 brought it within tolerance. None of 12
second corrections on the fallback path excluding IR passed the gas
test. The fallback is tried only after a failure, so those counts do
not establish that it is redundant. [Installed corrections](effort.csv)
include first-pass successes. These are not extra line transfers.

## Accuracy and energy

At all five [matched clocks](matched.csv), maximum absolute differences
are 1.31e−10 K in temperature and 1.18e−14 in H₂ fraction. Comparing
the adaptive endpoint with the managed endpoint gives 0.0524 K,
3.41e−6 in H₂ fraction and 5.64 cm/s in radial velocity. Restarting
the four-step path from its penultimate checkpoint in a fresh solver
workspace reproduces every final dataset and attribute. The two
independent trials with the same first step also agree under h5diff.

| [Endpoint differences](profiles.csv) | Temperature (K) | H₂ fraction | Velocity (cm/s) | [Mean IR flux](flux_refinement.csv) (erg cm⁻² s⁻¹) |
|---|---:|---:|---:|---:|
| Two to four steps | 0.04701 | 3.074e−6 | 5.088 | 19,721 |
| Four to eight steps | 0.01183 | 7.758e−7 | 1.296 | 35,337 |

The gas differences fall by nearly four on halving Δt. The maximum
flux difference grows from 3.15e−5 to 5.65e−5 of the finer peak.
It occurs at face 33, radius 4.85139e12 cm. This is the time average
of the comoving IR moment, excluding advection and pressure work.
The endpoint flux difference grows there too. See also the
[adaptive versus matched fluxes](peak.csv). The [face 33 analysis](face/README.md)
attributes most of this change to the last adjustment of the angular
history and checks the CMB boundary. These comparisons do not prove convergence.

| Sum of absolute step imbalances (10³⁵ erg) | Reported | Wider gas storage |
|---|---:|---:|
| Managed | 1.592 | 1.893 |
| Matched | 1.950 | 2.266 |
| Adaptive | 0.274 | 0.341 |
| Four steps | 1.499 | 1.654 |
| Eight steps | 2.331 | 4.254 |

Recompute the [stored gas energy change](storage.csv) at 128 and 192
bits with the original populations. The resulting corrections agree
after rounding to Float64. The [totals](storage_totals.csv) leave all
other ledger terms and the evolution unchanged. At matched times the
increase persists at 19.7%. The adaptive total combines fewer steps
and a different trajectory. Absolute sums need not decrease with more
steps. The reported totals range from 6.43e−7 to 5.47e−6 of the
integrated escaping H₂ energy. This normalization supplies scale only.

## Lyman–Werner sensitivity

The [fixed-state estimates](lw.csv) use the local forward dissociation
rate. For each interval take the larger shielded rate at its endpoints
in each shell, multiply by Δt, then take the maximum over shells.
Summing those values for the managed steps gives 2.10e−16 within the
shielding fit's temperature range, and 0.00256 if hot extrapolations
are included. The peak endpoint exposure at step 1556 occurs at
61,560 K in shell 14. Twenty-one shells exceed 10,000 K. These
estimates can miss a peak between samples and do not evolve the gas
or account for reverse production. They cannot justify a universal
accuracy limit or establish the validity of shielding in hot material.

## Explorer check

Select Run 99, open Steps, pin 1551 and move to 1556. The interval
must show 455 of 773 GMRES iterations outside accepted stages (58.9%),
with a peak of 155 at step 1552. The percentage and peak require
complete records. A zero denominator leaves the percentage blank.
Ties use the first step. The interval CSV stores the fraction from
zero to one and uses absolute step numbers.

The replay test exercises 375 and 1300 pixel Steps layouts and 375
and 1280 pixel continuum layouts in Chromium. It compares counts
and exported data with the original solver records. On a simulated
phone, selecting a frame without an accepted budget previously moved
the step chart up by 199.25 CSS pixels. The fixed grid of readings and
persistent definition keep the chart stationary. Tests check every
budget frame and 40 continuum values per layout. A separate check
against the live local service recovered the same interval and peak.

## Reproduction

Use Bash at the verification root with Python 3.12, h5dump, h5diff
and Node with Playwright and Chromium available. The browser test
serves a temporary local copy of the archived slice. It does not
publish data or need the live explorer.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/continuum-work
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/replays.tar.xz" -C "$w"
python3 -B test/check_precision_work.py "$w" "$w/audit" 1551 1556
for x in "$w/audit/"*.csv; do cmp "$x" "$d/${x##*/}"; done
python3 -B test/explorer_step_slice.py "$w/window"
```

The archive contains the managed Run 99 window at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`. For regeneration set N
to a clean instantiated solver checkout at
`0db9254212b418d7c7093a24365c0016fb078801` and LIT to the v1 table
directory. Only ThermalClosure.jl differs under src. Use Julia 1.12.6.
The observer verifies the source hash and records second proposals
in memory. Timing and allocation counters will differ.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
cmp "$N/Manifest.toml" "$w/window/Manifest.toml"
jl=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
r="$w/new"
mkdir "$r"
ln -s "$w/window" "$r/window"
for mode in adaptive matched; do
    "${jl[@]}" test/precision_defect.jl --observe "--$mode" "$LIT" "$r/window" "$r/$mode" 1551 1556
done
for n in 2 4; do
    "${jl[@]}" test/precision_defect.jl --observe --refine "$LIT" "$r/window" "$r/grid$n" 1551 1556 "$n"
done
"${jl[@]}" -O1 test/precision_storage.jl --refine "$LIT" "$r" "$r/storage" 1551 1556
python3 -B test/check_precision_work.py "$r" "$r/audit" 1551 1556
for x in "$r/audit/"*.csv; do
    if [[ ${x##*/} != work.csv ]]; then cmp "$x" "$d/${x##*/}"; fi
done
for folder in adaptive matched grid2 grid4 grid2/restart; do
    for x in "$r/$folder/"trial-*.h5; do h5diff -q "$x" "$w/$folder/${x##*/}"; done
done
```
