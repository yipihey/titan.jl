# Warm work after the Run 100 solver comparison

The [six-step branch](../README.md) continued unchanged for 16 steps
after a fresh start from step 1460. It remains an experiment. Run 100
is the continuous reference. Both solve all groups on 101 shells.
The first resumed step took 488 s including compilation and pauses.
The [process](trial-status.toml) peaked at 6.65 GB including compilation.

## Cost over a shared interval

Start at the end of trial step 1461 and stop at Run 100 step 1511.
Use both clock words. The shared interval spans 243,620.30 s.
The [counts](warm.csv) bracket work by including only whole steps
inside this interval or charging both crossing steps in full.

| Covering steps | Run 100 | Trial |
|---|---:|---:|
| Physical seconds charged | 250,099 | 247,056 |
| Recorded wall seconds | 2,742 | 443 |
| Physical seconds per wall second | 91.2 | 557.3 |
| Accepted steps | 46 | 15 |
| Newton rejections | 13 | 0 |
| GMRES iterations including retries | 5,831 | 886 |
| H₂ transfers | 248 | 75 |
| Lower bound on repeated solves at held field | 265 | 4 |

Contained rates are 90.7 and 544.8. CPU contention can affect wall
times. Compare the counts as well. Run 100 steps 1512–1515 and Run 101
steps affected by the branch and archive tests are outside this sample.
See the [earlier accounting](../README.md) for the scope of stage counters.
Energy fraction sums absolute step imbalances divided by the sum of
absolute total energy changes, flux work and net sources. It fell from
1.09 × 10⁻⁶ to 4.17 × 10⁻⁷ for the covering steps. The sum of absolute
held minus escaped line energies divided by total absolute escape rose
from 2.29 × 10⁻¹¹ to 1.58 × 10⁻¹⁰. Peak line closure stayed below
2.12 × 10⁻¹³. The peak local radiation residual relative to stored
radiation energy still reached 0.606 on the trial.

## Physical sensitivity

The [next comparison](phase/README.md) distinguishes luminosity
changes at fixed radius from switches of photospheric face. It
also checks the sensitivity to interpolation between accepted times.

The [largest differences](peaks.csv) are signed trial minus reference.
Interpolate observables linearly at the union of both sets of clocks,
including the endpoints. These 61 knots contain the absolute maxima
of the differences of those interpolants. They cannot bound unresolved
within-step variation. Times here start at step 1461. Indices start
at one for shells and faces, with face 1 at the origin. Temperature
is in K, density in g/cm³, molecular fraction in H nuclei, velocity in
cm/s, IR flux in erg/cm²/s, photospheric luminosity in L☉ and escaped
line power in erg/s.

The largest temperature difference was +1.73 K in shell 22. The central
difference stayed within 0.246 K. The IR flux difference reached
−9.71 × 10⁴ erg/cm²/s at face 33. The [earlier refinement](../refinement/README.md)
shows why this is insufficient to certify the IR solution.
Over the [full overlap](overlap.csv) starting at step 1454,
the [gas mass gain](shells.csv) inside face 22 was 0.001149984 and
0.001149955 M☉. The trial endpoint is interpolated across a 24,358 s
step. The mass difference is smaller than the change over this bracket.

## Replay

The tracked archive retains the exact step ledgers and checkpoint digests.
Python 3.12 can recompute the counts without downloading the profiles.

```sh
set -e
d=docs/verification/accretion-cost/ionization/correction/managed/extended
w=$(mktemp -d)
export PYTHONPATH=test:scripts
tar -xJf "$d/ledgers.tar.xz" -C "$w"
python3 -B test/test_managed_trial.py
python3 -B test/check_trial_window.py "$w/compare" "$w/check" 1461 --ledgers
cmp "$w/check/warm.csv" "$d/warm.csv"
```

The full analysis archive `combined-222/compare.tar.xz` is held with
the simulation results outside Git. SHA-256 is
`390fe6c9feb3f93c4872a2ac3f079125569c2d382a55b93801e43850743e8baa`.
It contains all 110 analysis files including checkpoints and profiles.
Unpack it into a fresh directory and set FULL to its compare directory.
The complete comparison requires h5dump and h5diff.

```sh
python3 -B test/check_trial_window.py "$FULL" "$w/full" 1461
for f in warm peaks overlap shells; do cmp "$d/$f.csv" "$w/full/$f.csv"; done
```

To repeat the integration, use the parent instructions through step 1460
and set TRIAL to that managed branch. Use the same B and LIT settings.
Recorded wall times and file digests can differ on a rerun.

```sh
"$B/bin/titan" resume "$TRIAL" --h2-tables "$LIT" --existing-cache \
  --steps 16 --wall 1400 --every 1 --snap 1 --until 3.15576e14
python3 -B test/check_managed_trial.py capture "$RUN100" "$TRIAL" 1511 1476 "$w/new"
```
