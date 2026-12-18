# Run 100 through step 1670 and the Run 102 continuation

Run 100 completed its assigned wall time at step 1670 with central
temperature 83,730 K, candidate surface mass 0.02180 M☉ and zero
reported nuclear luminosity. It remains in early accretion.
Run 102 is a separate solver experiment descended from the verified
Run 100 checkpoint at step 1454. Its two clocks at that join and
every HDF5 attribute and dataset agree. The [earlier comparison](../../../../../README.md)
lists the seven changed solver source files. No Run 102 state was
copied back into Run 100.

[Work counts](warm.csv) · [Largest differences](peaks.csv) ·
[At step 1670](overlap.csv) · [Mobile observations](mobile.jsonl) ·
[Step ledgers](ledgers.tar.xz)

## Work and differences at fixed age

Begin at trial 1477 to exclude the first step after process restart.
End at Run 100 step 1670. The elapsed common time is 843,358 s.
Compare whole steps straddling this interval and the stricter set
fully contained inside. Run 100 took 153 covering steps with 47 Newton
retries. The trial took 29 with two time-error rejections. This is
an interval selected during repeated coupling failures. Its cost
ratio cannot be extrapolated to stellar evolution.

| Solver | Steps charged | GMRES | Outside retained stages | H₂ transfers |
| --- | --- | ---: | ---: | ---: |
| Run 100 | Covering | 20,342 | 7,667 | 811 |
| Run 102 | Covering | 2,735 | 199 | 157 |
| Run 100 | Contained | 20,095 | 7,507 | 806 |
| Run 102 | Contained | 2,648 | 199 | 152 |

For covering steps, absolute energy imbalance divided by the sum of
absolute energy change, flux work and sources decreased from
1.02 × 10⁻⁶ to 2.18 × 10⁻⁷. The absolute H₂ escape versus held
energy gap divided by escape increased from 5.74 × 10⁻¹¹ to
1.16 × 10⁻⁹. Peak local continuum residual relative to stored
radiation energy was 0.749 and 0.447. Both warrant further checks.
The [gravity mismatch](../retry/gravity/README.md) is common to both.

Across 182 clocks, linear interpolation gives a maximum absolute
temperature difference of 2.919 K in shell 22. At that same clock,
quadratic interpolation using the previous or following third state
gives 0.503 or 0.534 K. The largest absolute H₂ fraction difference
is 0.000292 in shell 23, with quadratic estimates 0.000181 and
0.000155. These comparisons depend on the sampling. The central
temperature at the final clock differs by 0.198 K. This last point
uses interpolation between trial 1505 and 1506, separated by
18,984 s. The [shorter replay](../retry/README.md) instead required
a saved state at the same time.

## Live restart

Run 102 resumed from its own step 1508. Steps 1509 and 1510 advanced
47,402.7 s combined, with 70 and 71 GMRES iterations, no retries and
full coupled H₂ transfer. Compilation affects the first wall time.
The second step took 29.0 s. The continuation uses the same solver B
and table directory as the earlier experiment, one Julia thread and
one BLAS thread. The verified checkpoint SHA-256 before resume was
`7f9453738c13fdd77d399917d1c53fcd890b52b68ec06df7c8ec1768a562fcfc`.

A mobile Chromium session on loopback followed the live viewer through
both updates. It initially downloaded 679,539 profile bytes. The next
two payloads used 32,239 and 32,236 bytes, reusing all previously
received profile bytes. Each new uncompressed frame has 101 shells
and 133 fields, or 53,732 bytes. The check compares browser hashes
to the published export prefix and follows the newest frame. A
separate Funnel request returned all 3,062,724 decoded bytes through
1510 unchanged. Transfer counts refer to the browser test, excluding
request headers, assets and the separate verification downloads.

The independent check below verifies the restart join, profile data,
clock, step, duration, central temperature, outer radii, gas density,
temperature, velocity and H₂ fraction. It reconstructs gravity from
the density and halo, checks the chemistry channel sum and compares
integrated H₂ divergence to the outward luminosity. It does not
independently calculate every displayed field. Exclude Run 101 step
594 from timing comparisons because it includes pauses for this audit.

## Reproduce

Python 3.12 can reproduce the work counts from the [ledgers](ledgers.tar.xz).
Use the original managed directories RUN100 and TRIAL for the
[full profile alignment](alignment.csv.xz) and frame checks. The
slices end at 1670 and 1508 regardless of later steps. The mobile
transcript also needs the next two trial checkpoints.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/after/through1670
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/ledgers.tar.xz" -C "$w"
python3 -B test/check_trial_window.py "$w/common" "$w/counts" 1477 --ledgers
cmp "$d/warm.csv" "$w/counts/warm.csv"
python3 -B test/check_managed_trial.py capture "$RUN100" "$TRIAL" 1670 1508 "$w/raw"
python3 -B test/check_trial_window.py "$w/raw" "$w/check" 1477
for f in warm peaks overlap; do cmp "$d/$f.csv" "$w/check/$f.csv"; done
xz -dc "$d/alignment.csv.xz" | cmp - "$w/check/alignment.csv"
python3 -B test/check_branch_frames.py "$RUN100" "$TRIAL" "$d/mobile.jsonl"
```

To repeat a live test on later updates use the local viewer URL including
the run selection, with Playwright and Chromium installed.

```sh
node test/explorer_cloud_live.cjs "$URL" "$TRIAL" > "$w/later.jsonl"
python3 -B test/check_branch_frames.py "$RUN100" "$TRIAL" "$w/later.jsonl"
```

The continuation command was run in the clean B checkout on a
verified copy of the trial directory ending at 1508. Running a new
replay requires a separate copy and the [original environment](../../../../../README.md).

```sh
bin/titan resume "$COPY" --h2-tables "$LIT" --existing-cache \
    --steps 360 --wall 14400 --every 1 --snap 1 --until 3.15576e14
```
