# Solver work after the turbulent stop

Once both calculations report zero turbulent speed at face 20,
Run 100 still spends **43% of its GMRES iterations outside the retained
stages**. The accelerated trial has no such iterations during this
window. Resolving the stop is important for heat transport. It cannot
by itself explain the continuing difference in cost.

[Work and energy](warm.csv) · [Peak differences](peaks.csv) ·
[All samples](alignment.csv.xz) · [Step ledgers](ledgers.tar.xz)

## Compare the same physical interval

Start at trial 1489 and end at Run 100 step 1629, a span of
213,355.57 s. The [previous analysis](../../README.md) describes the
solver revisions, common initial checkpoint at step 1454 and fixed
101-shell grid. There is no new restart at the beginning of this
comparison. These two paths already differ at the first time sample.

| Whole steps | Steps | GMRES | Outside retained stages | Newton retries | H₂ transfers | Physical time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Run 100 covering | 43 | 5,721 | 2,455 | 14 | 231 | 214,461 |
| Trial covering | 7 | 722 | 0 | 0 | 35 | 239,459 |
| Run 100 contained | 42 | 5,662 | 2,455 | 14 | 226 | 210,372 |
| Trial contained | 6 | 583 | 0 | 0 | 30 | 198,363 |

A covering step can include time outside the interval. A contained
step fits entirely inside. Neither count prorates a failed solve.
The comparison is sensitive to this choice because trial step 1496
ends 26,103 s after the common interval. Run 100 step 1587 starts
1,105 s early. Neither run rejected an attempt for its time-error
estimate here. Elapsed times include pauses. Use the counts for
comparing work.
The [longer comparison](through1670/README.md) follows the
reference through step 1670 and verifies two live Run 102 updates.

The covering absolute step imbalance divided by the sum of absolute
energy change, boundary work and net sources was 1.19 × 10⁻⁶ for
Run 100 and 1.94 × 10⁻⁷ for the trial. The absolute difference
between escaping and held H₂ energies relative to escape increased
from 4.53 × 10⁻¹¹ to 1.34 × 10⁻⁹. Neither check determines local
radiation accuracy.

Run 100 step 1629 illustrates the accounting. The log reports
389 GMRES iterations, with 47 and 29 in the retained midpoint and
endpoint. This leaves 313 outside those stages. The two Newton retries
and the accepted time-error estimate of 0.00675 refer to different
attempts. The latter gives no error estimate for either rejected
proposal. Counts alone cannot isolate a failed residual row.
The [step 1629 replay](retry/README.md) identifies the failing
post-Newton gas check and tests the atomic line correction at the
same saved state.

## Interpolation and disagreement

Across 50 distinct output times, the peak absolute temperature
difference was 1.865 K in shell 22. At the same time and shell,
adding the preceding or following third sample for quadratic
interpolation gives 0.751 or 0.494 K. At saved trial times the peak
over all shells was 1.067 K. The largest absolute central difference
over all samples was 0.885 K.

The corresponding peak difference in the H₂ fraction was 0.000231
in shell 23. Both quadratic checks give about 0.000109 at that
location, and the peak at saved trial times was 0.000121. These
checks retain a measurable chemistry difference. The maximum radial
velocity difference was 1,137 cm/s and the peak turbulent speed
difference was 51 cm/s. The comparison does not select an exact
trajectory or isolate the effect of any one solver edit.

## Reproduce

Use Python 3.12 and the tools from the [earlier replay](../../README.md#reproduce).
The tracked ledgers are enough to reproduce the work table.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/after
w=$(mktemp -d)
tar -xJf "$d/ledgers.tar.xz" -C "$w"
python3 -B test/check_trial_window.py "$w/compare" "$w/counts" 1489 --ledgers
cmp "$d/warm.csv" "$w/counts/warm.csv"
```

Use ARCHIVE from the previous replay and EXTRA for the local
`crossing-240/after.tar.zst` with SHA-256
`9b510dccf70f99a55ecb5a51fc4e6735ab3351a8b308e2b9f67f10b6387b805e`.
This 8,644,136-byte extension holds only the 46 additional
checkpoints. The commands below omit the older ledgers and browser
exports. They preserve the comparison inputs and solver metadata.

```sh
zstd -dc "$ARCHIVE" | tar -xf - -C "$w" --exclude '*/export' --exclude '*/pin'
zstd -dc "$EXTRA" | tar -xkf - -C "$w"
python3 -B test/check_trial_window.py "$w/compare" "$w/check" 1489
for name in warm peaks; do cmp "$d/$name.csv" "$w/check/$name.csv"; done
xz -dc "$d/alignment.csv.xz" | cmp - "$w/check/alignment.csv"
```

Alternatively, regenerate the inputs from the original managed runs.

```sh
python3 -B test/check_managed_trial.py capture "$RUN100" "$TRIAL" 1629 1496 "$w/new"
python3 -B test/check_trial_window.py "$w/new" "$w/recomputed" 1489
```
