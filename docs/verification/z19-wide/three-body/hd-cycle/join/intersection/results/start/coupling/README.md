# H₂ transfer cost before 1,000 K

[Accepted stages](steps.csv) · [Logs and checkpoints 311 and 312](stages.tar.xz)

[Endpoint prediction and refinement](seed/README.md) recovered the full
step, reduced transfers at all three time resolutions and exposed a
systematic energy discrepancy in the fastest four-step trial.

These are the continuous Runs 95 and 96, with the same inputs as
the [startup comparison](../README.md). Both use constant IR history
on each half chord. Neither uses the [reconstructed ray trial](../../../../../../../../cloud-envelope/transport/reconstruct/README.md).
Compare equal step indices. Their clocks differ slightly, so this
is a comparison of work, not equal-time profile convergence.

Through step 312 each run performed 1,340 line transfers and accepted
498 midpoint and 506 endpoint gas solves. Linear iterations including
retries totalled 8,516 for Run 95 and 8,465 for Run 96. The increase is
already present in both runs long before the neutral HD rate join.

| Run 96, 11 steps each | H₂ transfers | Accepted gas solves | Newton iterations | GMRES | GMRES outside accepted attempts |
|---|---:|---:|---:|---:|---:|
| 219–229 | 55 | 44 | 88 | 239 | 0 |
| 302–312 | 134 | 123 | 305 | 1,151 | 0 |

The windows begin at the first crossings of log₁₀ central number density
8 and 10.5 in cm⁻³. They have equal step counts and cover different
physical durations. In the later window gas solves increased 2.80-fold,
Newton updates per gas solve rose from 2.00 to 2.48 and linear iterations
per Newton update rose from 2.72 to 3.77. The larger cost comes from
successful stages. Wall times can include pauses for other experiments.

Run 96 at step 312 has central temperature 930.04 K. The maximum local
thermal mismatch on the first line refresh was 0.00535 at the midpoint
and 0.00401 at the endpoint. The mismatch is the stage duration times
the change in shell power divided by shell mass times sound speed
squared. Both stages used six solves including three secant predictions.
The final thermal mismatches were 2.12 × 10⁻⁸ and 2.42 × 10⁻⁸.
The stored thermal zone describes the final refresh only. The logs
cannot establish which intermediate iteration could be removed. A
useful experiment is to improve the **first** held line field, retaining
both local thermal and integrated line checks after a fresh transfer.

From the verification checkout with Python 3.11+ and HDF5 tools, run

```sh
set -e
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/coupling
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c archive.sha256)
tar -xJf "$p/stages.tar.xz" -C "$work"
python3 -B test/check_hd_stages.py "$work/stages133" "$work/steps.csv"
cmp "$p/steps.csv" "$work/steps.csv"
```
