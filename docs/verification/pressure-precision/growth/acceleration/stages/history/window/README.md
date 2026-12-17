# H₂ cooling history and the LW error during collapse

[Step records](results.csv) · [Source states and replay](line-window.tar.xz) · [Direct LW chemical effects](exposure/README.md)

Starting once from Run 93 step 125, use the [three-field predictor](../README.md)
with both line closure tests at 10⁻⁷. Keep all other solver settings.
Each stop is the next Run 93 clock. Each proposed duration already
equals the requested interval. The cap never shortens a step, there
are no retries and both parts of all six clocks match exactly. The
first endpoint matches the earlier independent three-field replay
by h5diff. Later reference states supply clocks only.

| Steps 126–131 | Run 93 | Replay |
| --- | ---: | ---: |
| Gas solves | 133 | 110 |
| H₂ transfers | 139 | 116 |
| Newton iterations | 349 | 295 |
| Linear iterations | 3,986 | 3,486 |
| Solver seconds excluding step 126 | 409.18 | 356.30 |
| Largest accepted H₂ coupling defect | 5.41 × 10⁻⁷ | 2.52 × 10⁻⁸ |
| Sum of absolute imbalances / total absolute boundary work | 4.02 × 10⁻⁸ | 8.44 × 10⁻⁹ |
| Signed imbalance / total absolute boundary work | +3.83 × 10⁻⁸ | −8.44 × 10⁻⁹ |
| Sum of absolute remainders / total absolute boundary work | 1.13 × 10⁻¹⁰ | 1.39 × 10⁻¹⁰ |

The remainder subtracts escaped minus held H₂ loss from each imbalance.
The fresh transfer accounts for most of the change. The remainder
gets slightly larger. Each ledger is checked against the two stage
powers and the recorded energy terms. The integrated escape changes
by −4.30 × 10⁻⁸ relative. Across all six endpoints and all shells,
the maximum fractional differences in temperature and density are
4.18 × 10⁻⁷ and 4.60 × 10⁻⁷ rounded up. Maximum absolute differences
in the H₂ and HD fractions are 1.13 × 10⁻⁸ and 5.61 × 10⁻⁹.

In every replayed step the central density determines the maximum
time error. The largest normalized LW term is 1.675 × 10⁻¹³.
The controller targets 1 and allows 1.2. This measurement concerns
temporal curvature. A small term can still be expensive within a
nonlinear iteration. The improved work counts came from changing
the H₂ line iteration with the LW tolerance held fixed.

The replay uses a fresh Newton workspace for each call and keeps
the physical and controller histories. Its first step includes
compilation. Including that step the respective solver times were
501.00 and 497.14 s. Total replay process time was 514.46 s with
peak RSS 3.23 GB. Concurrent load varied. The 12.5% reduction in
linear iterations is a more reproducible measure. This short trial
changes both predictor and line tolerance. The [separate one-step
tests](../README.md) isolate those choices. Tests through changing
optical depths, dissociation and retries remain necessary before
adopting the method in a continuous run.

## Reproduce

Use the [same environment and table inputs](../README.md), an empty
work directory and J at 5cca66b4375fc5eb9ce5d0da346754240602c9fc.
The saved results can be checked without launching Julia. Elapsed
seconds will vary on a fresh replay.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
d=docs/verification/pressure-precision/growth/acceleration/stages/history/window
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/line-window.tar.xz" -C "$work"
r="$work/line-window"
audit=(python3 -B test/check_line_window.py "$r/source" "$r/window.sha256")
"${audit[@]}" "$r/3x10" 125 131 3x10 | cmp - "$d/results.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" \
    test/line_history_window.jl "$r/source" "$LIT" "$r/window.sha256" "$work/repeat" 125 131 3x10
"${audit[@]}" "$work/repeat" 125 131 3x10 > "$work/repeat.csv"
```
