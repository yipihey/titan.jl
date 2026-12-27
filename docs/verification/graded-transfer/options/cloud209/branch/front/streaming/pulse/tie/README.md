# How the optical flux transition affects the second peak

These are sensitivity experiments on the 209-zone Run 110 grid. The
[patch](half-depth.patch) multiplies the mean of the adjacent shell
optical depths by a factor only in the group 2 flux transition.
The ramp still runs from 0.1 to 1. Decreasing the argument extends
the thin prescription. Extinction, source terms, mesh and solver
tolerances are unchanged. Start at step 3629 and advance 932647.427 s
(2.592e-8 initial free-fall times) to 136594496840000 s. All four
paths reproduce their last accepted state exactly on restart.

Face 125 has two local maxima. The first stays within 0.001 solar
luminosities of 20.177 in all four [sampled histories](curves.csv).
The second responds strongly to the transition. Times are measured
from the common starting state. Peak times use accepted samples and
have finite cadence uncertainty.

| Depth factor | Steps | H₂ transfers | Second peak (solar luminosities) | Time (s) | Shift / initial free-fall time | Integrated light change |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 58 | 233 | 19.043 | 409379 | 0 | 0 |
| 1, quarter time error tolerance | 121 | 490 | 19.041 | 414193 | +1.34e-10 | see [tight comparison](tight-errors.csv) |
| 0.5 | 58 | 233 | 21.296 | 503455 | +2.61e-9 | +8.73% |
| 2 | 49 | 197 | 16.569 | 328893 | −2.24e-9 | −3.62% |

Relative to nominal, [maximum waveform differences](errors.csv) at
face 125 reach 27.30% and 15.05% of the nominal peak. Tightening time
integration alone gave 0.233% of the tighter peak. In shell 110 the
temperature discrepancies reach 21.41 and 15.07 K during the interval,
then fall to 1.94 and 0.88 K at the endpoint. In shell 111 the maximum
absolute H₂ fraction differences are 0.00165 and 0.000877. A central
temperature check alone misses the effect (less than 0.006 K change).

The reduction in work at double depth accompanies a substantial shift
in emitted light. Keep production settings unchanged. This comparison
isolates sensitivity to a closure choice. It cannot establish the
correct flux or replace spatial convergence and angular transport tests.

## Reproduction

Follow the [pulse setup](../README.md) for reference and tight.
Use absolute paths for the unmodified f441d875 checkout QT, the
experiment directory d (parent of this file's directory), verified
line tables LIT, Run 110 directory B and common output directory OUT.
Run sequentially from the integration repository root with one Julia
and one BLAS thread.

```sh
for mode in half-depth double-depth; do
    trial=$(mktemp -d)
    git -C "$QT" archive f441d875 -- src scripts data configs Project.toml | tar -x -C "$trial"
    cp "$QT/Manifest.toml" "$trial/"
    factor=0.5
    if [ "$mode" = double-depth ]; then factor=2.0; fi
    sed "s/0[.]5[*]pair/$factor*pair/" "$d/tie/half-depth.patch" | (cd "$trial" && patch -p1)
    julia --project="$trial" --startup-file=no --compiled-modules=existing \
      "$d/replay.jl" "$LIT" "$B" "$OUT/$mode" trial
    end=$(awk -F, '$1=="restart"{print $2}' "$OUT/$mode/steps.csv")
    python3 -B scripts/compare_cloud_states.py "$OUT/reference/step-3687.h5" \
      "$OUT/$mode/step-$end.h5" > "$OUT/$mode-end.csv"
done
PYTHONPATH=scripts python3 -B "$d/compare.py" --tie "$B" "$OUT" "$OUT"
```
