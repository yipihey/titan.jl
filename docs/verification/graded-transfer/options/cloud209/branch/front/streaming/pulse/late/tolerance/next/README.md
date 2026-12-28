# Step growth during dissociation in shell 121

Keep the one-proposal growth limit introduced in 5f5e48ea. After an
error rejection, a successful retry can have a small enough curvature
estimate to suggest immediately growing the next step. During rapid
heating the curvature is itself increasing. Run 110 on f441d875
rejected eight successive proposals at steps 5109–5116. The first seven
were limited on acceptance by temperature in shell 121. The next was
limited by optical energy in shell 163. Another sequence of eight
error rejections occurred at 5292–5299 as the front reached shell 122.

The [offline cap](hold.jl) restricts only the proposal after a step
with an error rejection to at most that accepted duration. It reconstructs
the previous rejection count from disk so it also works after a reload.
The integrated controller can apply the same constraint directly when
selecting the next proposal. This replay isolates the effect on the old
solver. It does not test all changes on the newer branch.

## Results

All paths start at Run 110 checkpoint 5091 and advance 1460795.4715742127 s
(4.06e−8 initial free-fall times) to the same output clock inside step
5118. Each final step reproduced exactly from its penultimate checkpoint.
The reference uses archived steps through 5117. The other paths use
fresh single-worker processes. [Wall seconds](cost.csv) include varying
machine load and compilation within solver calls. [Transfer counts](work.csv)
include retries and exclude the final restart checks.

| Path | Accepted | Error retries | H₂ transfers | Solver s | Final ΔT (K) | Final relative ΔH₂ |
|---|---:|---:|---:|---:|---:|---:|
| reference | 27 | 8 | 149 | 3180 | +0.874 | −0.176% |
| hold | 26 | 3 | 120 | 2502 | +1.115 | −0.224% |
| trial (4× tolerance) | 16 | 5 | 90 | 2032 | +3.879 | −0.776% |
| tight (¼ tolerance) | 52 | 5 | 234 | 4678 | — | — |

Endpoint differences use the tight result of 5032.774 K and H₂ nuclei
fraction 0.0002344412 in shell 121, with no interpolation. Compare
[accepted clocks](accepted.csv) and [piecewise linear histories](tight-errors.csv)
using the [previous study's definitions](../README.md). The maximum
absolute H₂ difference at accepted clocks divided by the tight peak
is 0.0214% for both reference and hold. The remaining molecular fraction
is small enough that this statistic understates the fractional endpoint
difference. The tight replay is a numerical comparator, not an exact solution.
The window covers the onset of the optical pulse and ends before its peak
in timestep cost. Keep testing later radiation transport before relaxing
the global tolerance.

## Reproduction

Use the parent study environment and the archived solver. The check
reads the original Run 110 CSV and checkpoints along with replay outputs.
The trial and hold run independently.

    u="$d/late/tolerance/next"
    mkdir -p "$OUT/results"
    for mode in trial reference tight; do
        julia --project="$QT" --startup-file=no --compiled-modules=existing "$u/replay.jl" "$LIT" "$B" "$OUT/$mode" "$mode" || exit 1
    done
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$u/hold.jl" "$LIT" "$B" "$OUT/hold"
    PYTHONPATH=scripts python3 -B "$u/analyze.py" "$B" "$OUT" "$OUT/results"
