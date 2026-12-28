# Opaque core transfer during the shell 122 radiation pulse

From Run 110 step 5300, the timestep limit moves from temperature in
shell 122 to optical energy in shell 162. At 5318–5324 the IR group
limits steps in shells 159–160. The optical group takes over again.
All three paths stop inside archived step 5330, after 142438.1111 s
(3.96e−9 of the initial free-fall time).

| Method | Steps | H₂ transfers | GMRES | Solver seconds |
|---|---:|---:|---:|---:|
| Full, archived tolerance | 30 | 126 | 1726 | 2505 |
| Screened, archived tolerance | 30 | 126 | 1727 | 1396 |
| Screened, fourfold tolerance | 13 | 53 | 904 | 678 |

The [reference](work.csv) uses archived steps through 5329 plus a
fresh final step. Both experiments use the archived solver f441d875
with only the [formal transfer adapter](../adapter.jl) from this checkout
and the specified timestep tolerance. The [screen](../README.md)
preserves angular quadrature. Final steps reproduced exactly on reload.
[Solver times](cost.csv) include compilation inside the calls. Different
machine loads and the archived prefix limit timing precision.

At unchanged tolerance the maximum absolute [endpoint difference](profiles.csv)
divided by the reference peak is below 5e−13 for each of eight fields.
For the larger tolerance, the maximum difference in optical luminosity
at shell 162 is 0.083% of peak at [trial clocks](accepted.csv), rising
to 0.317% when [linearly interpolating both histories](errors.csv).
The archived solution itself has time discretization error. The
larger tolerance changes the solution more than screening here.

Both trial ALI logs include the final restart verification. The first
has 96 one-iteration and 35 three-iteration solves. The second has 42
and 16 respectively. Reference iteration counts are unavailable.
The Ng update in upstream f9823f8d runs after a third unconverged
iteration. None of these trial calls could benefit. This finding
does not evaluate upstream's separate outer coupling changes.

## Reproduction

Use the [parent environment](../README.md) with one Julia and BLAS
thread and a fresh output directory. The adapter isolates transfer
from solver revision changes. The solver configuration switch itself
is covered separately by test/test_h2_reuse.jl.

    u="$o/pulse"
    mkdir -p "$OUT/results"
    for mode in opaque reference loose; do
        julia --project="$QT" --startup-file=no --compiled-modules=existing "$u/replay.jl" "$LIT" "$B" "$OUT/$mode" "$mode" || exit 1
    done
    PYTHONPATH=scripts python3 -B "$u/analyze.py" "$B" "$OUT" "$OUT/results"
