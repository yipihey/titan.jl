# How one cold zone affects H₂ transfer across the cloud

In the 199-zone diagnostic, shell 138 sets the narrowest thermal
line width at every [saved endpoint](grid.csv) in this interval.
Shell 135 has the next smallest width. The hottest gas stays near
1012 K and the peak face speed is constant at 2.94748 km/s.
The [subkelvin gas](../README.md) is outside the validated
physics. Use this sequence to study numerical cost only.

| Step | Minimum T (K) | Velocity bins | Gas solves | Newton | New transfers | Step wall (s) | Wall / transfer (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 83 | 51.61 | 127 | 2 | 10 | 7 | 54.2 | 7.74 |
| 98 | 3.665 | 469 | 2 | 10 | 7 | 158.6 | 22.66 |
| 118 | 0.1426 | 2367 | 2 | 8 | 3 | 349.0 | 116.33 |
| 127 | 0.1357 | 2427 | 2 | 6 | 6 | 697.7 | 116.28 |
| 128 | 0.1342 | 2439 | 2 | 6 | 3 | 345.7 | 115.24 |
| 129 | 0.1324 | 2457 | 2 | 6 | 3 | 325.0 | 108.34 |

The [step counts](work.csv) describe whole steps. Newton and gas
solves cover accepted attempts only. Linear iterations, transfer
calculations and wall time include all attempts. Wall time divided
by the number of new transfers includes other work in the solver.
It cannot isolate time inside transfer, and concurrent load varies.
At 127 one stage retry doubled the number of new transfers relative
to 128. The controller recorded six Newton iterations in both.

## Origin of the increasing grid size

For width w = √(kT / m_H) and nonzero speeds, the default common
grid in `H2Lines._grid` has

    n = ceil[(max |u| + 6 max w) / (min w / 2)]
    bins = 2n + 1

The grid spans both signs of velocity. At 128 the minimum width
is 3328 cm/s and the spacing is 1664 cm/s. From 83 to 128 the
span changes by less than one part per million while the number
of bins grows by a factor of 19.2. Every ray sees this grid.
The two Float64 work arrays I and D alone use 16 bytes per bin
per transition. For 231 transitions that is 0.47 MB at step 83
and 9.01 MB at 128. The repeated sweeps drive arithmetic cost.
The [ray support experiment](../../../../../ray-support/README.md)
uses the same spacing. It can skip frequencies with zero line
excess everywhere along one ray, but does not remove the need
to resolve a narrow line. Avoid imposing a minimum width to
hide the cold-shell instability.

The Julia diagnostic uses the archived solver on endpoint T and
face velocity with the origin closed. A separate Python check
reads the checkpoint with h5dump and verifies each extremum,
bin count, spacing and velocity extent. The grid applies to the
endpoint gas. It can differ at intermediate and rejected states.
The files give temperatures in K and velocities in cm/s.

## Diagnostic stopping point

Run 65 reached the wall budget at step 129. All 130 checkpoints
were verified. The [last eleven steps](cost.csv) advanced
6.92 × 10⁸ s in 4162 s of step time. Peak resident memory reported
by the resumed Julia process was 7.08 GB. The browser test compared
all 130 frames and found a minimum of 0.13238506 K in zone 138
at 129. The full precision value is 0.132385068 K. Convection
still removes 2.92 erg g⁻¹ s⁻¹ from that zone. Treat this as a
resolution failure and keep the checkpoints for diagnosis.

## Reproduction

Use [the pinned inputs through 118](../README.md#reproduction)
with solver S at `7dafa1ed`, one thread and a fresh output location.
FINE is the protected 199-zone run directory. The timing table
uses the original wall times, which will vary on a new run.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/199/cold/decline/hd/grid
r="$OUT/fine-stop"
python3 -B scripts/cloud_prefix.py "$FINE" 129 "$r" --extend
cat "$OUT/fine118/prefix.sha256" "$p/extension.sha256" | cmp - "$r/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$S" \
  scripts/cloud_line_grid.jl "$FINE" "$r/prefix.sha256" "$r/grid.csv" 83 129
cmp "$r/grid.csv" "$p/grid.csv"
python3 -B test/check_line_grid.py "$FINE" "$r" "$r/grid.csv" | cmp - "$p/work.csv"
python3 -B scripts/cloud_cost.py "$r" 82 98 110 118 129 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_prefix.py "$FINE" 129 "$r"
```
