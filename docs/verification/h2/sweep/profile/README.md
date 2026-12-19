# Reuse the thin limit across a velocity profile

This change affects only the iteration sweeps. For each transition
the continuum depth c is fixed. The profile ϕ is nonnegative and
the segment length ds is positive, so the extrema of α(ϕ ds) + c
are bounded by c and α(max(ϕ) ds) + c for either sign of α.
Both endpoints must pass the existing Float64 test |depth| ≤ 2⁻⁵⁴.
The bin loop and bound use the same multiplication order. In this
interval the existing weights return exactly (1, 1, ½). The shared
test removes repeated decisions. Each bin still contributes its own
emissivity, opacity, intensity and moments. The final sweep retains
the original per-bin weights and signed line excess calculation.

## Measurements

Each row gives the median of four complete H₂ solves per version,
after warmup and alternating the execution order. Time saved is
one minus the ratio of medians. These are single-thread measurements
on a shared laptop. The ongoing runs retain their original solvers.

| Input | Zones | Bins | Original (s) | Revised (s) | Time saved |
|---|---:|---:|---:|---:|---:|
| Run 46 step 230 | 100 | 83 | 1.426 | 1.337 | 6.2% |
| Run 47 step 32 | 200 | 71 | 4.896 | 4.579 | 6.5% |
| Run 49 step 17 | 200 | 71 | 5.105 | 4.725 | 7.4% |

Each [pair](timings.csv) used the same number of allocated bytes,
231 transitions and three iterations. Every comparison required
bitwise equality of all [nine arrays](fields.csv) and agreement
with the populations saved by the simulation. This covers only these
states and this discretization. Total simulation cost also includes
the surrounding coupled solve. Denser, optically thick gas may see
less benefit.

An earlier trial using z19-spectral-hydrogen-edge step 227 failed the
archived population check in the reference solver. That run used an
older physics revision. Replaying step 227 with its
original solver at 349cdf1a34370a21b34b27fe2aac8e9f7bf16b93
reproduced all 6,300 populations exactly. The cross-version change
has yet to be isolated and is excluded from these measurements.
Use scripts/check_cloud_populations.jl with the original project and
arguments TABLES RUN PREFIX 227 to repeat this check. Generate PREFIX
using scripts/cloud_prefix.py with step 227 and --extend.

## Reproduce

Use Julia 1.12.6 with the pinned manifest. BASE is a clean checkout
of f88990ef899d7d68bc3b3cdea4d613c3a2f61d34. TABLES is the literature
root containing the line and collision-induced continuum inputs.
CLOUD, CONTROL and FIT point to z19-spectral-cia, red-20k-cia and
red-fit-cia respectively. OUT must be a new path. The timing driver
originally registered the continuum tables directly. This is now
shared with checkpoint export via CIAInputs.prepare.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan test h2
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. \
  scripts/compare_h2_sweeps.jl "$BASE" "$TABLES" "$OUT" 4 \
  "$CLOUD" 230 "$CONTROL" 32 "$FIT" 17
cmp "$OUT/fields.csv" docs/verification/h2/sweep/profile/fields.csv
```

The final digest comparison requires the exact archived checkpoints.
For fresh simulations the driver still enforces the within-pair checks.
