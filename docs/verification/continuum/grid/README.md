# Early spatial sensitivity at z = 19

At `d8292f1` run two fresh clouds with the same defaults, data,
compiler options and physical stop time. These tests use the velocity
and group-edge terms with the **zero initial flux** retained for this
pair. See the [first-step test](../README.md) for its limitations.
The one-dynamical-time trial uses a different initialization and
surface boundary. Keep its history separate.

Use the [one-thread Julia environment](../freefall/README.md).
For each run only the zone count and output directory change.

```sh
for n in 100 200
do
    PATH="$worker_dir:$PATH" bin/titan run z19 --nz "$n" --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 80 --until 151503009764.2541 --out "$D/z19-bands-$n"
done
# Use the analysis checkout
julia --project=. -t1 -O0 scripts/h2_interval.jl "$D/grid" "$D/z19-bands-100" "$D/z19-bands-200"
```

[100-shell hashes](z19-bands-100.sha256) and [200-shell hashes](z19-bands-200.sha256)
identify the stored artifacts. They verify retained files. HDF5 container
metadata and absolute paths in provenance can differ on a repeat run.
Compare decoded states and scientific quantities across realizations.

| At 151503009764.2541 s | 100 shells | 200 shells |
|---|---:|---:|
| Central gas temperature (K) | 174.77753524 | 174.77753504 |
| Integrated H₂ energy escaping (erg) | 8.04109e43 | 8.01859e43 |
| Change in internal energy (erg) | −1.24316e46 | −1.15315e46 |
| Signed ledger error / escaping H₂ energy | 4.335e−5 | 4.571e−6 |
| Time in accepted steps 2–26 (s) | 291.90 | 1071.68 |
| Last-step cumulative allocations (MB) | 131.4 | 594.8 |
| Process peak RSS (GB) | 6.31 | 6.21 |

The [energy reduction](intervals.csv) and [incremental residuals](increments.csv)
combine the shell states at high precision. The integrated H₂ energy
differs by 0.281% of the fine value. The change in gas internal
energy differs by 7.81%. No single late value certifies convergence.

The [radial comparison](profiles.csv) integrates absolute differences
of piecewise constant fields on the union of the two grids. Gas loss
from H₂ differs by 13.14% of the finer volume integral of absolute
loss at step zero and 13.14% at step 26. Density differs by 11.80%
at the endpoint. The largest discrepancy in integrated gas loss
inside a sphere occurs at 3.7853e19 cm, approximately 12.27 pc.
See [the comparison procedure](../../h2/evolution/grid/README.md).
The differences include reconstruction from distinct sampled profiles
and shell averages of the same physical input. They do not isolate
the order of accuracy of a timestepping method.

The [attenuation check](../sightlines/README.md) matched all 64,800
opacity and depth samples in the fine run. Its conservative bound on
direct dipole attenuation was below 2.92e−6. A second check of the
faster 100-shell transfer run matched 32,400 samples. Both are in
[the time series](depths.csv) and [group table](groups.csv).

## Locating the initial sampling error

To vary the outer spacing independently of shell count, keep the
central sphere and set its radius to

    r₁(n,m) = R (r₁,standard / R)^((n−1)/(m−1)).

With n shells this yields the same n outer interfaces as the full
m-shell grid, up to floating-point rounding. The innermost m−n+1
shells are represented by a single central sphere in the smaller
grid. Reconstruct each state from the original digitized data. Solve
the H₂ populations and transfer again for every grid. No evolved
state is remapped.

Run the analysis script with the project at `d8292f1` and its pinned
manifest, using the same one-thread options as the reference runs.
It verifies the complete step-zero states and Float32 H₂ loss profiles
of both saved controls before publishing [the comparisons](sampling.csv).

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$solver" scripts/cloud_sampling.jl "$T" "$D/sample-outer" "$D/z19-bands-100" "$D/z19-bands-200"
```

| Shell count | Outer spacing matches | Reference | H₂ loss profile difference | Escaping power difference |
|---:|---:|---:|---:|---:|
| 100 | 100 | 200 | 13.14% | +0.281% |
| 100 | 200 | 200 | < 2e−15 | +2.23e−16 or less |
| 200 | 200 | 400 | 7.35% | −0.129% |
| 100 | 400 | 400 | < 2e−15 | +2.23e−16 or less |

Values in scientific notation are dimensionless fractions. At step
zero, changing only the sampling of the uniform interior has little
effect on the recorded gas loss. The larger differences come from
sampling the outer cloud. This result tests the reconstructed initial
conditions only. Sampling the full 400-shell case at the centre
requires a first shell extending to 1.704e17 cm on the 100-shell grid.
Such a grid cannot represent later infall at stellar radii.
