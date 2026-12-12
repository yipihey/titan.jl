# Cost of H₂ transfer on the first cloud

On the 100-shell static correction run and 200-shell incident-field
trial, step zero has the same gas and radiation prescriptions. The
mesh differs. At each resolution the [measured operator](timings.csv)
reproduced the original populations, escaping power and closure.
The stored [digests](digests.csv) describe Float64 arrays. The 100-shell
luminosity is 0.281% above the 200-shell estimate at initialization.
This difference includes radial sampling of the initial cloud.

Use Julia 1.12.6 on arm64 with the one-thread environment and H₂
inputs in [the coupled run procedure](../../h2/evolution/README.md).
The following measurement used revision `2466542` with one untimed
100-shell evaluation to compile the operator.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/h2_timing.jl "$T" "$D/z19-cost" "$D/z19-totalflux" "$D/z19-bands-200"
```

The transfer took 3.17 and 12.64 s with workspaces of 1.99 and
3.17 MB. These are single samples with other one-thread experiments
running. At a fixed number of impact-parameter samples per shell, the
number of chords grows linearly and each chord can cross a linear
number of shells. The factor of 3.99 in time is consistent with this
quadratic cost. The iteration count and Doppler grid also affect it.

The two live `d8292f1` experiments, both using the incident field,
had physical footprints of 3.8 and 3.6 GB as reported by macOS
`vmmap -summary` about nine minutes after startup, with peaks of 4.2 GB
each. At sampling, 3.2 and 3.1 GB were reported as untagged regions.
This includes the Julia process and generated code. Attribution to a
specific subsystem requires further profiling. The workspace sizes
alone substantially understate process memory.

## Small optical depths

On the separate `science-thin-weights` branch, revision `d9cf986`
uses the existing series for w = (1−q)/τ at |τ| < 1/64. Recover
q = 1−τw and then transmission = 1−τq. This retains the old
crossover and removes two exponential calls and a division for small
depths. It covers weak gain as well as absorption. It changes rounding.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. test/test_thin_weights.jl
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. test/test_h2_transfer.jl
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/compare_h2_operator.jl "$T" "$D/z19-weights" "$D/z19-totalflux" "$D/z19-bands-200" "$D/grid-lines-100"
```

All 2155 weight checks and 221 H₂ checks passed. On the two initial
z = 19 states, [the candidate](weights.csv) took 1.33 and 5.25 s,
respectively. Allocation and workspace sizes were unchanged.
The largest sum of absolute differences in level fractions within
a shell was 2.38e−16. The relative change in escaping power was at
most 2.31e−15. A third state from the independent red cloud had a
relative change of −5.00e−15. These measurements use a new sensitivity
script because the original timing gate requires bitwise equality.
The exact gate remains intact. The speed ratio applies to transfer
on fixed inputs and cannot be used to predict the entire trajectory.

## Coupled evolution with the revised weights

Use the 100-shell static correction run as the control. For the
candidate checkout `d9cf986`, repeat the same fresh start with the
new numerical weights. The [initial state test](trajectory/initial.csv)
detects differences in H₂ populations of at most 2.23e−16 and
requires exact equality in every other field.

```sh
bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 80 --until 151503009764.2541 --out "$D/z19-fast-weights"
# Analysis checkout
julia --project=. -t1 -O0 scripts/compare_clouds.jl --vary-initial=h2_pops "$D/weights-comparison" "$D/z19-totalflux" "$D/z19-fast-weights"
```

The [26-step trajectory](trajectory/differences.csv) gives a maximum
temperature change of 3.16e−10 K between solvers. The [integrated
escaping power](trajectory/intervals.csv) changed by 1.94e−13 in
relative terms. Both variants made 78 transfers, reused 26 fields,
and took 215 Newton iterations. GMRES counts changed from 406 to
397. The [step times](trajectory/cost.csv) for steps 2–26 decreased
from 290.61 to 173.24 seconds, or 40.4%. The first step includes
compilation. The sum excludes frame construction and initialization.
Reported peak RSS and last-step allocations come from status.toml.
They are different measures and neither is a sustained memory rate.
