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
