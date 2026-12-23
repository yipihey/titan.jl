# Apple GPU feasibility test for Run 108

On an Apple M5 Max with 40 GPU cores, Metal 4, Julia 1.12.6,
Metal.jl 1.11.1 and KernelAbstractions.jl 0.9.45, the installed backend
reported no Float64 arithmetic. See [Metal.jl's backend guide](https://metal.juliagpu.org/stable/usage/kernelabstractions/).

Checkpoint 449 supplies the populations, radiation spectrum, gas state,
motion and geometry. Inputs use project aae10932. The CPU computes the
Doppler profiles and one reference sweep after warmup. Each GPU work
item carries a single intensity through both legs of one ray at one
transition and frequency. All 83 × 231 × 209 combinations participate.
Both implementations visit every bin including the continuum wings.
The reference uses Titan's Float64 weights. The Metal kernel uses
Float32 with a thin-depth polynomial and (1−exp(−t))/t outside it.
This comparison includes arithmetic and implementation differences.

**Scope.** Only the emergent gross intensity is computed. This is a
standalone recurrence benchmark. Neither implementation computes
the production radiation moments, level iteration, continuum excess,
conservative energy exchanges or the nonlinear step. Gross intensity
can conceal large relative errors in net exchanges. Do not extrapolate
these ratios to a full transfer or stellar trajectory.

| Measurement | Elapsed |
|---|---:|
| Single CPU reference, one warm pass | 2.734 s |
| Scaled resident GPU, five warm passes | 11.4–12.1 ms each |
| Scaled pipeline including host work and readback | 148, 26, 31 ms |

The pipeline starts with prepared profiles, scales the inputs, converts
and uploads, runs and synchronizes, reads back and restores intensity
units. Repeated outputs matched exactly. The prototype allocates
138–177 MB of host memory per pass. A production design would need
persistent buffers and reuse across line iterations. The separate
full_s measurement in measurement.txt starts with already scaled inputs.

Direct conversion lost 285,148 nonzero emergent samples. Normalization
with maximum path length, maximum profile and a fixed intensity scale
per line recovered all of them here. Each intensity unit is the maximum
of the background and upper bounds on line and continuum sources per
segment. It uses no information from the output. The summed absolute
discrepancy divided by summed reference magnitude was 2.12e−7. The
largest per-line maximum absolute discrepancy divided by that line's
peak magnitude was 2.32e−6. Some inputs still fall below the normal
Float32 range. Test a GPU predictor with Float64 verification and fallback
before considering any change to physics runs.

## Replay

Use the original tables and solver Manifest. The optional project here
pins the two direct GPU packages used in the local measurement. Use a
temporary directory for the Julia serialization file. Only deserialize
a file created locally by this command. The initial measurements used
the installed packages in an existing environment with these versions.

```sh
gpu=docs/verification/graded-transfer/cloud209/metal
julia --project="$gpu" -t1 -e 'using Pkg; Pkg.instantiate()'
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_ray_input.jl "$tables" "$run108" 449 "$tmp/field.bin"
julia --project="$gpu" --startup-file=no -t1 scripts/graded_ray_metal.jl "$tmp/field.bin"
```

Run 108 continued on CPU throughout. Exclude Run 107 steps 914–916
from timing comparisons because its worker yielded a core for these tests.
