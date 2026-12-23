# Corrected Metal predictor on Run 108

This experiment uses the Apple M5 Max and the same solver and GPU package
versions as the [ray benchmark](../README.md). It is confined to an
offline Julia process. The production solver and Run 108 remain unchanged.

## Coupled timestep

Starting at checkpoint 448 with an empty line cache, the Float64 control
exactly reproduced checkpoint 449. The hybrid endpoint was different.
Both trials used 14 Newton and 117 GMRES iterations, eight transfers,
the same accepted 1,408,120.0288544616 s and the same next proposal
1,345,102.1579373037 s. Both TR-BDF2 stages met the original 1e−6 line
coupling criteria. The largest absolute temperature difference was
2.04e−11 K or less, and the maximum absolute H₂ fraction difference
was 6.44e−15 or less. See step/states.csv for energy accounting.

| Warm advance | Seconds | Allocated Julia bytes |
|---|---:|---:|
| CPU | 90.17 | 1,170,874,960 |
| Hybrid | 80.24 | 1,171,012,176 |

This single measurement saved 11% of wall time. The worker normally
reuses a prior transfer. This replay reconstructed it. The transfer
benchmark timings below include separate warmups, stored in work.csv.
Neither timing measures the cost of writing outputs. Allocations exclude
persistent buffers and device memory.

## Algorithm and evidence

One GPU worker handles each ray and transition. It propagates scaled
intensities over frequency bins and both ray legs, accumulating effective
escape and external intensity moments in Float32. The host weights the
two-leg sums by annular volume in Float64. The original population solver
then updates abundances. CPU transfer iterations must meet the original
population tolerance of 1e−12. A premature stop on a GPU iteration in
the coupled driver retries the transfer on CPU. The final diagnostic
sweep is always Float64. Each of the eight hybrid transfers here used
one GPU prediction and two CPU iterations. No fallback was exercised.
A kernel failure or nonfinite result still stops this experiment.

| Snapshot | CPU s | One prediction s | GPU prediction including host work s |
|---|---:|---:|---:|
| 399 | 6.81 | 5.98 | 0.075 |
| 449 | 8.54 | 7.44 | 0.066 |
| 480 | 10.95 | 9.13 | 0.067 |
| 494 | 13.30 | 10.91 | 0.075 |

The 449 single prediction timing includes 6 ms of compilation.
Two predictions still needed two CPU iterations in these tests.
The scratch arrays use storage proportional to the square of the shell
count. The host and device each hold two transition × ray × shell
Float32 moment arrays, about 81 MB per side on this mesh. The geometry
and intensity buffers are additional. Cache storage is reused by shape,
all physical inputs are rebuilt and the process is restricted to one thread.
This memory footprint and the short test interval preclude recommending
production use yet. Test ray tiling, fallback and trajectory divergence.

## Collision-energy conditioning

fields.csv records differences from the CPU with peak absolute and
relative L1 norms. The shell column weights by volume. Net radiative
loss changed by less than 5e−17 in that weighted norm for one prediction.
Raw collision energy is sensitive to cancellation in dense gas.
collision.csv compares the worst absolute collision discrepancy per
trial using fixed populations. The 256-bit sum uses the original
downward rates and recomputes reverse rates using detailed balance.

reference.csv independently solves normalized statistical equilibrium
at the indicated CPU shell by dense linear algebra at 128 and 256 bits,
holding the radiation, gas and downward rates fixed. The shell selection
comes from the single-prediction comparison, defaulting to shell 1 on
a tie. Both precisions round to the same Float64 exchange. The closure
column compares energy sums using level differences before rounding.
This checks the local algebra only. It cannot validate the rate tables
or the accuracy of the underlying radiation field.

At 494 shell 1 the CPU direct collision diagnostic is 2.133e−6 while
the recomputed high-precision stationary balance gives 1.207e−6
erg cm⁻³ s⁻¹. Even summing the stored populations at high precision
gives 2.878e−6. The gross collision power is 2.642e10 in the same
units. Titan uses radiative net power for material cooling. This agrees
with the stationary reference to within 4e−13 fractionally at all four
selected shells. Avoid interpreting raw collision energy as an accurate
cooling diagnostic near LTE.

## Reproduction

Use Julia 1.12.6, solver aae10932 with the recorded Manifest and input
tables, and the [optional GPU project](../Project.toml) instantiated
separately. Load the original solver first to preserve its package image.
Use a new directory for each invocation. Run 107 yielded a core during
the experiments. Exclude its steps 918–921 from timing comparisons.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_LOAD_PATH="@:$gpu:@stdlib"
julia --project="$solver" --startup-file=no -t1 scripts/graded_metal_predictor.jl "$tables" "$run108" "$transfers" 449 399 480 494
julia --project="$solver" --startup-file=no -t1 scripts/graded_metal_step.jl "$tables" "$run108" "$coupled" 449
unset JULIA_LOAD_PATH
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_collision_reference.jl "$tables" "$run108" "$precision" 494,1 480,86 449,59 399,76
python3 -B -m unittest discover -s test -p test_metal_predictor_records.py
```
