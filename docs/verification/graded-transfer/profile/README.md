# What costs time near the hot core?

Run 106 step 705 advanced 595.029 s. The warm [control](reference.csv)
spent 24.28 wall seconds with zero measured compilation, 10 Newton
iterations, 33 GMRES iterations and six H₂ transfers. The profiler saw
1,856 of 3,087 samples under `advance_step!` in transfer, including 979 in population sweeps
and 867 in final sweeps. These are inclusive sample counts. The replay
starts with empty caches. The continuous solver reused the previous
endpoint once and needed five transfers, taking 21.22 s.

Replacing just the two H₂ source files in the archived project gave a
[warm step](candidate.csv) of 23.49 s, 3.25% shorter in this single
pair. The profiler attributed 1,741 of 2,984 step samples to transfer.
Both implementations reproduced the archived endpoint by Julia
`isequal` on both calls with identical timestep, iteration counts and
warm allocation totals. Machine load was uncontrolled between builds.
Use the interleaved transfer measurements below for stronger evidence
of speedup. Neither live run switched code.

## Work per transfer

Inside a shell all transitions share a Doppler profile. For a given
transition the total optical depth ranges between the continuum depth
and the depth at the largest sampled profile, even for negative line
opacity. If both magnitudes are below the existing series boundary
1/16, the population sweep can use the same polynomial across all bins.
Tiny depths give the unit tuple by rounding. This removes a decision
per bin without changing the velocity grid, rays or stopping criterion.
The final diagnostic sweep retains its original arithmetic. Applying
the specialization there too failed bitwise agreement in Jbar at
step 705. Precomputing profile products separately saved only about 1%
at this step. Neither variant is in the solver.

Mean measured seconds per complete transfer from LTE, alternating order
for four pairs after warmup. In [timings.csv](timings.csv) the comparison
script loads the **candidate** as the external module (`base_s`) so the
archived project (`trial_s`) can deserialize the original checkpoints.

| Step | Original | Candidate | Time saved |
|---:|---:|---:|---:|
|166|1.043|0.931|10.8%|
|438|1.712|1.460|14.7%|
|705|2.360|2.215|6.1%|

Iteration statistics and the bits of all [nine arrays](fields.csv)
matched in every pair. Timing depends on processor load and temperature.
These tests isolate implementation consistency. Transport discretization
still needs [independent checks](../README.md).

## Physical timestep

The [recorded peaks](peaks.csv) come from the original continuous run.
Temperature controlled steps 702–705 in shell 15, which heated from
8335 to 9264 K. H₂ in the same shell controlled steps 706–733. At steps 734–736 the peak moved to shell 16.
At 706 the normalized curvature of log(xH₂ + 0.05) reached 1.251
against a limit of 1.2. The retry reduced the interval from 588 to
412 s and the estimate to 0.572. The clock test recomputes all 75
estimates from the recorded initial, intermediate and final values.
This checks controller arithmetic. Resolving the front requires time
and spatial refinement. The [follow-up](../../collapse-clock/front/README.md)
tracks the peak through step 775 and checks the chemistry balance.
No tolerances were changed.

## Reproduction

Use the audit checkout as the working directory, SRC for the archived
471c4992 checkout with its original manifest and data, F for Run 106,
LIT for its verified table root and OUT for a fresh directory.

Allow for an initial build. The archived revision precompiles full
solver workloads. Its single-threaded candidate build took about
15 minutes, produced a 569 MiB package image and reached at least
12.5 GiB resident in the compiler process. The original cloud worker
was around 1.6 GiB resident at a separate spot check. The audit branch
uses a smaller precompile workload. Neither the image build nor Julia
startup is included in the timed calls.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
mkdir -p "$OUT/candidate"
git archive 471c4992 src Project.toml | tar -xf - -C "$OUT/candidate"
cp "$SRC/Manifest.toml" "$OUT/candidate/"
ln -s "$SRC/data" "$OUT/candidate/data"
cp src/kinetics/H2Lines.jl src/kinetics/H2Formal.jl "$OUT/candidate/src/kinetics/"
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/compare_h2_sweeps.jl "$PWD" "$LIT" "$OUT/pairs" 4 "$F" 166 "$F" 438 "$F" 705
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/graded_profile.jl "$LIT" "$F" "$OUT/control" 705
julia --project="$OUT/candidate" --startup-file=no --compiled-modules=yes scripts/graded_profile.jl "$LIT" "$F" "$OUT/test" 705
julia --project=. --startup-file=no --compiled-modules=existing test/test_h2_transfer.jl
python3 -B test/test_collapse_clock.py
```
