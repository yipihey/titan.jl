# What costs time near the hot core?

The [opaque profile comparison](opaque/README.md) measures the subsequent
transfer optimization at four checkpoints and on a complete coupled step.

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

## Isolate the upstream metal cache change

[Run 107 step 772](cache.csv) on 137 shells advanced 201.20955 s.
The uninterrupted steps 761–772 took 50.6–56.1 s each with zero rejections.
Replay starts with empty line caches, requiring six transfers instead of
five. Both cold and warm calls in all four processes reproduced the entire
saved state by Julia isequal, with 11 Newton and 53 GMRES iterations.

Keep the archived solver c345dfc6 and vary only the primal metal cache
capacity to isolate one change already present in main 8439758d. Retain
the archived lookup policy and derivatives. In 256 / 2048 / 2048 / 256
order, mean warm time fell from 66.25 to 53.51 s (19.2%). Inclusive
metal_ions_fixed_hhe samples fell from 4387/16753 to 1171/13434.
The nested five-field solve accounts for 4113 and 927 respectively.
H₂ transfer stayed near 9800 samples per pair and now accounts for 73%.
Sampling fractions estimate time, not cache misses. Each warm call
allocated 578,294,896 bytes cumulatively. The larger persistent cache
is allocated outside this measure. One Julia package build reached
20.3 GiB resident at a spot check. This is a compilation cost.

At steps 0 and 772 inspect /state/Y_nuc with h5dump -y -m '%.17g'.
The 14 entries with Z > 2 per shell started at 1e−30 and remained
within 6e−14 relative of that value across all shells. Positive seeds
activate the exact metal EOS. This test introduces no abundance cutoff.
One checkpoint cannot establish a full-run speedup or validate all
upstream changes. Keep the capacity and profile H₂ transfer next.

Use the archived Julia environment with one thread and the Run 107 inputs.
The following commands use a fresh output directory and a private project
copy. Keep the original package image available and build the copy once
before timing. The profiler verifies the runtime and both checkpoints.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
mkdir "$OUT/cache"
cp -R "$SRCJ"/{Project.toml,Manifest.toml,src,data} "$OUT/cache/"
sed -i.bak 's/^const _METAL_PRIMAL_CACHE_N = 256 /const _METAL_PRIMAL_CACHE_N = 2048 /' "$OUT/cache/src/eos/Equilibrium.jl"
julia --project="$OUT/cache" --startup-file=no -t1 -e 'using Titan'
for i in 1 2 3 4; do
    project="$SRCJ"
    case "$i" in 2|3) project="$OUT/cache" ;; esac
    nice -n 10 julia --project="$project" --startup-file=no --compiled-modules=existing -t1 scripts/graded_profile.jl "$LIT" "$J" "$OUT/p$i" 772
done
python3 -B scripts/graded_cache.py "$OUT"/p{1,2,3,4}
```
