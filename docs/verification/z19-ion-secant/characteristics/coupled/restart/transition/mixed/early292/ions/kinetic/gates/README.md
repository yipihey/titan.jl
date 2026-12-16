# Verification of the shared molecular rates

The rate extractions in `17a8dad9` and `144286ea` preserve the existing
network. The `src` tree in `dffa362a` is identical to that in
`144286ea`. The [new hydrogen calculations](../hydrogen/README.md)
are offline experiments. No production tolerances changed.

* The smoke tests passed. All [12,613 solver checks](solver.txt) and
  [63 workflow checks](production.txt) passed, including exact managed
  continuation on both radial grids.
* **395 of 399 production checks passed.** The four D1 failures in
  `test/test_production_gates.jl` are present before and after the
  extraction. Lines 442 and 472 concern the ABN02 derivative rows,
  including the group 4 flux error of 1.10044 × 10⁻⁴ against 10⁻⁴.
  Line 526 expects four or five cancellation exceptions in the front
  and observed two. At 532 the convection-off best temperature error
  was 6.51 × 10⁻⁹ against 2 × 10⁻⁹. A difference in exception count
  alone does not establish a derivative error.
* All six [baseline reports](baseline.txt) match the corresponding
  `nkcheck` lines in [the new log](production.txt) after removing
  timings. The baseline was `a52939eb` plus the exact diff to
  `7dafa1ed`, checked byte for byte. D2 restart checks at 6 and 24
  zones through 50 steps, D3 complementarity, drag and D4 time
  convergence all passed. This does not validate the hot-core EOS.

A fresh managed [12-zone check](current/solver.csv) reached 5 × 10⁶ s
in two steps with no retries. The [relative energy imbalance](current/conservation.csv)
ended at 3.08 × 10⁻¹³. This is an analytic-cooling smoke case. The
second step took 0.726 s, allocated 69,288,784 bytes and process peak
RSS was 6,434,783,232 bytes including compilation. A previous launcher
was interrupted while waiting for precompilation, before any steps,
because its recorded source revision was stale. Its directory was
kept separate. The fresh test used the existing compilation cache.

## Reproduction

Use Julia 1.12.6 and the verification checkout's
`docs/verification/abn02-manifest.toml` as `Manifest.toml` in a fresh
solver checkout at `dffa362a`. Use the [parent setup](../README.md#reproduction)
with a fresh output directory and run the following from the solver
checkout. The final command exits unsuccessfully for the four D1 checks.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bin/titan list-problems
bin/titan test smoke
mkdir "$OUT/launcher"
printf '#!/bin/sh\nexec "%s" --compiled-modules=existing -O0 "$@"\n' "$(command -v julia)" > "$OUT/launcher/julia"
chmod +x "$OUT/launcher/julia"
PATH="$OUT/launcher:$PATH" bin/titan run eulerian --out "$OUT/current" --nz 12 --steps 2
bin/titan status "$OUT/current"
"${ij[@]}" test/test_v2_perf_improvements.jl
"${ij[@]}" -e 'using Titan; include("test/test_experiment.jl"); include("test/test_production_gates.jl")'
```

To repeat the baseline, use the same environment with the project at
`7dafa1ed` and run `test/test_production_gates.jl`. Extract the six
lines from combined standard output and error with

```bash
grep '^\[ Info: nkcheck' production.log | sed -E 's/  \([0-9.]+ s\)$//'
```
