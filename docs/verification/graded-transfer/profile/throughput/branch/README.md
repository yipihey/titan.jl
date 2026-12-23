# Branching Run 109 with H₂ iteration changes

This four-step numerical experiment starts at checkpoint 1281 of
Run 109. It preserves the existing solver source. Only bin/titan and
scripts/experiment.jl changed in the archived launch files. Parent
3e6290b1 and child f8009868 have identical src trees and Manifests.
The child backports the branch controls from 15c2c10d. The only
changes to config.toml are h2_iteration from secant to midpoint_secant
and enabling h2_local_start. No tolerances changed.

The parent checkpoint SHA-256 was
`d570a9c3ad379e70bfa03cbcc41a72d78ba8a54d914f90c3cbea3fa78fae35d1`.
The [new container](prefix.sha256) includes the changed configuration.
The state, metadata and controller groups match with h5diff, including
retained radiation intensities, density and energy remainders. The
replay also checks Julia state equality at this branch point. These
different controls make this an experiment outside the identical-input
continuation checks in cloud_prefix.py.

## Recorded worker

The [worker](solver.csv) took four steps without retries and used four
transfers per step after its initial snapshot filled the cache. The
first timed step included compilation and took 349.87 s. The next three
took 43.72 s combined. The [sampled counters](memory.csv) distinguish
31.31 GB allocated cumulatively during the first step from 301 and
317 MB on two subsequent steps. Peak process RSS reached 7.21 GB.
The original package image was absent in the new checkout, so
`--existing-cache` loaded Titan from source. Preserve this distinction
when comparing replays. The physical interval is only about 14 hours.

## Same-process comparison and restart

The [replay](steps.csv) used the parent's package image for both
settings, freely advancing each path from step 1281. The first step
on each path had an empty cache and is excluded from the timing and
allocation totals. Neither warm path recorded compilation.

| Quantity | Original | Midpoint and local start |
|---|---:|---:|
| Wall seconds, last three steps | 55.515 | 42.100 |
| Julia allocations, last three steps (GB) | 1.024 | 0.933 |
| Transfers, all four steps | 21 | 17 |
| Newton iterations | 46 | 42 |
| GMRES iterations | 261 | 228 |
| Elapsed physical seconds | 50124.731973 | 50124.732003 |
| Escaped H₂ energy (erg) | 1.03519654819e41 | 1.03519654882e41 |
| Signed ledger imbalance (erg) | +1.416e35 | +5.715e34 |

The 24.2% saving is one ordered comparison on a shared CPU. The
clock difference reached 30.2 μs. Profile differences and delta_s
in steps.csv reference the source-loaded worker at the same step
number. The sha field pins that worker checkpoint. See the earlier
[matched-time interval](../windows.md) for a separate comparison.

An exact cross-mode replay failed at step 1282. The [first differences](differences.csv)
were in flux, radiation energy and the low words of energy and density.
By step 1285, the source-loaded worker and package-image trial differed
by 39.3 ns and at most 2.05e−10 K. This measures reproducibility across
two launches without isolating the compiler as the cause.

The [field comparison](scale.csv) includes low words using a compensated
sum. For each radiation group normalized is the largest absolute
difference divided by the largest magnitude in either profile. Its
maximum across steps was 1.83e−14 for E and 5.42e−13 for F. Using
each point's own larger magnitude instead gave maxima of 6.04e−9
and 8.34e−11. These are descriptive results, not acceptance criteria.

The fresh-workspace [restart](states.csv) from the package-image
trial checkpoint 1284 reproduced its entire step 1285 exactly
(`control`). Starting from the source-loaded checkpoint in the
package-image runtime gave a different full state (`cross`), even
though the selected profile differences in that file are zero.
Keep exact resume tied to its recorded runtime. The source-loaded
branch has no independent same-mode restart verification yet.
Exclude Run 107 steps 1009 and 1010 from throughput measurements
because the experiments borrowed that worker's CPU slot.

## Reproduction

Use one Julia and one BLAS thread. Set child to checkout f8009868 and
parent to 3e6290b1 with the original package image. Use the original
Manifest in each checkout, Run 109 at checkpoint 1281, verified tables
and fresh destinations. Run the last command from the audit checkout.

```sh
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1
"$child/bin/titan" branch "$run109" --out "$new" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps 4 --until 3.15576e14 --wall 900 --h2-iteration midpoint_secant --h2-local-start
for g in state controller meta; do
  h5diff -q "$run109/ck/ck_000001281.h5" "$new/ck/ck_000001281.h5" "/$g" || exit 1
done
julia --project="$parent" --startup-file=no --compiled-modules=existing -t1 scripts/graded_iteration_branch.jl "$tables" "$new" "$replay"
python3 -B scripts/graded_iteration_scale.py "$new" "$replay" "$new_scale_csv"
```
