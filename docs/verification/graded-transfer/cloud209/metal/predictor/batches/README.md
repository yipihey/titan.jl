# Bounded Metal workspace and four-step replay

[The predictor](../README.md) used one ray per original shell with two
samples per narrowest thermal width. Its first implementation allocated
all per-ray arrays simultaneously. It remains reproducible at 5de71f10.
The current implementation batches rays while retaining the common
normalization and summation order. It uses the nearest sampled Gaussian
peak on each leg to determine the global profile scale before batching.
For fixed sampling and batch size, the predictor's own array storage is
linear in shell count. Titan still constructs the complete ray geometry.

At checkpoint 494 the sum of host and device array payloads fell from
311.65 MB to 49.03 MB for 32 rays per batch. These are array sizes,
excluding runtime overhead, other solver storage and driver allocations.
The host and device share physical memory on this laptop.

| Rays per batch | Array MB | Median predictor time (ms) |
|---:|---:|---:|
| 209 | 311.65 | 53.27 |
| 64 | 96.51 | 67.95 |
| 32 | 49.03 | 100.29 |
| 16 | 25.29 | 146.74 |
| 7 | 11.93 | 202.76 |

The 32-ray default trades about 47 ms per call for an 84% reduction in
this workspace. It has no physical meaning. At steps 399, 449 and 494
each batch size gave bitwise equal uncorrected escape and external
intensity moments to the 209-ray GPU pass. Three timed repeats followed a
warmup at each size. The test includes final partial batches. Its input
populations come from the saved solution. It isolates the arithmetic
of batching from the separate question of GPU versus CPU precision.

## Continuous interval

Both CPU and hybrid runs start at checkpoint 493 with the same reconstructed
line field. Each advances to step 497 from its own preceding endpoint,
including controller history and transfer cache. No states are spliced in.
The CPU matched every original checkpoint. Hybrid comparisons use equal
step numbers with clock differences recorded separately. These are short
local sensitivity measurements.

| Steps 495–497 | CPU | Hybrid |
|---|---:|---:|
| Wall seconds | 296.67 | 258.01 |
| Compilation seconds included | 0.388 | 0 |
| Newton iterations | 36 | 36 |
| GMRES iterations by step | 171, 177, 173 | 181, 177, 163 |

The 13.0% reduction includes the small compilation cost and excludes
the first step of each sequence. It is one comparison on a shared
machine. All 20 hybrid transfers used one GPU predictor and two Float64
population iterations with a Float64 diagnostic sweep. No fallback was
triggered. The maximum clock offset was 6.97e−7 s or less, with maximum
temperature and absolute H₂ fraction differences below 1.14e−10 K and
2.46e−14. These bounds describe this fixture. They are not acceptance
criteria for other epochs. No production physics settings changed.
Exclude Run 107 steps 924 and 925 from timing while its CPU was loaned.

## Crossing 10¹⁸ hydrogen nuclei per cm³

The [second interval](crossing.csv) starts from checkpoint 518 and
advances through 526. CPU reproduced all eight checkpoints exactly.
Every hybrid transfer used two CPU population passes following the
GPU prediction, with no fallback in 40 transfers. Both paths passed
the original coupling tolerance with maximum closure below 1.14e−8.

| Steps 520–526 | CPU | Hybrid |
|---|---:|---:|
| Wall seconds | 711.02 | 606.60 |
| Simulated seconds per wall second | 619.23 | 725.83 |
| Newton iterations | 82 | 82 |
| GMRES iterations | 685 | 688 |
| Julia allocations (GB) | 8.091 | 8.042 |

The 14.7% wall saving excludes the first step for both paths. Timings
include 0.348 s of CPU compilation. CPU ran first on the same shared
machine. The hybrid predictor accounted for 4.15 s. These are solver
advances without output writes. Allocation totals exclude persistent
and device storage. Exclude Run 107 step 964 from performance studies
because the replay borrowed its CPU slot.

Across all eight steps, maximum clock separation was 2.77e−7 s or less.
Maximum absolute T and H₂ fraction differences were below 1.79e−10 K
and 3.56e−14. Relative density differences stayed below 4.26e−13.
The hybrid escaped H₂ energy exceeded the CPU sum by 1.71e29 erg
out of 1.061e42 erg. The sum of signed whole-system ledger residuals
changed by −2.46e32 erg. This compares two discretizations of the
transfer iteration and does not demonstrate absolute energy accuracy.
The maximum temperature difference grew at each step. Extrapolation
through dissociation or a shock requires additional tests.

## Reproduction

Use the [parent environment](../README.md) and a fresh output directory
for each command. Test records are read without a GPU.

```sh
export JULIA_LOAD_PATH="@:$gpu:@stdlib"
julia --project="$solver" --startup-file=no -t1 scripts/graded_metal_batches.jl "$tables" "$run108" "$batches" 449 399 494
julia --project="$solver" --startup-file=no -t1 scripts/graded_metal_interval.jl "$tables" "$run108" "$interval" 494 497
julia --project="$solver" --startup-file=no -t1 scripts/graded_metal_interval.jl "$tables" "$run108" "$crossing" 519 526
python3 -B scripts/audit_metal_interval.py "$interval/interval.csv" 494 497
python3 -B scripts/audit_metal_interval.py "$crossing/interval.csv" 519 526
python3 -B -m unittest discover -s test -p 'test_metal_*.py'
```
