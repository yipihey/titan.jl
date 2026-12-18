# How far does a photon travel inside a gas shell?

The coupled Run 99 replays are insensitive to further subdivision
of the ray history in shells 30–34 over this short interval. On the
four-step schedule the largest difference in mean infrared flux falls
from **97.21** to **1.48 erg cm⁻² s⁻¹** between successive path layouts.
This is far smaller than the 841,519 difference between the old and
new [interface treatments](../README.md). Path resolution in these
five shells cannot explain that disagreement.

The [combined solver experiment](factor/README.md) reduces the linear
work of the one-piece scheme and measures the energy error again with
higher precision.

[Checkpoints and raw measurements](paths.tar.xz) · [Checksums](inputs.sha256) ·
[Spatial comparison](spatial.csv) · [Gas profiles](fields.csv) ·
[Independent angular energies](angular.csv) · [Work](work.csv)

## Matched clocks

Use the same initial Run 99 checkpoint at 1396, 101 fixed spherical
gas shells, annular quadrature and two-sided face rule. Replay
8262.454572 s to the original clock of step 1397. Each schedule has
one, two or four equal physical intervals, with both clock words
checked at the endpoint. Each two-step restart reproduces the full
endpoint including the extended history in a fresh solver workspace.
Using one piece in the refinement code also reproduces the parent
one-step checkpoint, stage flux table and radiation ledger exactly.
Every schedule retains chemistry, H₂ transfer, pressure work and
the original tolerances.

Maximum absolute changes in comoving infrared flux over all faces
are in erg cm⁻² s⁻¹. The mean uses TR-BDF2 quadrature and excludes
advection and pressure work.

| Steps | Mean, 1 to 8 pieces | Mean, 8 to 32 | Endpoint, 1 to 8 | Endpoint, 8 to 32 |
|---:|---:|---:|---:|---:|
| 1 | 81.79 | 1.25 | 54.01 | 0.81 |
| 2 | 80.98 | 1.23 | 218.79 | 3.26 |
| 4 | 97.21 | 1.48 | 68.66 | 1.08 |

Every mean maximum occurs at face 33. At four steps the last mean
change is 2.36 × 10⁻⁹ of the finer peak. In the same 8 to 32 comparison
maximum absolute changes are 4.86 × 10⁻¹⁰ K in temperature and
2.69 × 10⁻¹³ in H₂ fraction. Unequal refinement ratios, a short
interval and a common angular closure prevent interpreting these
differences as an order of accuracy or a global uncertainty.

| Pieces | Stored half chords per direction | Peak mean difference on halving Δt again | Four-step GMRES | Warm four-step time (s) | Peak RSS (GB) |
|---|---:|---:|---:|---:|---:|
| [1](1/peak.csv) | 5,151 | 107.56 | 228 | 112.9 | 3.42 |
| [8](8/peak.csv) | 6,271 | 107.30 | 233 | 114.1 | 3.47 |
| [32](32/peak.csv) | 10,111 | 107.30 | 228 | 117.2 | 3.50 |

The largest mean change between two and four steps remains at face
41, outside the refined region. The endpoint difference peaks at
face 38. Each four-step replay took 37 Newton iterations. The sum
of absolute step energy imbalances ranged from 1.088 to 1.092 × 10³⁵
erg. Timings are single samples on a shared machine. RSS includes
compilation. Cumulative allocated bytes in the work table include
compilation for the one-step samples and are distinct from peak RSS.

## Scope and implementation

The [pulse test](../README.md#transport-before-and-after-arrival)
showed premature transport with one mean per half chord. For shell 33,
one radial crossing takes about 48 s. The shortest coupled substep
here is 2065.6 s. The pulse and coupled experiments probe different
timescales. Small differences here do not validate propagation of a
rapid front. No change to the managed calculations follows from this
comparison.

Only the ray segments inside shells 30–34 are split. The initial
profile integrates the limited exponential reconstruction along
each segment. With 90-digit independent integration, each initial
directional mean is recovered within 2.28 × 10⁻³³ times the larger
of the bath and absolute contrast. The maximum relative difference
between directional and scalar energy stays below 2.28 × 10⁻¹² across
all sampled checkpoints. Every total directional mean is positive.

During a solve, sum the segment means before computing angular
pressure and the face response. Apply the two-sided intensity jump
only at gas faces. On the diagnostic path propagate it through each
piece at extinction χ + 1/h, with implicit length h = c θ Δt.
Recombining pieces checks the whole-chord mean, allowing one spacing
per possible addition on the inward and outward paths. Scratch arrays
are reused only for the same stage, layout and number type. Histories
retained after the sweep own their storage.

The [operator checks](operator.csv) insert the jumps directly at the
incoming boundaries, reintegrate every segment and sum the original
shell energy budgets. Across three implicit lengths and all three
layouts, the maximum ray discrepancy divided by bath plus absolute
contrast is 1.85 × 10⁻¹⁵. The maximum absolute balance residual
divided by the sum of term magnitudes is 6.87 × 10⁻¹⁶. The relative
differences between automatic and centered derivatives for a joint
shell 32 extinction and shell 33 emission perturbation stay below
7.18 × 10⁻¹¹ for face 33 flux and 3.31 × 10⁻⁸ for shell 32 pressure
factor. The fractional increment ε^(1/3) balances centered truncation
with roundoff. The [flux column check](columns.csv) independently
compares the linear correction for all 33 active faces to a fresh
perturbed transport solve at fixed pressure work.

## Reproduction

From the verification root use Bash, Python 3.12, h5dump and h5diff.
The branch starts at the original Run 99 checkpoint in the first
archive. The parent interface experiment supplies the unrefined replays.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
d=docs/verification/continuum-work/face/interface/paths
w=$(mktemp -d)
for dir in "$f" "$d/.." "$d"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w" surge
tar -xJf "$d/../interface.tar.xz" -C "$w" joint
tar -xJf "$d/paths.tar.xz" -C "$w"
python3 -B test/check_interface_paths.py "$w/surge" "$w/joint" "$w" "$w/audit"
for x in "$w/audit/"*.csv "$w/audit/"*/*.csv; do cmp "$x" "$d/${x#"$w/audit/"}"; done
```

For regeneration use Julia 1.12.6, a clean instantiated checkout
N at 0db9254212b418d7c7093a24365c0016fb078801 and the same v1 table
directory LIT as the [parent experiment](../README.md#reproduce).
The Julia processes install the experimental methods in memory. The
managed solver cannot load a longer ray history with its standard
layout. Use the matching layout and solver for each restart.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
r="$w/new"
mkdir "$r"
j=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
"${j[@]}" test/precision_defect.jl --interface-chords 1 profile "$LIT" "$w/surge" "$r/one" 1
h5diff -q "$w/surge/ck/ck_000001396.h5" "$r/one/initial.h5"
h5diff -q "$w/joint/1/trial-1397.h5" "$r/one/1/trial-1397.h5"
for x in sequence radiation stage; do cmp "$w/joint/1/$x.csv" "$r/one/1/$x.csv"; done
for bins in 8 32; do
    "${j[@]}" test/precision_defect.jl --interface-chords "$bins" profile "$LIT" "$w/surge" "$r/$bins" 1 2 4
    cmp "$r/$bins/layout.csv" "$w/$bins/layout.csv"
    h5diff -q "$r/$bins/initial.h5" "$w/$bins/initial.h5"
    for x in "$r/$bins/"*/trial-*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
    for x in "$r/$bins/"*/{sequence,radiation}.csv "$r/$bins/"[124]/stage.csv; do
        cmp "$x" "$w/${x#"$r/"}"
    done
done
"${j[@]}" -O1 test/check_interface_operator.jl "$LIT" "$w/surge" "$r"
for x in operator.csv columns.csv; do cmp "$r/$x" "$w/$x"; done
```
