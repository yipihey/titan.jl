# Does finer infrared transport along each ray resolve the Run 99 discrepancy?

**The discrepancy persists.** More samples along the ray sharply
reduced the [premature signal in a prescribed medium](../README.md#direct-spatial-test).
In the coupled system, the largest difference between two and four
steps remains at face 33 and grows slightly with the finer sampling.
Keep the managed solver unchanged.

[Trial checkpoints and logs](chords.tar.xz) · [Checksums](inputs.sha256) ·
[Solver work](work.csv) · [Profile comparisons](fields.csv)

## Matched physical clocks

Start with Run 99 step 1396 and replay 8262.454572 s with the
[second gas correction](../../../comparison/README.md). This is an
experimental solver. The managed trajectory uses the original gas
iteration. The table gives the maximum absolute change in the
time-averaged comoving IR flux across all faces in erg cm⁻² s⁻¹.
The TR-BDF2 average excludes advection and pressure work.

| Initial history | One to two steps | Two to four steps | GMRES iterations over four steps |
|---|---:|---:|---:|
| [Parent](parent/peak.csv) | 25,152 | 44,609 | 153 |
| [Reconstructed](shape/peak.csv) | 25,440 | 45,248 | 169 |
| [Constant](flat/peak.csv) | 29,549 | 44,866 | 160 |

The four-step reconstructed mean at face 33 is 6.288 × 10⁸.
The change from two steps is 0.0072% of this value. Initially,
shells 32 and 33 contain 1.25 × 10⁶ and 8.43 × 10⁵ times the
54.5 K bath energy density. The test holds the incident field fixed.
See the separate [CMB boundary check](../../../../README.md).

At four steps, changing the initial shape alone changes the mean flux
by up to [43,772 at face 34](flux.csv). The reconstructed run differs
from the parent by at most 8,838 at face 32. The maximum temperature
and molecular hydrogen fraction differences across methods at matching
clocks stay below 1.35 × 10⁻⁵ K and 7.49 × 10⁻⁹. This short interval
does not bound cumulative error. The path test leaves the angular
projection shared by all three methods. Its role remains open.

## What changed

Divide each half chord crossing shells 30–34 into eight equal lengths
inside each affected shell. This covers both source locations in the
earlier timing tests, taking the history from 5,151 to 6,271 segments
per direction. This is one resolution experiment. Gas shells, angular
quadrature and the physical face powers retain their original definitions.
Intermediate ray positions are never treated as spherical faces.

One initialization integrates the existing limited source reconstruction
along each direction. The other copies the parent mean. Both recover
the two-word parent mean to within 2.28 × 10⁻³³ relative to the larger
of the bath and absolute excess. Accumulate piece means before computing
pressure. Distribute each outgoing face correction along its path using
the homogeneous attenuation at extinction χ + 1/(c θ Δt). Apply the
shell projection to the total intensity of each piece.

## Independent checks

* With one piece the initial and one-step HDF5 datasets match the
  parent exactly. Both eight-piece trials reproduce every endpoint
  dataset after a halfway restart of the two-step replay.
* [Independent angular integration](angular.csv) uses 90-digit arithmetic
  at every saved state. All total directional intensities are positive.
  The worst relative angular versus scalar energy discrepancy stays
  below 2.28 × 10⁻¹² in shell 66, including before refinement.
* [Frozen-medium checks](operator.csv) rebuild the outgoing correction
  from face gains at three durations and all three initializations.
  The largest local balance residual divided by the sum of absolute
  terms is 7.46 × 10⁻¹⁶. Jointly perturb shell 32 extinction and shell
  33 emission by a fractional step of cube root of machine epsilon
  to balance centered truncation and rounding errors. The automatic
  derivatives agree with centered differences to relative differences
  below 1.26 × 10⁻¹⁰ in face 33 flux and 3.22 × 10⁻⁹ in the shell 32
  pressure factor. This tests a single direction in coefficient space.

## Memory and cost

[Repeated sweeps](sweep.csv) reuse arrays only within an identical
stage and scalar type. The diagnostic path owns its output. Over five
warm calls, mean allocation for the refined sweep falls from 541,072
to 14,576 bytes and from 1,024,176 to 29,088 with one derivative.
Every face power, pressure factor and derivative agrees bit for bit,
including after an intervening evaluation at different coefficients.

[Coupled costs](buffers.csv) compare two processes with the same
buffer construction, differing only in reuse. All four quarter-step
datasets, stage fluxes, radiation budgets and step records match the
reconstructed run exactly. Excluding the first step in each process,
cumulative allocations fell 18.2% from 1.142 to 0.935 GB. Wall time
was 76.93 versus 78.15 s and process peak RSS including compilation
was 3.414 versus 3.418 GB. This pair on a shared machine provides
no evidence of a runtime or peak memory improvement. The original
partition study in work.csv predates the buffer refactor and includes
compilation allocations. Use only the matched pair to estimate reuse.

## Reproduction

Use Bash, h5dump, h5diff, Python with assertions, Julia 1.12.6 and the
[same inputs and solver](../../../comparison/README.md#reproduction).
Set N to the solver checkout at 0db9254212b418d7c7093a24365c0016fb078801
and LIT to the table directory. The custom history layout and methods
are process-local. Never feed a trial file to a managed restart.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
g="$f/transport/projection/chords"
w=$(mktemp -d)
for d in "$f" "$f/comparison" "$g"; do (cd "$d" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xJf "$f/comparison/trials.tar.xz" -C "$w"
tar -xJf "$g/chords.tar.xz" -C "$w"
python3 -B test/check_chord_trial.py "$w/surge" "$w/candidate" "$w" "$w/check"
for x in "$w/check/"*.csv "$w/check/"*/*.csv; do cmp "$x" "$g/${x#"$w/check/"}"; done
```

To regenerate, continue in the same shell. The two cost trials each
start directly with the quarter steps. Allocation counts, peak memory
and timings can vary. Compare all physical data and histories.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
b=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
r="$w/recompute"
mkdir "$r"
run_chord_trial() {
    local name=$1 mode=$2 bins=$3 init=$4
    shift 4
    "${b[@]}" test/precision_defect.jl "$mode" "$bins" "$init" "$LIT" "$w/surge" "$r/$name" "$@"
    for x in "$r/$name/"initial.h5 "$r/$name/"*/*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
    for x in "$r/$name/"*/{sequence,radiation,stage}.csv; do cmp "$x" "$w/${x#"$r/"}"; done
}
run_chord_trial control --chords 1 profile 1
run_chord_trial shape --chords 8 profile 1 2 4
run_chord_trial flat --chords 8 flat 1 2 4
run_chord_trial fresh --chords 8 profile 4
run_chord_trial reuse --reuse-chords 8 profile 4
"${b[@]}" -O1 test/check_chord_operator.jl "$LIT" "$w/surge" "$r" "$r/operator.csv" "$r/sweep.csv"
cmp "$r/operator.csv" "$g/operator.csv"
python3 -B test/check_chord_trial.py "$w/surge" "$w/candidate" "$r" "$r/check"
```
