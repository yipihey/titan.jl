# Can we use the actual correction to the previous infrared intensity?

Tracking what the solver applied improves timestep agreement substantially
on the Run 99 interval. **Neither retention rule passes both transport
tests.** Keep these trials separate from the running calculations.

[Raw inputs, projection records and replays](tracked.tar.xz) ·
[Checksums](inputs.sha256) · [Previous inference tests](../README.md) ·
[Chord resolution](../chords/README.md)

The [local retention test](local/README.md) isolates a shell that
keeps the same material while both adjacent faces switch to direct
propagation. It tests both the original and a harmonic face weight.

## Recover the initial correction

Replay step 1396 from checkpoint 1395 with the original solver. Require
equality of the entire resulting state to the archived 1396, including
the controller and two-word angular history. The earlier interval was
6885.378810 s. The measurement observes the radiation stage after its
total intensity passes the endpoint check. A candidate can still be
rejected, so publish only after acceptance with the same history hash.

Each companion HDF5 file contains the accepted extinction χ, signed
projection d, total projected mean J in each shell, step, both clock
words, checkpoint digest and angular history digest. The history digest
uses little-endian Float64 in column order. These are experimental
files. The original checkpoint alone does not define a tracked restart.

At 1396 the [recorded fraction](start.csv) d/J in shell 34 was
3.69 × 10⁻⁹. The earlier adjacent steady reconstruction inferred
1.97 × 10⁻⁴. Shell 32 gave 0.002147 and 0.002182 respectively.
The largest absolute recorded fraction was 0.00232 in shell 28.
This explains why estimating a correction from the new gas state
can introduce a signal that is absent from the previous solution.

## Two experimental rules

Use d/J from the last accepted endpoint throughout both stages and
retries. Multiply the fraction by a retention factor a and by the total
mean of the stage input to obtain D. Remove a uniform fraction of the
total intensity before the sweep and restore D/(1 + h χ) in the shell
projection, with implicit length h = c θ Δt. The resulting storage
difference refers to the original history. This preserves the shell
energy equation but can change the angular flux.

* **Tracked** keeps the earlier a = min(1, χ_new/χ_old) and uses zero
  for vanishing old extinction. Increasing opacity cannot enlarge
  the saved fraction. The derivative has a kink at equal opacities.
* **Faces** tests whether the same part of the two adjacent moment
  equations still contributes. The solver gives weight w to the ray
  constraint on each face. Use v = (w_inner (1 − w_inner), 1 − w_outer)
  because the inner face gain already propagates 1 − w_inner of the
  discrepancy. Minimize the sum of squared distances from the old
  vector to a times the new one and vice versa. This gives
  a = 2 v_old ⋅ v_new / (|v_old|² + |v_new|²), bounded between zero
  and one. With no moment contribution use zero. This symmetric fit
  is a numerical hypothesis. The transfer equation does not require it.

## Two ways to detect false transport

**[Release](release.csv)**. Reduce the extinction and momentum optical
depths of each shell together until neither exceeds the existing
full-ray threshold of 0.1. Scale emission with extinction to preserve
the source function where defined. Repeat with smaller depths and in
vacuum. For every face the ray constraint now supplies the flux. The
unchanged sweep agrees with direct angular propagation at every
path, as does Faces. Tracked agrees in vacuum but leaves a nonzero
correction at finite opacity. At the 0.1 cap with h equal to 1/16
of the width of shell 32, the predicted face 33 flux is too low by
445,210 erg cm⁻² s⁻¹ (0.069%). The local normalized energy balance
residual stays below 1.1 × 10⁻¹⁵. Energy balance alone misses the error.

**[Signal timing](signals.csv)**. In a separate prescribed stage,
double or halve extinction, emission and momentum opacity in shell
34 or 30. Hold the rest of the medium and comoving moment data fixed.
Measure the predicted laboratory flux at face 33 before enforcing the
moment target. Depth is the shortest physical gap divided by h.
Doubling in shell 34 gives the same −79.50 erg cm⁻² s⁻¹ response
with Faces at depths 512 and 8192. The changed face weight at 34
immediately changes the fraction in shell 33. The original and
Tracked responses both vanish at output precision at these depths.
These are single implicit stages. They cannot bound accumulated
spatial error over a sequence of steps.

## Coupled interval

Use the same [experimental gas correction](../../../comparison/README.md)
for all three methods over 8262.454572 s beginning at step 1396. The
table shows the maximum absolute change over faces in time-averaged
comoving IR flux (erg cm⁻² s⁻¹). This TR-BDF2 average excludes advection
and pressure work.

| Method | One to two steps | Two to four | Peak face | Four-step GMRES |
|---|---:|---:|---:|---:|
| [Control](control/peak.csv) | 25,152 | 44,609 | 33 | 153 |
| [Tracked](tracked/peak.csv) | 217.39 | 54.39 | 24 | 170 |
| [Faces](faces/peak.csv) | 217.39 | 54.39 | 24 | 160 |

At four steps the two new methods differ by [11.27](face_flux.csv)
at most, yet both differ from the [control](flux.csv) by about 95,730
at face 33. The maximum [temperature and H₂ fraction differences](differences.csv)
from the control stay below 4.11 × 10⁻⁵ K and 2.28 × 10⁻⁸ in this
interval. The [direct comparison](face_changes.csv) is even closer.
A small change under timestep refinement does not identify the
physically correct flux.

Both two-step replays restart from their halfway state and its companion
record with a fresh workspace. Final datasets and correction arrays
match exactly. Pairing a record with the wrong checkpoint or altering
one angular low word fails verification. The [90-digit reconstruction](history.csv)
agrees with the recorded mean to within one binary64 spacing per
angular contribution. The relative difference between the stored
scalar energy and the angular integral remains below 2.28 × 10⁻¹².

All three methods used 37 Newton iterations over four steps with no
rejections and took [110–113 s](work.csv) excluding compilation.
The experimental variants allocated 6.7–6.9 GB cumulatively over
those four steps and reached 3.28 GB peak process RSS including
compilation. Re-evaluating the angular history is expensive. There is
no measured speed advantage. The next transport test should check
release and timing together before adding any state to a managed run.

## Reproduction

Use the [Run 99 solver and experimental solver](../../../comparison/README.md#reproduction)
at T = d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb and
N = 0db9254212b418d7c7093a24365c0016fb078801 respectively.
Use Bash, Python with assertions, h5dump, h5diff and Julia 1.12.6.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
g="$f/transport/projection/tracked"
w=$(mktemp -d)
for d in "$f" "$f/comparison" "$g"; do (cd "$d" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xJf "$f/comparison/trials.tar.xz" -C "$w"
tar -xJf "$g/tracked.tar.xz" -C "$w"
python3 -B test/check_ir_projection.py "$w/surge" "$w/candidate" "$w" "$w/check"
for x in "$w/check/"*.csv "$w/check/"*/*.csv; do cmp "$x" "$g/${x#"$w/check/"}"; done
```

With T, N and LIT pointing at the two solver trees and the table
directory, continue in the same shell to repeat the calculations.
HDF5 files can differ in timestamps, so compare the physical datasets.
Check each projection against its own checkpoint. Timing and allocation
measurements are machine dependent.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
b=(julia --startup-file=no --compiled-modules=existing -t1)
r="$w/new"
mkdir "$r"
ln -s "$w/source" "$r/source"
"${b[@]}" --project="$T" test/capture_ir_projection.jl "$LIT" "$w/source" "$r/seed"
seed="$r/seed/projection-1396.h5"
h5diff -q "$seed" "$w/seed/projection-1396.h5"
"${b[@]}" --project="$N" -O1 test/check_ir_reference.jl "$LIT" "$w/surge" "$r/probes" "$seed"
for x in "$r/probes/"*.csv; do cmp "$x" "$w/probes/${x##*/}"; done
for name in tracked faces; do
    "${b[@]}" --project="$N" test/precision_defect.jl --observe "--ir-$name" "$seed" "$LIT" "$w/surge" "$r/$name" 1 2 4
    for x in "$r/$name/"*/trial-*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
    for x in "$r/$name/"*/projection-*.h5; do
        for k in chi_cm_inv mean shift history_sha256 clock step version; do h5diff -q "$x" "$w/${x#"$r/"}" "/$k" "/$k"; done
    done
    for x in "$r/$name/"*/{sequence,radiation,stage}.csv; do cmp "$x" "$w/${x#"$r/"}"; done
done
python3 -B test/check_ir_projection.py "$w/surge" "$w/candidate" "$r" "$r/check"
```
