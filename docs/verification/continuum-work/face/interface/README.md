# Can two-sided face corrections improve IR transport?

**The coupled replay reduces the largest change in mean comoving
IR flux from 44,609 to 108 erg cm⁻² s⁻¹ on the second timestep
halving.** The new and old solutions still disagree by 841,519
at face 33. The new rule takes more linear iterations and the
single-segment history transmits some light too early. Keep it
experimental. The [coupled path refinement](paths/README.md) tests
the history resolution in shells 30–34 at matched physical clocks.

[Checksums](inputs.sha256) · [Trial archive](interface.tar.xz) ·
[Work](work.csv) · [Differences](differences.csv) · [Energy](energy.csv) ·
[Prescribed results](steady.csv) · [Arrival](arrival.csv) · [Derivatives](gradient.csv)

## Fully coupled comparison

All trajectories start from the unchanged Run 99 checkpoint at
1396 and advance 8262.454572 s to the same two-word clock. Both
use the [second thermal correction](../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397/comparison/README.md).
The control retains the previous ray matching and projection. The trial
is called joint in the tables. No retry or tolerance change was needed.

| Maximum absolute flux change | 1 to 2 steps | 2 to 4 steps |
|---|---:|---:|
| [Control mean](control/peak.csv) | 25,152 | 44,609 |
| [Trial mean](joint/peak.csv) | 450 | 108 |
| Control endpoint | 24,792 | 44,138 |
| Trial endpoint | 31,377 | 2,889 |

Mean flux uses the two TR-BDF2 quadrature weights at every face
and excludes advection and pressure work. Both trial mean maxima
move to face 41. At four steps the [difference between methods](flux.csv)
is 0.134% of the trial peak. Maximum temperature and radial velocity
differences are 2.72 × 10⁻⁴ K and 8.95 × 10⁻⁵ cm/s. The new rule
starts from a history made by the old solver. This short replay
cannot distinguish a restart transient from a persistent difference.

| Four-step cost and balance | [Control](control/work.csv) | [Trial](joint/work.csv) |
|---|---:|---:|
| Newton iterations | 37 | 37 |
| GMRES iterations | 153 | 228 |
| H₂ transfers | 21 | 21 |
| Warm wall time (s) | 112.0 | 112.9 |
| Sum of absolute energy imbalances (erg) | 1.239 × 10³⁵ | 1.088 × 10³⁵ |
| Signed sum (erg) | 8.180 × 10³⁴ | 1.042 × 10³⁵ |

These single-thread timings are separate samples on a shared machine.
The trial process reached 3.42 GB RSS. Its first step included 113.5 s
of compilation. The memory and timing observations do not establish a
speed advantage. The dense matrix and repeated allocations in the
prototype warrant attention before use beyond tests.

At the midpoint of each two-step path, reloading the checkpoint in a
fresh solver workspace reproduced all endpoint datasets and attributes.
The check integrates the directional histories independently with
90-digit cylinder volumes at every accepted endpoint. The largest
relative disagreement with scalar IR energy stays below 2.28 × 10⁻¹²
in both methods. The stored total directional means are positive.

## What changed

The [earlier analysis](../README.md) traced most of the timestep
sensitivity at face 33 to a change in the shell mean applied after
transport. A [shell-only rule](../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397/transport/projection/tracked/local/README.md)
could preserve a stationary state or release light on clearing, but
failed to do both. This experiment changes the boundary data *within*
the ray solve. Emission, opacity, external illumination, momentum
weighting, pressure work, chemistry and solver tolerances stay fixed.

At each internal face j where the angular weight w is less than one,
add bⱼ to outgoing intensities entering the outer shell and subtract
bⱼ from inward intensities entering the inner shell. Each side sees
the same increase πrⱼ² bⱼ in net power divided by c. A constant
increment minimizes the projected-area weighted sum of squared
intensity changes at a given net transfer. Positivity is not guaranteed
for arbitrary fields. There is no clipping.

Follow each perturbation through the half chords and across its
turn. Its transmitted fraction is exp(−d), where d = (χ + 1/h)ℓ for
path length ℓ and h = c θ Δt. Its mean fraction is (1 − exp(−d))/d.
These responses give a linear system for the jumps at fixed pressure
work. Normalize each row by projected area. Iterate pressure using the
recomputed angular K/J, with the same eight-pass ceiling as the original
matching routine. In the mixed momentum residual, keep the power
predicted before the local jump, including all arriving perturbations.
The stored means include the jump. Fully angular faces have zero jump.
The total incident CMB is unchanged.

The replay checks the remaining power and pressure mismatch in intensity
units against one machine epsilon times the number of shells and the
largest of the bath and absolute angular energy contrasts. This is a
global roundoff screen for the sum over annuli. It cannot certify a dim
shell. The independent reconstruction checks below address that risk.
The standard endpoint positivity and rollback tests still apply.

## Prescribed tests

Use Run 99 material and history at steps 1396 and 1551, with one
impact annulus per shell. Hold the comoving flux fixed wherever a
face has a moment term. These separate tests probe the angular rule.
The coupled replay instead solves for that flux.

* The largest change from steady flux at face 33 over eight stage
  lengths per state is 8.35 × 10⁻⁷ on a scale of 6.30 × 10⁸.
  All 144 clearing trials reproduce direct propagation exactly in both
  words of every stored ray, including trials leaving shell 33 intact.
* Halving or doubling opacity and emission in shell 30 or 34 gives
  zero response at output precision for all single stages with the
  gap at least 128 times the implicit length. This is a limited
  single-stage timing test.
* Independently insert the jumps into the incident radiation and
  integrate the segments again. The maximum difference in a ray mean
  divided by bath plus absolute contrast is 6.69 × 10⁻¹⁶. The largest
  absolute energy residual divided by the sum of absolute terms is
  1.44 × 10⁻¹⁵. The incident intensities and saved means tested stay
  positive. These checks cover the original angular layout.
* Perturb opacity, emissivity, velocity and comoving flux together
  in shells 29–34. Check one automatic directional derivative using
  centered differences at four spacings around ε^(1/3), balancing
  second-order truncation against division of roundoff by spacing.
  The largest error relative to the peak derivative within each field
  is 1.03 × 10⁻⁸. This does not test changes in the active face set.

## Transport before and after arrival

Double emission continuously from the stationary solution. Keep
opacity unchanged. At an eighth of the radial crossing time from shell
34 to face 33, the physical response must be zero. With 32 steps and
one stored mean per half chord, the predicted changes are +447,114
and −2,582,668 at 1396 and 1551. Splitting only the affected paths
into 32 equal pieces gives zero at output precision for both. The
control and perturbed histories use the same layout. The gas grid,
impact annuli and pressure quadrature remain unchanged. Timing alone
cannot validate the amplitude after arrival.

For an independent amplitude test, hold the laboratory targets fixed
and measure the predicted angular flux at twice the crossing time.
Let g be the width of shell 33 and L the annular mean path length
across it. The extra incoming intensity from shell 34 is

    (q₃₄/χ₃₄) [1 − exp(−χ₃₄ max(0, 2g − L))]

Multiply by exp(−χ₃₃ L) and integrate with inward sign over the
projected annuli. Shell 34 is thicker than g. No returning ray or
response from face 32 can reach face 33 in the remaining time after
first arrival. The independent calculation checks those distances
and computes L from cylinder volumes. It uses the same angular
quadrature, with no timestep or path subdivision.

At 1551 face 34 uses direct propagation. At 1396 its ray weight
is 0.99999991856. Holding a laboratory target fixed there makes a
large difference. Every ray crossing 34 has the same excess at a
given time up to g/c. The common face correction exactly cancels
that uniform increment. Thus the reference for 1396 is zero, even
though the unconstrained value is −22,031,467. This is a property of
the prescribed experiment. In a coupled solve the target itself
responds to the incident light.

| Fixed laboratory targets, 128 steps | 1396 | 1551 |
|---|---:|---:|
| 16 pieces | +576,510 | −23,111,226 |
| 32 pieces | +214,597 | −22,155,043 |
| 64 pieces | +82,375 | −21,538,286 |
| 128 pieces | +32,900 | −21,277,439 |
| Characteristic reference | 0 | −21,189,587 |

The last errors are 0.149% and 0.415% of the unconstrained
signals. This comparison tests the imposed numerical rule. It
does not validate a physical reflection by an optically thin face.
There is no independent late-amplitude reference here for the
shell 30 pulse. The next coupled comparison should vary path
resolution across this transition while holding the gas grid,
angular sampling and physical clocks fixed.

## Reproduce

Use Bash from the verification root with Python 3.12, h5dump and h5diff.
The archive contains the prescribed tests and the coupled trial. The
original states and control are in the linked parent archives.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
g="$f/transport/projection/tracked"
d=docs/verification/continuum-work/face/interface
w=$(mktemp -d)
mkdir "$w/late"
for dir in "$d" "$f" "$f/comparison" "$g" "$d/../.."; do
    (cd "$dir" && shasum -a 256 -c inputs.sha256)
done
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xJf "$f/comparison/trials.tar.xz" -C "$w" candidate
tar -xJf "$g/tracked.tar.xz" -C "$w" source
tar -xJf "$d/../../replays.tar.xz" -C "$w/late" window
tar -xJf "$d/interface.tar.xz" -C "$w"
python3 -B test/check_ir_interface.py "$w" "$w/late" "$w/audit"
for x in "$w/audit/"*.csv "$w/audit/"*/*.csv; do cmp "$x" "$d/${x#"$w/audit/"}"; done
```

To repeat the Julia runs, use Julia 1.12.6 with N pointing to an
instantiated clean solver checkout at 0db9254212b418d7c7093a24365c0016fb078801
and LIT to the v1 table directory. The coupled experiment replaces
two methods in the replay process after checking the source hash.
These checkpoints require that same numerical treatment for continuation.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
r="$w/new"
mkdir "$r"
b=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
for step in 1396 1551; do
    root="$w/source"
    if [[ $step == 1551 ]]; then root="$w/late/window"; fi
    "${b[@]}" -O1 test/ir_interface.jl "$LIT" "$root" "$r/case$step" "$step"
    "${b[@]}" -O1 test/ir_interface_gradient.jl "$LIT" "$root" "$r/case$step/gradient.csv" "$step"
    for x in "$r/case$step/"*.csv; do cmp "$x" "$w/case$step/${x##*/}"; done
done
"${b[@]}" test/precision_defect.jl --observe --interface --single "$LIT" "$w/surge" "$r/joint" 1397 1 2 4
for x in "$r/joint/"*/trial-*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
for x in "$r/joint/"*/{radiation,sequence}.csv "$r/joint/"[124]/stage.csv; do
    cmp "$x" "$w/${x#"$r/"}"
done
```
