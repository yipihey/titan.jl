# Compressing a change in illumination on a bright background

**Preserving energy alone lets a signal arrive early.** In this
prescribed exterior, transporting the change in illumination separately
kept it inside the light cone. Four linear pieces per segment recovered
the unreduced response to the accuracy shown below. The bright field
itself has a separate error. This is a test of the offline characteristic
solver on an experimental branch of Run 100. The continuous calculation
uses its original angular history.

[Eight intervals](parts1.csv) · [32 intervals](parts4.csv) ·
[64 intervals](parts8.csv) · [Incident rays and receiving faces](response.tar.xz)
· [File hashes](inputs.sha256)

## What changes

Use the [four-step replay](../README.md) from trial checkpoint 1458.
The TR mean and BDF endpoint supply constant illumination and gas
coefficients over their respective quadrature durations, (1−C₂) Δt
and C₂ Δt. This defines a test signal over 13,076.76 seconds. Its
intermediate time dependence is prescribed. The first change occurs
at 2,311.67 seconds. There is no measurement of substage variability.

Face 33 is the first face beyond the blended interior. Recover the
outward intensity entering shell 33 **after** the angular jump on
each of 32 annuli. Follow these rays across shells 33–101 with
identical recorded extinction and excess emissivity, including the
fixed scattering source. Initialize each outward half chord uniformly
from its saved mean including the low word. The original checkpoint
does not supply the spatial shape within a segment.

* **paired** advances two bright fields. The first receives the
  recorded illumination. The second receives the first incident
  value of each ray throughout. Subtract the two after propagation.
* **delta** advances the signed incident difference from zero initial
  change. Emission cancels exactly for this prescribed medium. The
  diagnostic applies the existing positivity check with an intensity
  offset equal to the largest absolute incident change. Pure attenuation
  cannot increase that magnitude. Doubling the offset gave identical
  outputs. The offset never enters an energy or a physical source.

Both use the same linear moment projection and conservative history
reduction. The reduction protects boundaries between zero and nonzero
contrast. A pre-existing bright field hides this boundary. Splitting
the signal exposes it, but provides no guarantee for subsequent changes
inside an already nonzero signal.

## Timing and storage

The independent reference delays each source interval by the sum of
the mean half-chord lengths divided by c. For an emission time t,
integrate cχ over the overlap of every crossed shell with every gas
interval. Between consecutive stage times shifted by the partial flight
times, the resulting optical depth is affine in t. Integrate the
exponential analytically there. This tests time and path reconstruction
on the same angular grid. It does not establish angular convergence.

The numbers are maximum absolute errors over all exterior faces and
all eight original intervals, divided by the peak absolute change
entering face 33 (4.10007 × 10⁻⁵ erg cm⁻³ in 4πI/c units). Average
over projected source area, with no additional dilution factor.
An early interval ends before the first change plus the **radial**
flight time. Only whole intervals qualify. Zero means no detectable
precursor in those intervals.

| Subdivisions per interval | Pieces per segment | Method | Mean error | Endpoint error | Early mean | Pieces for bright field |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 1 | unlimited | paired | 2.84e-7 | 5.58e-7 | 0 | 19,872 |
| 1 | 4 | paired | 5.45e-6 | 4.62e-5 | 1.14e-7 | 8,096 |
| 1 | 4 | delta | 2.84e-7 | 5.58e-7 | 0 | 16,192 |
| 8 | unlimited | paired | 5.76e-6 | 1.46e-4 | 0 | 143,520 |
| 8 | 2 | paired | 4.50e-2 | 5.66e-2 | 2.89e-2 | 4,355 |
| 8 | 4 | paired | 2.61e-3 | 3.37e-2 | 9.95e-4 | 8,609 |
| 8 | 4 | delta | 5.76e-6 | 1.46e-4 | 0 | 17,218 |

Subdividing holds the inputs fixed and increases how often linear
profiles are reconstructed. Even without merging, the largest mean
error increases here. A smaller time interval alone does not give
a converged profile. At eight subdivisions, the four-piece split
reconstruction differs from the unreduced bright field by 5.98e-5
of its peak mean. That comparison includes the error in the compressed
background. It is separate from the analytic test of the signed change.

In the summary tables, `cap=0` leaves the history unreduced.
`pieces` counts the retained histories needed to measure the change
(two bright fields or one difference). `full_pieces` budgets one
bright field or a background plus a difference to reconstruct it.
These are peak retained piece counts, excluding workspace and vector
capacity. They do not measure process memory or checkpoint size.
`full_mean` compares reconstructed bright means against the unreduced
variable solution at matching subdivision. `stage` and `face` locate
the worst mean response. `signal.csv` omits rows where both calculated
and exact signal means and endpoints vanish.

At each original interval end, the cumulative inventory change plus
escape and extinction minus injection and emission closed within
8.1e-15 of the sum of absolute terms. The independently reintegrated
retained profile agreed with the swept inventory within 7.9e-15 on
the same scale. Neither check detects the observed timing error.
Changing the gas or allowing the radiation to alter the source would
break the cancellation used here. Test those effects before considering
any change in the coupled solver.

## Reproduce

Use the [parent environment](../README.md) with solver B at
`b5830409d6b7bbd651134ec692a7624db3da94f2`. The published tables
and [replay hashes](replay.sha256) avoid storing repeated full histories.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
d=docs/verification/accretion-cost/ionization/correction/managed/refinement/two-sided
s="$d/illuminated"
w=$(mktemp -d)
for p in "$s" "$d" "$d/../.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../measurements.tar.xz" -C "$w"
tar -xJf "$d/stages.tar.xz" -C "$w"
r="$w/compare/trial"
python3 -B -m unittest test_illuminated test_matched_stages
python3 -B test/exterior_inputs.py "$r" "$w/joint" "$w/rays" "$w/in.csv" 1459
j=(julia --project="$B" -t1 --startup-file=no --compiled-modules=existing -O1)
"${j[@]}" test/test_exterior_step.jl
for n in 1 4 8; do
    "${j[@]}" test/ir_illuminated.jl "$r/ck/ck_000001458.h5" "$w/rays" "$w/in.csv" "$w/$n.csv" "$n"
    python3 -B test/check_illuminated.py "$w/rays" "$w/in.csv" "$w/$n.csv" "$w/check$n"
    cmp "$w/check$n/summary.csv" "$s/parts$n.csv"
done
manifest="$PWD/$s/replay.sha256"
(cd "$w" && shasum -a 256 -c "$manifest")
```
