# What limits the accretion timestep?

**The largest estimated curvature and the largest observed change under
step halving come from different fields.** On the [13,076.76 s trial](../README.md),
H₂ in shell 22 sets 13 of 14 accepted step scores. The exception is IR
energy in shell 32 on the first quarter-step with [two-sided matching](../two-sided/README.md).
IR energy gives the largest normalized endpoint difference in all
four final-time comparisons. Keep the tolerances unchanged. A test
that enlarged the step based only on H₂ could miss a radiation error.

[Field maxima](peaks.csv) · [Chemistry](h2.csv) · [Source terms](states.csv) ·
[IR transition](interface.csv) · [All matched endpoints](halving.csv) ·
[Fixed scales](fixed.csv) · [Checksums](inputs.sha256)

## Estimator and independent comparison

`resolve` uses the accelerated trial solver. `joint` also changes
the interior IR matching. Each starts at trial step 1458. These
are separate replays of an experiment branched at Run 100 step 1454.
All three schedules cover the same interval with one, two or four
accepted steps. They do not sample every phase of accretion.

A read-only hook records the existing estimator at each of 3,533
coordinates per step. Python checks all 49,462 contributions, their
maxima, the joined states and the exact elapsed durations at comparisons.
TR denotes the internal first-stage endpoint at γ Δt, with γ = 2−√2.
The score for the H₂ fraction x uses z = log(x + 0.05) and equals

    |(z_end − z_TR)/(1−γ) − (z_TR − z_start)/γ| (1−γ) w / (3 rtol).

Here w = 1 for shell 22 and rtol = 0.0003125. The acceptance limit is
1.2. This second divided difference detects curvature. It gives
neither a measured local truncation error nor a bound on global error.

For step halving, compare the two endpoint values at each coordinate
using its coarse weight and scale. The difference is w |Δz| / rtol
in the same log coordinate, or w |Δv| / (scale × rtol) for velocities.
The [fixed comparison](fixed.csv) uses the same one-step weights
and offsets at the common final time even for the second halving.
Below are maxima over the grid for each field. Flux is outside this
estimator and needs its [own check](../two-sided/README.md).

| IR treatment | Steps | H₂ fraction | Temperature | Radial velocity | Radiation energy | Peak energy shell |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| resolve | 1 to 2 | 0.000647 | 0.001459 | 0.002069 | 0.02281 | 54 |
| resolve | 2 to 4 | 0.000184 | 0.000224 | 0.000536 | 0.01196 | 52 |
| joint | 1 to 2 | 0.000647 | 0.001459 | 0.002069 | 0.03192 | 48 |
| joint | 2 to 4 | 0.000184 | 0.000224 | 0.000536 | 0.02562 | 49 |

The maximum normalized H₂ difference occurs in shell 24. In the
first comparison for `resolve`, x there changes by −1.80 × 10⁻⁷.
The initial IR response at shell 32 is especially sensitive to how
the score is weighted. With `joint`, the first-step **unweighted**
scores are 2.737, 2.676 and 2.561 with successive halvings. The
weights rise from 0.00973 to 0.01947 and 0.03894. The weighted
score therefore grows from 0.0266 to 0.0521 and 0.0997 as the
first interval shortens. This is why the tables also compare
endpoints on fixed scales.

## Why the H₂ score is large

Shell 22 heats from 7,330 to 7,495 K. In the full `resolve` step
the fraction of H nuclei in H₂ falls from 0.00410509 to 0.00357243.
The gas source for the first stage uses the arithmetic mean of
the initial and TR states. The error estimator samples the TR
endpoint. The chemistry can be very close to stationary at the
mean yet far from stationary at the TR endpoint.

Reconstruct the local H₂ source at each state using the original
spectrum, elemental inventories, radiation and outward column.
Compare each of the six recorded channels and their combined fraction
rate to the full primordial network. For a local sensitivity test
hold gas temperature, density, ions, HD, radiation and the shielding
column fixed. Vary x against free H nuclei. Recompute equilibrium
constants, intermediate ions and the metal contribution to the electron
density for each evaluation. Bisect the sign change over the available
H pool to a floating-point zero or adjacent numbers. The resulting
root describes a stationary local H₂ source. It excludes advection
and feedback. No root is used in an evolution.

| Stage sample | x minus local root | Local dx/dt (s⁻¹) |
| --- | ---: | ---: |
| Start | +1.91e-13 | −6.32e-6 |
| First-stage material average | +1.83e-13 | −6.30e-6 |
| TR endpoint | −8.85e-6 | +316 |
| Accepted endpoint | +1.65e-13 | −6.21e-6 |

The large positive rate is a diagnostic at the internal endpoint.
It is never integrated for the stage duration. Re-evaluating only
the middle term of the estimator with the local root gives a score
of 0.3052 instead of 0.6049. The TR displacement drops to −2.26e-6
and −5.70e-7 on the first half and quarter steps. The near-quadratic
decrease is evidence of stage curvature on this interval.

In [states.csv](states.csv) number densities are cm⁻³, temperature
is K and mass density is g cm⁻³. The six signed rates in molecules
cm⁻³ s⁻¹ are the neutral three-body pair (`net`), H⁻, H₂⁺, HD exchange,
electron collisions and LW. `total` follows the network's operation
order. The small residual of large cancelling rates is sensitive to
rounding. `neutral_s` is the inverse local relaxation rate of the
neutral pair alone. Freeze its collider coefficient m, equilibrium
constant K and availability ratio r = available / nH. Differentiating
m [(r nH)² − K nH₂] at fixed H inventory gives the relaxation rate
m (4 r² nH + K). It corresponds to 2.91 × 10⁻⁸ s at the first
material average. This is a stiffness diagnostic, not a proposed
explicit integration step.

## Replay

Use the [parent environment](../two-sided/README.md), Julia 1.12.6,
solver B at `b5830409d6b7bbd651134ec692a7624db3da94f2` and the original
molecular tables LIT. The hook checks the estimator source digest
before loading the observed method into a disposable Julia process.
The method documentation replacement warning is expected.
Only summaries and digests of the regenerated inputs are stored here.

```bash
set -eo pipefail
d=docs/verification/accretion-cost/ionization/correction/managed
s="$d/refinement/accuracy"
w=$(mktemp -d)
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for p in "$d" "$d/refinement" "$d/refinement/two-sided" "$s"; do
    (cd "$p" && shasum -a 256 -c inputs.sha256)
done
tar -xJf "$d/measurements.tar.xz" -C "$w"
tar -xJf "$d/refinement/replays.tar.xz" -C "$w"
tar -xJf "$d/refinement/two-sided/stages.tar.xz" -C "$w"
julia --project="$B" -t1 --startup-file=no --compiled-modules=existing -O1 \
    test/accretion_curvature.jl "$LIT" "$w/compare/trial/ck/ck_000001458.h5" \
    "$w" "$w/verified.csv" "$w/checked.csv"
manifest="$PWD/$s/terms.sha256"
(cd "$w" && shasum -a 256 -c "$manifest")
python3 -B -m unittest test_accretion_curvature
python3 -B test/check_accretion_curvature.py "$w/verified.csv" "$w/checked.csv" "$w/check"
for f in "$w/check/"*.csv; do cmp "$f" "$s/${f##*/}"; done
```
