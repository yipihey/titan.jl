# Prescribed mass at the inner face

Run 57 keeps the original 900a318f solver and all its accepted states.
The [molecular audit](../molecular/README.md) measured a small
departure from zero in its first mass coordinate. The mass at the
first positive radius is a different quantity. It includes the whole
central sphere.

At the inner face the residual is simply m₁ − M_inner. Once this
vanishes the exact Newton correction to m₁ is zero. Approximate
linear solutions and the steepest descent direction need not satisfy
that condition. Commit e6f57147 on science-centre-mass restricts
that one component before measuring the direction or trying a step.
It uses exact equality, applies also to a prescribed central mass
when the inner boundary moves and leaves a displaced initial guess
free to correct itself.

## Paired evidence

Both [control](base.csv) f540b100 and [trial](fixed.csv) e6f57147
start from the original Run 57 checkpoint 70. They already include
the separate velocity, chemistry and EOS changes. They are independent
of the continuing simulation. Neither inherited an inner mass error
at step 70.

The [check](mass.csv) excludes only /state/m from the whole-file
HDF5 comparison, then compares every positive-radius mass separately.
No other dataset differs on steps 71–74. Both runs take the same
steps and do the same Newton, GMRES, transfer and derivative work.
The control drifts to 1.02e−50, −2.88e−235 and −5.57e−17 g on
steps 72, 73 and 74. The trial keeps m₁, r₁ and u₁ exactly zero.

At 74 the difference between the mass on the next face and the
density integral from zero is −1.098 g in the trial, 1.35e−12
of the integral. This remaining discrepancy is in the first
shell equation. Restricting the inner boundary does not eliminate
finite nonlinear residuals inside the grid. This experiment gives
no evidence of a measurable effect on the startup wave.

## Reproduce

Use the [pinned 164-step prefix](../molecular/README.md#reproduce)
as PREFIX, Julia 1.12.6 with the original manifest and the verified
H₂ tables. Use BASE and FIXED for the checkouts above, and a fresh
OUT. From the verification checkout run

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
for name in base fixed
do
  project="$BASE"
  if test "$name" = fixed; then project="$FIXED"; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$project" \
    scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$PREFIX/prefix.sha256" "$OUT/$name" 71 74 2.840184e14 --trial
done
python3 -B test/check_inner_mass.py "$OUT/base" "$OUT/fixed" | cmp - docs/verification/z19-density/inner-mass/mass.csv
```

The elapsed times and process sizes are measurements of the paired
replay and can vary across repetitions.
