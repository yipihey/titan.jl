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

## Checks on e6f57147

The smoke tests, all 12,329 solver checks and all 61 workflow checks
passed. A fresh 12-shell Eulerian run reached its two-step budget
at 5,000,000 s and released the writer lock. Production passed
396 of 399 checks. The three failures also occur on the paired
control f540b100. Cloud E₁ and F₄ derivative errors reached 1.5835e−6
and 1.1003e−4 against limits of 1e−6 and 1e−4. The ionization-front
thermal error without convection reached 3.4062e−9 against 2e−9.
The trial leaves these thresholds unchanged.

Run `bin/titan test smoke`, `bin/titan test solver`,
`bin/titan test workflow`, `bin/titan run eulerian --out "$CLI" --nz 12 --steps 2`
and `bin/titan status "$CLI"` in FIXED with a fresh CLI directory.
The tests used Julia with existing compiled modules, one thread
and -O0 for these checks. Use -O2 for `bin/titan test production`.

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
