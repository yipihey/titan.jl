# Why the central molecular fraction rose during dissociation

At the end of step 290 the [central gas](z-1.csv) was at 1,750 K.
Its chemical reactions destroyed H₂ locally. The adjacent
[second shell](z-2.csv) at 1,428 K was still forming molecules.
At step 291 the centre was at 1,889 K, while the [density maximum](z-peak.csv)
in shell 41 was at 706 K. The mass fraction of hydrogen nuclei bound
in H₂ rose in the centre as well as in these cooler shells.

The [instantaneous derivatives](terms.csv) of the central H₂ fraction
are in s⁻¹. Positive values raise the fraction.

| Step | Fraction | Chemistry | Turbulent mixing | Advection | Sum |
|---|---:|---:|---:|---:|---:|
| 280 | 0.004866 | +8.307e−15 | +1.282e−14 | +2.743e−18 | +2.113e−14 |
| 288 | 0.013537 | +2.368e−14 | +2.142e−13 | +7.254e−17 | +2.380e−13 |
| 289 | 0.015460 | +1.832e−14 | +2.898e−13 | +1.039e−16 | +3.082e−13 |
| 290 | 0.017650 | −5.620e−14 | +4.493e−13 | +1.729e−16 | +3.933e−13 |
| 291 | 0.020084 | −8.157e−13 | +1.284e−12 | +5.462e−16 | +4.693e−13 |

Mixing supplied 7.99 times the instantaneous chemical loss at step
290 and 1.57 times at 291. Advection contributed less than 0.043%
of the mixing term at all five endpoints. The rapid change in the
balance calls for refinement in time and radius. The [first
shell](first.csv) contains only 6.06e13 g at 291. These values describe
its local conditions. They cannot establish a dissociation front or
a cloud-wide molecular budget.

## Accounting

Let m be the shell mass and x the fraction of H nuclei in molecules.
The solver advances m x. At the regular origin the inner fluxes vanish.
With mass flux F positive outward and upwind fraction x_f, advection
contributes −F (x_f − x) / m to dx/dt. The subtraction accounts for
the shell gaining mass. Uniform composition gives zero even during
inflow. The independent calculation reconstructs both face density
and x_f using the van Leer harmonic slope on the nonuniform mesh.

The replay reads the solver's mixing conductance and evaluates the
outward tracer flux −C (x₂ − x₁). Its negative divided by m gives the
mixing term. The chemical term comes from the local reaction network.
It agreed with twice the exported net molecular formation rate divided
by the checkpoint hydrogen density to within 4.41e−8 relative at all
five endpoints, consistent with rounding the rate significand to
Float32. The endpoint terms do not integrate a TR-BDF2 step. Use both
stages to attribute the actual change over a finite interval.

## Reproduction

Use analysis 8ebdad4 and the [spectral run](../../README.md) with its
solver at 601792e. Set REPLAY to a fresh directory. Keep the unfiltered
output for examination of neighbouring shells.

```sh
python3 -B test/test_cloud_central_h2.py
for zone in 1 2 peak; do
  python3 -B scripts/cloud_chemistry.py "$RUN" 280 291 --zone "$zone" > "z-$zone.csv"
done
julia --compiled-modules=existing --startup-file=no -t1 -O0 --project="$SOLVER" \
  scripts/cloud_convection.jl "$TABLES" "$REPLAY" "$RUN" 280 288 289 290 291
awk -F, 'NR==1 || $2==1' "$REPLAY/convection.csv" > first.csv
python3 -B scripts/cloud_central_h2.py "$RUN" first.csv > terms.csv
```

The [integrated step 291 budget](refine/README.md) verifies that
mixing outweighs central chemical destruction over this interval
in the original step and two independent subdivisions.
