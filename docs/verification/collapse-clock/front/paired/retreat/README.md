# Why the timestep falls as the inner envelope drains

Across the first rise of central temperature from 9,000 to 22,000 K,
the largest accepted curvature estimate shifts from chemistry to
density on both refined grids. The [history](history.csv) covers
35, 34 and 37 accepted steps on Runs 106, 107 and 108. Density leads
on zero, 11 and 17 steps respectively. On Run 108 the selected shell
moves inward from 67 to 63. This identifies where the temporal error
estimate peaks. It does not identify a material surface or shock.

On all 28 density-limited steps the local velocity field becomes more
compressive. Nevertheless the selected shell loses mass. Its inner
face carries more gas inward than its outer face supplies. The change
in advective transport exceeds the increase in compression, making
the fixed-shell fractional density rate more negative during each step.
For example, in Run 108 step 624 the inward rates at the two faces of
shell 63 were 4.6164e25 and 4.2426e25 g/s. The shell lost 2.66% of
its density in 1,592 s. The local cell weight was unity.

## Same spherical volume across grids

Use the two original faces at 0.862703 and 1.117048 R☉, also used for
the [later outward motion](../compression/README.md). These enclose
one, two or four shells. The [comparison](matched.csv) linearly
interpolates endpoint measurements in central temperature, which
is monotone here. Elapsed physical seconds start at each run's own
9,000 K crossing. This aligns a thermal phase, without asserting that
the full profiles agree at the same cosmological time.

| Run | Time to 22,000 K (s) | Central K at zero net flux | Mass at 22,000 K (g) | d ln M/dt at 22,000 K (s⁻¹) |
|---|---:|---:|---:|---:|
| 106 | 125,498 | 21,728 | 9.19e29 | −3.77e−7 |
| 107 | 102,126 | 19,609 | 8.81e29 | −6.81e−6 |
| 108 | 97,671 | 19,490 | 9.00e29 | −1.10e−5 |

The zeroes interpolate the sign changes in the fractional rate at
steps 617–618, 614–615 and 616–617 respectively. The two finer
temperature brackets overlap. Their elapsed times differ by 4.6%
relative to Run 108 and their final mass estimates by 2.1%.
The loss rate magnitude on Run 108 is still 61% larger than on Run 107.
Differences among the small number of grids do not establish an
asymptotic convergence order. Keep the density error test active.
Relaxing it here risks missing the changing flux imbalance.

## Independent checks and definitions

For a fixed volume of mass M, the rate is (F_inner − F_outer)/M using
outward-positive fluxes reconstructed from graded face densities and
velocities. Compression is the mass-weighted average of −div u from
the spherical face areas. Advection is the remainder, including
effects of the numerical reconstruction. All three rates have units
s⁻¹. The unprefixed budget follows the leading error shell and its old
values refer to that same shell before the step. Columns prefixed
fixed_ use the common volume. Radii are in R☉, masses in g, temperatures
in K and density in g cm⁻³. x is the solver's H₂ fraction.

Each recorded peak is checked against the corresponding checkpoint
field, two-part clock and logarithmic TR-BDF2 curvature estimator.
For density peaks the actual saved intermediate value also permits
a second check. With γ = 2 − √2, b = (1−γ)²/[γ(2−γ)] and
c = (1−γ)/(2−γ), the column bdf evaluates

    [(ρ₁ − ρ_mid) − b(ρ_mid − ρ₀) − c Δt ρ₁ rate₁] / ρ₁.

The largest magnitude was 1.40e−16. This checks the endpoint equation
in rounded densities. It cannot establish spatial accuracy. The
separate defect column compares the measured mass change per second
with a trapezoidal average of endpoint flux differences divided by
the average sum of absolute face fluxes. It includes quadrature error
because the solver also uses an internal stage.

Reproduce with Python 3.11+, h5dump, the managed run directories and a fresh output path.

```sh
python3 -B scripts/graded_retreat.py "$run106" "$run107" "$run108" "$out"
python3 -B -m unittest discover -s test -p 'test_graded_retreat.py'
```
