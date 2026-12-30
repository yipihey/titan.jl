# Controlled change of the 209-zone log spacing

The fixed-grid experiment tests whether the change of log spacing at
196 solar radii contributed to cooling upstream of the accretion shock.
It changes initial face positions only. No accepted state is remapped.
The force, energy, radiation and chemistry equations and tolerances
are unchanged.

Start with the [209-zone control recipe](README.md) and add
`--grade-log 4` to the fresh run on bc294443. The control is from
07e74215. Use the same Julia version, manifest, one Julia thread, one
BLAS thread and verified tables. The complete command for the trial is

    bin/titan run z19 --existing-cache --cloud-msun 20000 --nz 209 --core-cells 4 \
        --refine-log 35 4 --grade-log 4 --inner-rsun 0.02316917068133499 \
        --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir --reconstruct-ir \
        --support-msun 72.48364088190752 --h2-iteration midpoint_secant --h2-local-start \
        --h2-opaque-core --precond-lw --correct-thermal-groups --h2-tables "$LIT" \
        --h2-spectrum racppk --compensated-density --compensated-exchange \
        --compensated-atomic-lines --out "$OUT" --every 1 --snap 1 --steps 2 --wall 1200 --until 3.15576e14

## Geometry

Let N be the half-width and P the number of subdivisions chosen by
--refine-log. The original interval contains N shells of log width h
followed by N of width Ph. Integrate the linear width profile from h
to Ph over the same 2N indices. Relative to the left endpoint, the
fraction of the total log span reached at face offset q is

    [q + (P−1)q²/(4N)] / [N(1+P)].

This preserves both endpoint radii. It changes only the interior faces.
Apply grading before optional nested refinement. The trial uses N = P = 4,
the equal-count comparison from the [smooth infall benchmark](https://github.com/yipihey/titan.jl/commit/5900d912).
The interval covers shells 141–148, from 151.38 to 550.97 solar radii.
This leaves the original sampling near the shock unchanged and ends
well inside the radius used for the initial pressure fit.

With the actual stored radii, the smooth infall reference gives a peak
gravitational power deficit of 23.22% in the abrupt case and 7.20% in
the graded case across these eight inner faces. The gravity plus kinetic
increments over this interval are −0.04784 and −0.03320 in units of
GM₀ divided by the inner radius. These are instantaneous spatial
operator checks on prescribed free fall. Only the coupled comparison
can measure the effect on actual temperatures.

## Verification

Run these checks from the repository root with Python 3.11 or later,
h5dump on PATH, BASE the abrupt control directory and OUT the trial.

    bin/titan test smoke
    python3 -B -m unittest discover -s test -p test_supervisor.py
    PYTHONPATH=scripts python3 -B -m unittest discover -s docs/verification/grid-band -p 'test_*.py'
    PYTHONPATH=scripts python3 -B docs/verification/grid-band/grade.py "$BASE" "$OUT" > grade.csv

The script requires matching run arguments apart from output and
grading, the same version and thread count of Julia, and equal source
hashes except for the supervisor, experiment argument parser and ABN02
initializer. It checks the boundary and configurations, both parts of
the clock, the exact set of coincident faces and the prescribed widths.
It also verifies mass against independent shell volumes and checks the
same five Explorer fields as the nested comparison.

Combine the eight shells into a common volume. Elsewhere compare
individual shells. Report signed trial minus control at the largest
absolute difference and also over the combined interval. Compare
enclosed mass and velocity at common outer faces. Use volume weighting
for density and group 1 radiation energy density, mass weighting for
temperature and the fraction of hydrogen nuclei bound in H₂. Velocity
is in cm/s and H₂ is an absolute fraction difference. Other differences
are relative. Aggregation can conceal internal structure. Use a common
enclosed mass coordinate for detailed comparisons within the ramp.

## Pilot result

Both grids accepted steps of 2e6 and 3e6 seconds without retries. Newton
iteration counts were 9 and 7 and GMRES counts were 12 and 8. The
initial support fractions were 0.7342311881111486 and 0.7342311881111490
at the same match mass. [At step 2](grade.csv) the maximum relative
differences in gas temperature and mean density were 7.35e−13 and
3.67e−12 or less. The largest velocity difference was 4.25e−8 cm/s.
The signed energy imbalances in the graded case were +4.27e34 and
−1.36e34 erg against 6.33e41 and 9.49e41 erg of flux work.

The graded first advance took 312.46 s including compilation. Its second
advance took 16.33 s and allocated 444 MB. Process peak RSS was 6.89 GB.
The abrupt second advance took 16.40 s and allocated 444 MB. One step
after startup does not establish sustained throughput. Exclude step 7270
of the separate after7274 IR experiment from performance comparisons
because it yielded its core during these checks.

Step 2 graded checkpoint SHA-256 is
`7342acf43952ec5f2b465cea7f2df19dfdef5eb420d350e280c56ad5dc72a2af`.
The pilot covers 1.39e−7 of the original central free-fall time. Resume
to the [same 3.75 free-fall times](README.md#next-common-clock) as
the other grid trials. Pass both final step numbers to grade.py in
control, trial order even if they differ. This next target is still
before the accretion shock. Testing precursor cooling needs a later
comparison through the onset and passage of infalling gas at the
spacing change, with energy and momentum budgets at matched mass.
