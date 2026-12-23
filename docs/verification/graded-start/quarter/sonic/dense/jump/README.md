# Does the sonic marker track a thin gas shock?

The [finite-volume check](layer/README.md) measures storage, transport
and heating in the same region over Run 108 step 689.

The first inward sonic crossing fails a simple moving discontinuity
test on all three grids. A shock could be displaced from that marker,
broadened over multiple cells or embedded in a time-dependent radiative
layer. Extending the six-face search alone would give a radius without
establishing which of these descriptions applies.

## Gas flux comparison

Start from the [dense histories](../README.md). Locate the zero of
−u minus the smaller adjacent sound speed by linear interpolation
between the first supersonic face and its inner neighbour. Estimate
its outward speed D by differentiating the quadratic through three
consecutive radii at the middle time, using the actual unequal steps.
Left and right are the individual secant speeds. These measure temporal
sensitivity, without providing statistical uncertainty bounds.

For each shell take the mean of its two face velocities and set
v = u − D. Use the solver's gas pressure and specific internal energy
from build_old_stage, including the saved radiation and column inputs.
In a locally planar, infinitesimally thin gas shock without other
energy or stress fluxes the following three fluxes must agree.

| Flux | Expression | Units |
|---|---|---|
| Mass | ρv | g cm⁻² s⁻¹ |
| Momentum | P + ρv² | dyn cm⁻² |
| Gas energy | ρv(e − e_outer + P/ρ + v²/2) | erg cm⁻² s⁻¹ |

Report inner minus outer divided by the larger absolute flux. Subtract
the same outer specific energy on both sides so a large binding-energy
offset cannot dominate the comparison. When mass flux differs, the
energy defect depends on this choice. The independent mass test
therefore comes first.

Median absolute differences in percent follow. Offset zero samples
the two cells sharing the first supersonic face. Offset one moves
each sample one more shell away. Sample counts are per offset.
The grid histories cover different physical times and sample widths.
These medians do not establish a convergence order.

| Run | Steps | Offset | Mass | Momentum | Gas energy |
|---|---:|---:|---:|---:|---:|
| [106](101.csv) | 36 | 0 | 49.2 | 62.9 | 77.9 |
| 106 | 36 | 1 | 78.8 | 94.9 | 93.3 |
| [107](137.csv) | 27 | 0 | 32.6 | 45.7 | 58.5 |
| 107 | 27 | 1 | 65.1 | 81.1 | 83.6 |
| [108](209.csv) | 54 | 0 | 19.0 | 27.0 | 40.7 |
| 108 | 54 | 1 | 44.3 | 58.3 | 66.9 |

For the adjacent samples, the speed required to match mass flux,
(ρᵢuᵢ − ρₒuₒ)/(ρᵢ − ρₒ), was more inward than both one-sided speed
estimates at every step. At Run 108 step 689 the interpolated marker
is at 0.7265 solar radii and travels at −2.75 km/s. Matching mass
would require −7.37 km/s. That choice leaves a 30.6% momentum
mismatch and changes the outer inward Mach number from 1.37 to 0.93.

These are snapshot tests of a thin gas jump. They are **not a
conservation error estimate for Titan**. A finite spherical layer
can store mass and energy. Gravity, geometry, viscosity, turbulence,
radiation and convection can all matter across it. The CSV records
turbulent pressure, radiation energy density, continuum flux, H₂
excess flux and combined convection and conduction flux for context.
These terms are in the simulation frame and are not added to the
moving gas fluxes. Line and convective powers come from Float32
explorer frames and are divided by the shell midpoint area. Units
are cgs except r_solar. Mach numbers are positive for inward flow.

## Reproduction

Use the three parent commands for graded_surface.jl with --flux
appended after the last step. Use fresh directories. The first and
last audited states supply the neighbours for the time derivative.

```sh
python3 -B scripts/graded_jump.py "$F" "$f" > 101.csv
python3 -B scripts/graded_jump.py "$J" "$j" > 137.csv
python3 -B scripts/graded_jump.py "$Q" "$q" > 209.csv
python3 -B -m unittest test.test_graded_jump test.test_graded_surface
```

The tests include an ideal gas Mach 3 shock under velocity and energy
offsets and an independent elimination of the mass-matching speed.
Exclude Run 107 step 1066 from timings as it yielded its CPU slot.
