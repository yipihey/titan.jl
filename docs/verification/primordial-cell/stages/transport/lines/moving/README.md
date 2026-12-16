# Does weak Lyman–Werner radiation set the cost of a moving cloud?

The [longer moving-shell calculation](turn/README.md) follows the
first mass shell through three reversals and tests restart and
refinement during the initial pressure change.

**Keep the strict final checks.** The Lyman–Werner (LW) band sometimes
had the largest residual, but increasing its relative allowance from
10⁻⁸ to 10⁻⁶ in eligible shells saved zero Newton corrections in nine
comparisons. Reusing a corrected starting guess between H₂ line updates
saved 210 of 449 corrections with the original tolerances.

[Matched results](results/comparisons.csv) · [All substeps](results/steps.csv) ·
[Every relaxed shell](results/relaxed.csv) · [Timers](timings.csv) ·
[Archived fields](trials.tar.xz)

## Which work can we save?

Each row below starts independently at a Run 69 checkpoint. Integrate
the next checkpoint duration in one, two or four equal substeps.
Counts include all H₂ coupling passes. Times cover the one-substep cases
only, in seconds.

| Start | Strict corrections | Guarded LW | Strict reuse | Strict s | Guarded s | Reuse s |
|---|---:|---:|---:|---:|---:|---:|
| 254 | 161 | 161 | 90 | 15.83 | 15.74 | 12.01 |
| 260 | 162 | 162 | 87 | 16.87 | 17.01 | 14.17 |
| 292 | 126 | 126 | 62 | 17.95 | 18.85 | 16.65 |
| Total | 449 | 449 | 239 | 50.65 | 51.61 | 42.83 |

Rotate policy order across starts in one Julia process after warmup.
Include input, chemistry, all line iterations and output. Recorded
compilation time was zero. Each timed solution matched its corresponding
batch output byte for byte. Reuse reduced elapsed time by 15.4% over
these three trials and cumulative Julia allocations from 9.16 to
5.37 GB. Peak resident memory was below 1.74 GB per process across
the batches. A single sample per timing on a shared host cannot
establish a precise speedup. None of the policies increases the timestep.

**Guarded LW.** Apply the [same local tests](../../README.md) as the
stationary comparison. Keep all other groups, momentum, total energy
and every chemistry equation strict. A larger backward error was used
26 times across all line passes. The largest actual LW residual was
5.18 × 10⁻⁸ relative to the component scale. The largest equivalent
unshielded exposure of the defect was 1.27 × 10⁻⁹. Temperature, velocity,
radius and H₂ fraction matched the strict solve at all common clocks.

An example from the first pass at 254 illustrates the limitation. At
correction 9 the largest relative defect was 3.58 × 10⁻⁸ in LW.
The largest other defect was still 2.29 × 10⁻⁸. Both required more work.
Late in the collapse even a small direct H₂ response can coexist with
substantial continuum exchange. At 260 the gross LW absorption in
shell 1 during the single step was 17.04 times the input thermal
scale. This includes energy returned through emission. It cannot be
interpreted as net heating or H₂ destruction.

In the step table, exposure uses the larger endpoint field and the
unshielded forward dissociation coefficient integrated over the substep.
Absorption is the absolute continuum sink divided by n_H k_B T_old
using the new hydrogen density. The cool columns restrict both endpoint
temperatures to 10–10,000 K. These are diagnostics. Shielding and the
actual photo rates are evaluated throughout. A weak shell cannot rule
out an arriving front. Retain the [separate guarded prediction test](../../../../../lw-predictor/README.md)
in the native solver studies.

**Strict reuse.** After refreshing the line luminosities, use the previous
iterate to predict the coupled solution. The old state for time storage,
kinematics, gravity and reactions stays fixed. Recheck every equation
with the new source. If necessary form one full Newton correction as a
predictor. When its merit grows, compare with the ordinary fresh start
and choose the smaller merit. Require descent thereafter. Keep all
positivity, shell ordering, line closure and final balance checks.

Demanding monotonic descent from the previous iterate immediately
[stalled at 254](stalled.csv) in LW shell 32 at 1.99 × 10⁻⁴. The new
source first perturbs the energy equation in shell 49. In the successful
prediction the largest scaled residual temporarily reached 2.77 × 10⁻³.
Four corrections including that prediction brought it to 9.87 × 10⁻⁹.
The maximum absolute difference from fresh solves in the H₂ fraction
of hydrogen nuclei was 2.03 × 10⁻⁹ over all common clocks. Temperature
differed by less than 3.50 × 10⁻⁶ K and integrated H₂ escape by less
than 4.03 × 10⁻⁹ relatively.

## Coupled balances and physical resolution

Start from the [same inventories and spectra](../README.md) and now
evolve all 100 Lagrangian shells with gas self-gravity, the static
halo, tensor viscosity, gas pressure and radiation forces. Fix the
origin at zero radius and impose the supplied outer velocity. Update
the H₂ transport on displaced shells with their current velocities.
Use the signed H₂ luminosity differences once in the joint energy balance.
The CMB dipole and the moving boundary work enter the continuum budget.
The comoving surface flux alone includes motion through the CMB and
cannot be read as a stellar luminosity.

Use midpoint velocities and area integrated over the radial displacement.
This lets the outer gas do work even when its radius rounds to its old
value. Split the force work between the two adjacent half shells so the
sum matches the kinetic energy transferred to their shared face.
Backward Euler advances radiation and chemistry with stationary angular
closure. The sparse Newton matrix holds angular factors and exterior
columns fixed and lags material derivatives of radiation work. Six
independent sets of velocity perturbations cover the full reconstruction
stencil. Rebuild the nonlinear equations before acceptance.

Independent reconstruction checks charge, nuclear inventories, swept
volumes, gravity, viscosity, radiation momentum, work, energy and line
powers. Across 79 accepted substeps, the largest scaled local combined
energy defect was 6.90 × 10⁻⁹ or less. The largest whole-cloud defect was
below 3.11 × 10⁻¹³ of summed thermal energy and 1.27 × 10⁻⁶ of the sum
of absolute energy changes and work terms. The maximum momentum defect
was below 9.58 × 10⁻¹⁶. These checks test discrete balances.

**The hot interval remains sensitive to timestep.** At 292, central
temperatures for 1, 2, 4 and 8 strict substeps ended at 54,269, 54,334,
54,401 and 54,441 K. The first moving face ended at −836, −2,963,
−3,932 and −4,275 cm/s. Four versus eight substeps changed the H₂
fraction by up to 1.48 × 10⁻⁴ and local LW energy by 10.4%. The extra
eight-substep test took 60 strict corrections or 49 with reuse. Keep
refining this reversal before interpreting the thermal evolution.

These are short component experiments with fixed shell masses. The
starting checkpoints come from a different evolution with a fixed grid.
H⁻ and H₂⁺ start with zero stored populations. Convection, nuclear
burning, a time-dependent angular solution and the full production
timestep controller are absent. No continuous stellar trajectory or
production speedup is established.

## Reproduce

Use Julia 1.12.6 with one Julia and one BLAS thread, solver checkout
IV at `60adf72d6f6e10e8bcc14a00128c87583cda2a15`, and the H₂ and CIA
tables from the [original Run 69 tests](../../../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md).
Run from the verification checkout with fresh output paths.
The first command verifies hashes and regenerates the tables. The
second also rebuilds the 29 cases, runs the focused solver suite and
repeats the timings. Clock measurements will vary.

```bash
bash test/verify_ion_radhydro.sh "$OUT/check"
bash test/verify_ion_radhydro.sh "$OUT/rebuild" "$IV" "$TABLES"
```
