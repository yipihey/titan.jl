# Central collapse on three nested grids

[Data and checkpoint hashes](core.csv) for Runs 106, 107 and 108 use
the same sphere of radius 1.6118792043e9 cm, enclosing one, two or four
cells respectively. [Startup](../README.md) describes the refinement and
the small differences introduced by fitting the initial pressure.
All three runs here use CPU transfer. The [Metal interval](../../../graded-transfer/cloud209/metal/predictor/batches/README.md)
overlaps the 209-shell crossing at 10¹⁷ cm⁻³.

| log₁₀ n_H (cm⁻³) | Cells in grid | T (K) | 2 n_H₂/n_H | Face velocity (cm/s) | Pressure / inward gravity |
|---:|---:|---:|---:|---:|---:|
|12|101|1255.64|0.922994|−0.6294|0.929|
|12|137|1255.67|0.922997|−0.6294|0.848|
|12|209|1255.63|0.922989|−0.6295|0.835|
|15|101|2025.67|0.921394|−22.21|0.931|
|15|137|2025.75|0.921379|−22.19|0.830|
|15|209|2025.78|0.921366|−22.19|0.812|
|17|101|2592.68|0.869932|−225.00|0.974|
|17|137|2600.89|0.865988|−234.06|0.853|
|17|209|2603.48|0.864772|−236.36|0.826|
|18|101|3202.69|0.740692|−661.48|0.982|
|18|137|3211.77|0.735590|−708.80|0.865|
|18|209|3214.43|0.734048|−722.70|0.842|
|19|101|4125.97|0.561834|−1913.03|0.996|
|19|137|4139.61|0.555334|−2105.82|0.895|
|19|209|4143.40|0.553404|−2160.76|0.872|

At 10¹⁸ cm⁻³ the two finer grids differ by 2.66 K, 0.00154 in
molecular fraction and 13.9 cm/s in infall speed. The pressure ratio
shifts by 0.023 even on this last refinement. Dual masses and pressure
stencils change with the grid. Advection contributes −0.00128 cm/s²
on Run 108, larger in magnitude than gravity at that face. A pressure
ratio near unity alone cannot establish hydrostatic equilibrium.

At this crossing the innermost cell on Run 108 is 0.000212 K hotter
than its neighbor. The two bracketing checkpoints give 0.000195 and
0.000217 K. The first coarse sphere is 0.000932 K hotter than the next
coarse shell. These samples show no large central temperature spike.
At 10¹⁹ cm⁻³ the native Run 108 contrast reaches 0.00306 K while the
common sphere is 0.01106 K hotter than its adjacent shell. The latter
contrast is 0.01032 and 0.01092 K on the other grids. The two finer
grids still differ by 55 cm/s in infall speed and 0.0235 in pressure
ratio. These samples cannot exclude transients between crossings.

## Fixed-face velocity and momentum

[Force records](forces.csv) use both checkpoints at each crossing.
For face velocity u and dual mass M (half the sum of adjacent shell
masses), the saved net acceleration is d(Mu)/dt divided by M. The
Eulerian velocity rate is therefore net − u(dM/dt)/M. Reconstruct
dM/dt as half the difference of outward mass fluxes one face to either
side. The independent reconstruction uses the graded density flux
and harmonic velocity slope in 471c4992, c345dfc6 and 682e39d6.
It reproduces the stored Float32 momentum advection at all 30 endpoints.
Later solver revisions with a kinetic energy limiter require a separate
check. These results apply to the pinned runs.

At the 209-shell 10¹⁹ crossing, endpoint means in cm/s² give −0.013203
for net and +0.009007 for the mass correction. Their sum is −0.004195.
The actual face velocity change divided by elapsed time is −0.004194.
Across all 15 brackets the endpoint mean rate differs from the measured
secant by at most 0.081% and the mean mass rate by at most 0.119%.
Endpoint averaging is a temporal quadrature check, distinct from the
solver's TR-BDF2 stage integration.

### Geometry tests at the shared radius R

Assume uniform density, pressure P₀ − C r² averaged over shell volumes,
and velocity proportional to −r. Define A as the discrete pressure
acceleration divided by 2 C R / ρ. With radial bounds a and b around R,
A = 3 R (⟨r²⟩outer − ⟨r²⟩inner)/(b³ − a³). Define B as the discrete
momentum transport including the mass correction divided by −u²/R.
For this linear inflow the harmonic slopes are exact. Using x=a/R and
y=b/R, B = 3 [(1+x³)(1−x)+(1+y³)(y−1)] / [2(y³−x³)].
Both expressions approach unity as both widths shrink at fixed R.

| Grid | A | B | Measured transport / (−u²/R) at 10¹⁹ | Pressure / inward gravity / A at 10¹⁹ |
|---:|---:|---:|---:|---:|
| 101 | 1.04011 | 1.33692 | 1.33729 | 0.95773 |
| 137 | 1.08194 | 1.00519 | 1.00553 | 0.82733 |
| 209 | 1.05362 | 0.95306 | 0.95316 | 0.82728 |

The measured transport ratio agrees with B to within 0.0475% across
all crossings. The 137-shell grid happens to give a closer value to
unity here. The pressure ratio divided by A agrees closely on the two
finer grids at 10¹⁹. The actual pressure includes the turbulent term
and need not follow a quadratic shell average. This test isolates a
possible geometric explanation. No force has been rescaled in Titan.
A momentum change must also preserve pressure work and kinetic energy
accounting. The [spacing study](spacing/README.md) tests the transition
around R and the separate first-face bias.

Columns matched_rate and matched_transport use the original matching
weights. The unprefixed forces, mass, mdot, u, correction and
velocity_rate are arithmetic endpoint means. du_dt and dm_dt are
secants. All dimensional quantities use cgs units.

## When does the fine grid pull ahead?

The first nonoverlapping crossing intervals among the sampled levels
on the two finer grids occur at 10¹⁸ hydrogen nuclei/cm³. Positive
values below mean Run 108 arrives earlier than Run 107. The last
three levels use the [dense checkpoints](dense.csv) and their
[fixed-face rates](dense_forces.csv).

| log₁₀ n_H | Interpolated lead (s) | Range from checkpoint brackets (s) |
|---:|---:|---:|
| 17 | 26158 | −334226 to 64191 |
| 18 | 72319 | 27279 to 158441 |
| 19 | 94885 | 59201 to 103497 |
| 20 | 105646 | 101151 to 118263 |
| 21 | 111395 | 107598 to 113025 |
| 22 | 117553 | 116660 to 119194 |

For each grid take the crossing delay relative to F and subtract
weight × dt to recover the left endpoint. Add dt for the right.
Subtract opposite endpoints across grids. The ranges allow any
crossing within each recorded interval. They exclude integration
and mesh errors. The 118306 s lead at the [sampled peak](../../../graded-transfer/options/cloud209/branch/README.md#first-hot-central-maximum)
falls inside the final range. Nearly all of that lead is already
present before the Run 110 solver switch at step 681.

At 10²² cm⁻³ all three shared faces still have inward gas velocities.
Only Q shows slowing infall. Its pressure minus gravity magnitude
is +0.345 cm/s² compared with +0.117 on J. Including transport and
the changing dual mass gives +0.058 versus −0.117 cm/s². Independent
velocity secants give +0.046 versus −0.114. The secants average
different time intervals. The sign disagreement between grids
precludes claiming a converged acceleration from similar temperatures.
The [hot chemistry warning](../../dissociation/core/README.md) applies
to the instantaneous molecular source columns.

### How far does the change in acceleration extend?

The [infall history](infall.csv) spans 7.5e21 through 2e22 H nuclei/cm³
in the common central sphere. At all eight original faces inside
10¹⁰ cm the velocity becomes more negative, reaches a single sampled
minimum and then becomes less negative. Gas flows inward throughout.
Each minimum is at one of the two samples bracketing the change in
sign of the force-derived velocity rate.

| Run | Fastest sampled infall at face 1 (cm/s) | Face 1 acceleration sign change (s) | Face 8 sign change (s) |
|---|---:|---:|---:|
| 106 | 15334 | 11832 to 13149 | 13149 to 14365 |
| 107 | 20082 | 9181 to 10315 | 9181 to 10315 |
| 108 | 22119 | −2329 to −1095 | −2329 to −1095 |

Times are relative to each grid's own interpolated 10²² crossing.
The acceleration change on Run 108 precedes that crossing even
at 9.836e9 cm. Its timing differs across grids even after removing
the earlier clock offset.

At face 1 and 10²², pressure plus gravity changes from +0.117
on Run 107 to +0.345 cm/s² on Run 108. The corresponding transport
terms including the dual mass correction change from −0.233 to
−0.288 cm/s². The pressure excess accounts for the change of sign.
At 2e22 the accelerations are both positive (+0.247 and +0.440 cm/s²)
while speeds differ by only 2.0% relative to Run 107. The grids
still disagree on the magnitude of the acceleration. These samples
cannot separate pressure discretization from differences in the evolved
thermal and chemical profiles.

Face numbers count outward from 1 at the first nonzero original
radius. The table uses cgs units, instantaneous endpoint rates and
the same dual mass convention as above. Interpolate linearly in nH
for the comparisons at specified density. The step windows are
632–660, 630–652 and 638–668 respectively.

### Does pairing fine shells preserve gravity–pressure balance?

No. The [paired-shell comparison](projection.csv) separates the effect
of changing how pressure is sampled from a difference between two
evolved runs. At 10²² hydrogen nuclei/cm³ on the first shared face,
Run 108's pressure acceleration increases from 10.401 to 11.058 cm/s²
when the fine shells are paired. Even if the fine-grid pressure force
exactly balanced gravity, pairing would add 0.618 cm/s² here. The
apparent increase of 0.657 cm/s² is mostly due to the projection.

| Face | Actual pairing shift | Shift for balance | Run 108 paired excess | Run 107 native excess |
|---|---:|---:|---:|---:|
| 1 | +0.657 | +0.618 | +0.384 | +0.117 |
| 8 | −0.470 | −0.455 | +2.048 | +0.890 |

Values in cm/s² at 10²². Excess is the outward pressure acceleration
above the balancing value on the same representation. At the first
face, shell spacing changes from linear radius to logarithmic radius.
The sign of the shift reverses on faces 2–8. Across all eight faces
at 1, 1.4 and 2 times 10²², the balancing shift is 94.0–97.8% of
the actual pairing shift for Run 108. That ratio does **not** measure
the fraction of the difference between runs attributable to the grid.
The paired excess exceeds Run 107's native excess in all 24 samples.
This leaves a difference in evolved pressure support, which may itself
reflect accumulated discretization effects.

For each endpoint reconstruct the gas plus turbulent pressure drop
from the saved pressure acceleration times dual mass divided by face
area. To compare the volume means of two pairs, add to the shared
drop the preceding drop weighted by the innermost shell's share of
the inner volume and the following drop weighted by the outermost
shell's share of the outer volume. Multiply by area and divide by the
new dual mass. Repeat with minus the fine gravity acceleration as
input to obtain paired_balance. This linear operation needs no absolute
pressure reference. The null test uses the same fine masses and gravity.
It tests only pressure against gravity, excluding all other forces.

Unprefixed values come from the finer run indicated by nz. Coarse
values use the independently evolved next coarser run. Transport
includes the changing dual mass term. For paired_transport sum the
fine masses, keep the shared velocities and reevaluate the original
inflow stencil. Interpolate endpoint results in common central density.
All radii are in cm. The comparison uses Float32 force diagnostics,
without recomputing an EOS from averaged primitive variables or
altering the simulation.

### Which pressure terms differ?

The temperature contribution to the gas pressure gradient is larger
on Run 108 at all 24 matched samples. The density contribution offsets
much of it. The composition contribution reinforces it. The direct
turbulent pressure drop is zero at the sampled faces. This does not
exclude effects of convection on the earlier thermal evolution.

| Central nH (cm⁻³) | Face | Density | Temperature | Composition | Total |
|---:|---:|---:|---:|---:|---:|
| 1e22 | 1 | −0.222 | +0.387 | +0.064 | +0.229 |
| 1e22 | 8 | −0.919 | +1.884 | +0.316 | +1.281 |
| 2e22 | 1 | −0.852 | +0.958 | +0.083 | +0.189 |
| 2e22 | 8 | −3.267 | +4.365 | +0.344 | +1.441 |

[Differences](pressure_delta.csv) are Run 108 minus Run 107 in cm/s².
At each [endpoint](pressure_terms.csv) rebuild the original gas and
turbulent pressures and verify that the total acceleration rounds
to the saved Float32 value. For gas pressure replace outer-shell
inputs with inner-shell inputs in four groups. These are density,
temperature, all chemical and nuclear abundances, and the radiation
field together with shell thickness and shielding columns. Evaluate
all 16 combinations in that run's EOS. Both original pressures must
match exactly. Average the incremental changes over all 24 possible
orders and multiply by the native face area over dual mass. Add the
turbulent pressure term separately. Interpolate in common central
density before subtracting the two runs.

The field term differs by less than 2.38e−8 cm/s². It measures only
the direct effect on gas pressure. Radiation force and radiative heat
transport are separate. The largest absolute closure error is below
2.9e−14 cm/s². The split allocates interactions symmetrically. It
cannot determine why the temperature gradients evolved differently.
In particular the native stencils and dual masses differ.

Use the original Julia projects c345dfc6 (srcJ) and 682e39d6 (srcQ)
and the archived line and CIA tables (LIT). Exclude Run 107 step
1153 from timing comparisons because the offline checks borrowed
its CPU slot.

### Temperature and heating in identical radial bands

The [matched profiles](inner_heat.csv) average two Run 107 cells or
four Run 108 cells into each of the first nine original shells. When
the first shell reaches 10²² hydrogen nuclei/cm³, its temperature
exceeds the ninth shell's by 1022 K and 1168 K respectively. At
2e22 the gaps are 2289 K and 2594 K. Interpolating mass-weighted
temperature directly instead of interpolating mass and mass times
temperature separately changes the inter-run difference in these gaps
by less than 1.2 K.

The local comparison samples each shell when its own mean density
crosses the target. At 1e22 the ninth shell is then **hotter** than
the first by 341 K on Run 107 and 132 K on Run 108. These are
different times and different gas parcels. A single temperature
versus density relation does not reproduce the observed profiles.

The [integrals](inner_integrals.csv) span the doubling of the first
shell's density from 1e22 to 2e22. Run 107 takes 18897 s and Run 108
takes 17695 s. Compression dominates the heating in both shells.
Advection accounts for 69% of the change between runs in the
**difference** in heating between those shells.

| Integrated specific heating, first minus ninth (10¹⁰ erg/g) | Run 107 | Run 108 | Change |
|---|---:|---:|---:|
| Advection | 13.695 | 16.557 | +2.862 |
| Compression | 5.258 | 6.094 | +0.836 |
| Compatible gravity work | −0.591 | −0.155 | +0.436 |
| All terms | 18.356 | 22.494 | +4.137 |

Advection removes more specific energy from the ninth shell than
from the first. The change can reflect both the evolved inflow and
the numerical transport stencil. It cannot by itself establish a
numerical error or explain a particular fraction of the temperature
difference. Composition affects the conversion from energy to temperature.

Use the [endpoint gas equation](heating/README.md) with positive rates
into gas. Sum shell powers and divide by band mass at each checkpoint.
Interpolate these specific rates in central density at the boundaries
and integrate in time by trapezoids. Keeping every second interior
sample changes the total contrast difference from 4.137 to 4.142
in the table units. This tests sampling sensitivity only. The integral
of mass-weighted local specific energy rates omits changes in the
weighting itself. It is neither a conserved volume budget nor a
TR-BDF2 stage integral.

In the profiles, seconds start at the first extracted checkpoint,
volume is in cm³, T and T_direct are in K, and powers per gram are
in erg/g/s. Stride 1 uses every interior sample. Exclude Run 107
step 1155 from performance comparisons because it yielded its core.

### What drives the advection difference?

The [fixed-profile replay](advection.csv) follows the same density
doubling. Changing only the evaluation grid and averaging Run 108's
inputs onto Run 107's shells changes its integrated advection contrast
by 0.30%. Exchanging specific internal energy profiles between runs
nearly exchanges the contrasts.

| Flow and clock | Energy profile | Grid | First minus ninth (10¹⁰ erg/g) |
|---|---|---:|---:|
| 107 | 107 | 137 | 13.695 |
| 108 | 108 | 209 | 16.557 |
| 108 | 108 | 137 | 16.607 |
| 107 | 108 | 137 | 16.565 |
| 108 | 107 | 137 | 13.728 |

On the common grid the effect of exchanging energy profiles is
2.870 or 2.878 in these units, depending on which flow is held
fixed. With the same energy profile the two flows and clocks differ
by at most 0.042. Different durations can compensate for different
infall speeds. This experiment isolates the instantaneous transport
operator integrated over saved states. Earlier numerical transport
can still have shaped the energy profiles. Replacing an input to a
flux calculation does not produce a self-consistent evolution.

The native replay reconstructs the signed mass flux and specific
internal energy at both faces using the graded limiter. Subtract the
cell's specific energy from each face value before multiplying by the
mass flux. Take inner minus outer, sum over each band and divide by
band mass. All 1404 native shell powers agree with the original
residual diagnostic within 1e−14 relative error. The CSV records
the count and largest relative error per band.

Pair fine shells by summing their volumes, mass and internal energy,
retaining velocities at the common faces. In the swapped columns
retain density, velocity and clock from nz. Interpolate the other
run's specific energy linearly in common central density before
reconstructing the face values. The conservative column interpolates
shell energy and mass separately before dividing. This changes the
two swapped contrasts by less than 0.007 in the table units. The
CSV integrals are in erg/g and elapsed time is in seconds.

### Which part of the specific energy differs?

In the [matched profiles](energy_profile.csv), compare band 1 minus
band 9 and then subtract Run 107 from Run 108. The inter-run
contrast is already present during molecular dissociation. It grows
strongly as the gas ionizes. The samples do not locate an exact onset.

| Central nH (cm⁻³) | Energy contrast difference (erg/g) | H₂ binding | H ionization |
|---|---:|---:|---:|
| 1e19 | 9.87e6 | 1.03e7 | 17.3 |
| 1e20 | 1.68e8 | 1.48e8 | 7.98e4 |
| 1e21 | 2.91e9 | 4.15e8 | 8.76e8 |
| 1e22 | 4.74e10 | 1.68e9 | 2.98e10 |

For each pinned checkpoint recompute Titan's gas specific energy e
and species densities. Relative to neutral H atoms, binding is
−D₀ n(H₂)/ρ and ion is χ_H n(H⁺)/ρ. Inventory tracks the absolute
neutral reference E₀,H times the combined number density of H and D
nuclei divided by ρ. These terms are already in the EOS. The remaining
energy includes particle motion, excitation, nonideal effects and
other species. Sum mass times each value before interpolating and
dividing by interpolated mass. The direct column interpolates the
band mean e instead. Both estimates give the same sign at the four
tabulated densities. The small earlier contrasts are sensitive to
cancellation and density matching.

Over the 1e22 to 2e22 doubling, the [advected energy](advected_energy.csv)
contrast difference of 2.862e10 erg/g contains 1.794e10 from H
ionization (62.7%) and 9.461e8 from H₂ binding (3.3%). Use the face
interpolation weight of **total** specific energy for each component,
so contributions add even when their slopes oppose one another.
These are contributions to transport with the realized limiter.
They do not measure local chemical heating or validate the
[instantaneous ionization rates](../../dissociation/core/ions.md).
No chemical source was added. The Run 107 worker lent its core
during step 1161, which should be excluded from timing.

### Does atomic hydrogen lag differently on the two grids?

The [72 shell samples](atomic_balance.csv) show little evidence for
different departures from atomic balance. At fixed local conditions,
the largest absolute change from the saved H⁺ fraction to the atomic
balance root is 7.78e−8. After matching bands, the **difference**
between runs changes by less than 2.87e−10 in all six comparisons.
Exchanging the mean temperatures accounts for 88.8–94.1% of each
signed difference. This points to the thermal histories rather than
a large difference in atomic relaxation at these samples.

| Central nH (cm⁻³) | Band | ΔT (K) | ΔH⁺ fraction | Temperature contribution | Density contribution |
|---|---:|---:|---:|---:|---:|
| 1e22 | 1 | +80.1 | +0.001625 | +0.001529 | 0 |
| 1e22 | 9 | −66.0 | −0.001431 | −0.001283 | −0.000048 |
| 1.4e22 | 1 | +102.1 | +0.001879 | +0.001744 | 0 |
| 1.4e22 | 9 | −97.0 | −0.001990 | −0.001767 | −0.000009 |
| 2e22 | 1 | +123.9 | +0.001856 | +0.001658 | 0 |
| 2e22 | 9 | −180.9 | −0.003072 | −0.002783 | +0.000110 |

For each endpoint, solve S n(H) = R n(H⁺) with the archived
collisional-radiative model. Recompute the electron density and
effective coefficients S and R after each change of ion fraction.
Hold the other abundances, radiation, path length and columns fixed.
Bracket the crossing halfway from the saved fraction to each physical
limit and bisect to adjacent Float64 values. The actual column is
forward minus reverse divided by their sum at the saved state.
This is a conditional atomic root. The full chemical source also
includes [deuterium exchange](../../dissociation/core/atoms.md#deuterium).
The measured offset cannot by itself be interpreted as a delay.

For the [contrast table](atomic_delta.csv), multiply each shell's
temperature or density by the ratio of the other run's band mean
to its own at matched central density. Apply that same ratio to both
bracketing endpoints. Use the original mass weights, then average
the two orders of exchanging inputs and both directions with signs
oriented as Run 108 minus 107. The remaining column includes the
other fixed inputs and differences within bands. Matching the first
band fixes its mean density by construction. No input was changed
in either simulation. Exclude Run 107 step 1164 from timings because
the calculation borrowed its CPU slot.

## Measurement

Match mean hydrogen nuclei density X M/(m_H V) with X = 0.75 and
m_H = 1.6735575e−24 g. Starting at the first central cell crossing,
check the preceding common mass and advance until the sphere brackets
the target. Interpolate linearly in enclosed gas mass across adjacent
checkpoints. Sum shell integrals before deriving mass-weighted T and
hydrogen fractions. Native cell values use density weighting in the
same interpolation. The adjacent shell is the next original shell.
The signed accelerations (cm/s², outward positive) come from saved
Float32 face diagnostics. Delays use both parts of each clock relative
to Run 106. Shell powers and chemical rates are integrated over the
sphere, in erg/s and molecules/s respectively.

Temperature varies by about 27 K and 47 K across the last two Run 108 brackets.
This span gives the sampling scale, not an error estimate. Separate
temporal refinement is needed to assign spatial convergence order.
The short hybrid replay's temperature and abundance differences are
much smaller than these mesh differences. That comparison does not
bound accumulated GPU drift.

Run from the repository root with Python 3.11+, h5dump and a fresh output path.

```sh
python3 -B scripts/graded_core_convergence.py "$F" "$J" "$Q" "$out" 12 15 17 18 19
cmp "$out" docs/verification/graded-start/quarter/collapse/core.csv
python3 -B scripts/graded_force_rate.py "$F" "$J" "$Q" "$out" > "$forces"
cmp "$forces" docs/verification/graded-start/quarter/collapse/forces.csv
python3 -B scripts/graded_core_convergence.py "$F" "$J" "$Q" "$out.dense" 20 21 22
cmp "$out.dense" docs/verification/graded-start/quarter/collapse/dense.csv
python3 -B scripts/graded_force_rate.py "$F" "$J" "$Q" "$out.dense" > "$forces.dense"
cmp "$forces.dense" docs/verification/graded-start/quarter/collapse/dense_forces.csv
python3 -B scripts/graded_infall_peak.py "$F" "$J" "$Q" > "$out.infall"
cmp "$out.infall" docs/verification/graded-start/quarter/collapse/infall.csv
python3 -B scripts/graded_pressure_projection.py "$J" "$Q" "$out.infall" > "$out.projection"
cmp "$out.projection" docs/verification/graded-start/quarter/collapse/projection.csv
mkdir "$out.terms"
cp "$out.infall" "$out.terms/infall.csv"
julia --project="$srcJ" --startup-file=no -t1 scripts/graded_pressure_terms.jl "$LIT" "$J" "$out.terms/J.csv"
julia --project="$srcQ" --startup-file=no -t1 scripts/graded_pressure_terms.jl "$LIT" "$Q" "$out.terms/Q.csv"
(cat "$out.terms/J.csv" && tail -n +2 "$out.terms/Q.csv") > "$out.terms/pressure_terms.csv"
python3 -B scripts/graded_pressure_terms.py "$out.terms" > "$out.terms/pressure_delta.csv"
cmp "$out.terms/pressure_terms.csv" docs/verification/graded-start/quarter/collapse/pressure_terms.csv
cmp "$out.terms/pressure_delta.csv" docs/verification/graded-start/quarter/collapse/pressure_delta.csv
mkdir "$out.heat"
julia --project="$srcJ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_wall_heat.jl "$LIT" "$J" "$out.heat/J" 630 652 1 18
julia --project="$srcQ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_wall_heat.jl "$LIT" "$Q" "$out.heat/Q" 638 668 1 36
python3 -B scripts/graded_inner_heat.py "$out.heat" > "$out.heat/inner_heat.csv"
python3 -B scripts/graded_inner_heat.py "$out.heat" --integrate > "$out.heat/inner_integrals.csv"
cmp "$out.heat/inner_heat.csv" docs/verification/graded-start/quarter/collapse/inner_heat.csv
cmp "$out.heat/inner_integrals.csv" docs/verification/graded-start/quarter/collapse/inner_integrals.csv
python3 -B -m unittest test.test_graded_inner_heat
mkdir "$out.profiles"
julia --project="$srcJ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_surface.jl "$LIT" "$J" "$out.profiles/137" 633 662 --flux
julia --project="$srcQ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_surface.jl "$LIT" "$Q" "$out.profiles/209" 640 696 --flux
python3 -B scripts/graded_inner_advection.py "$out.profiles" "$out.heat" > "$out.advection"
cmp "$out.advection" docs/verification/graded-start/quarter/collapse/advection.csv
python3 -B -m unittest test.test_graded_inner_advection
data=docs/verification/graded-start/quarter/collapse
mkdir "$out.energy"
julia --project="$srcJ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_energy_profile.jl "$LIT" "$J" "$data" "$out.energy/J.csv"
julia --project="$srcQ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_energy_profile.jl "$LIT" "$Q" "$data" "$out.energy/Q.csv"
python3 -B scripts/graded_energy_profile.py profiles "$out.energy" "$data" > "$out.energy/profile.csv"
python3 -B scripts/graded_energy_profile.py advection "$out.energy" "$out.heat" > "$out.energy/advected.csv"
cmp "$out.energy/profile.csv" "$data/energy_profile.csv"
cmp "$out.energy/advected.csv" "$data/advected_energy.csv"
python3 -B -m unittest test.test_graded_energy_profile
mkdir "$out.atomic"
julia --project="$srcJ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_atomic_balance.jl "$LIT" "$J" "$data" "$out.atomic/J.csv"
julia --project="$srcQ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_atomic_balance.jl "$LIT" "$Q" "$data" "$out.atomic/Q.csv"
(cat "$out.atomic/J.csv" && tail -n +2 "$out.atomic/Q.csv") > "$out.atomic/atomic_balance.csv"
cmp "$out.atomic/atomic_balance.csv" "$data/atomic_balance.csv"
cp "$out.heat/inner_heat.csv" "$out.atomic/inner_heat.csv"
python3 -B scripts/graded_atomic_balance.py "$out.atomic" > "$out.atomic/atomic_delta.csv"
cmp "$out.atomic/atomic_delta.csv" "$data/atomic_delta.csv"
python3 -B -m unittest test.test_graded_atomic_balance
python3 -B -m unittest discover -s test -p test_graded_force_rate.py
python3 -B -m unittest discover -s test -p test_graded_core.py
```
