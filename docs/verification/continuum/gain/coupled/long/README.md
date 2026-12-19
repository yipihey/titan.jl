# A fresh z = 19 cloud with group-specific H₂ continuum

The calculation in 601792e starts from the original z = 19 input,
independent of the [342-step control](../../../freefall/heating/slowdown/budget/README.md).
It uses the multigroup H₂ continuum, compatible gravity work and
relative time error scale 0.005. It does not use the experimental
radiation projection or weighting changes. The time, wall and step
limits are budgets. None define the stellar endpoint.

Use Julia 1.12.6 on arm64 macOS with -O2 and --compiled-modules=existing
via the Julia executable on PATH. Use a fresh directory for RUN,
and the [pinned tables](../../../../h2/tables.toml).

```sh
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 284018400000000 --wall 10800 --out "$RUN"
```

## Before the first difference in the proposed timestep

[Step 57](diagnostics.csv) reached 223,979.284 years and 147.177 K
at the centre. For comparison the [early spectral run](../quarter/README.md)
in f47f5a3 uses the same configuration and boundaries with an earlier
target. The [initial fields](initial.csv) differed in 99 group 2
flux values with a maximum difference of 4.22e−81 erg cm⁻² s⁻¹,
1.41e−16 of the group peak. The two revisions evaluate the exponential
in the Rosseland derivative differently. These weights enter the
initial background dipole. No state was edited to remove this difference.

All 57 accepted HDF5 state trees compared equal. Every [solver field](solver.csv)
except wall time, the [energy histories](conservation.csv), and all 114
[implicit line stages](h2_stages.csv) agreed exactly. The comparison
covers this interval only. It establishes early reproducibility, without
establishing convergence or accuracy later in the collapse.

```sh
cmp "$REFERENCE/config.toml" "$RUN/config.toml"
cmp "$REFERENCE/boundary.toml" "$RUN/boundary.toml"
for i in {1..57}; do
  f=$(printf 'ck/ck_%09d.h5' "$i")
  h5diff -q "$REFERENCE/$f" "$RUN/$f" /state || exit 1
done
```

[SHA-256 digests](prefix.sha256) identify this run's inputs and saved
files. The 601792e checkout passed 245 smoke checks, the two-step
Eulerian check, 31 workflow checks, 12,309 solver checks and 184
production checks at -O0. In the production refinement fixture the
estimated orders were 2.07 and 2.10. The cloud has separate
[refinement limitations](../../../freefall/contraction/trace/rosseland/replay/refinement/README.md).

For step 58 the early run had only 7.5769e10 seconds left to its
requested stop. After a Newton retry it advanced 3.78845614644e10
seconds. The longer run rejected two error estimates and advanced
3.77568364983e10 seconds. The endpoint times differ by 1.27725e8
seconds. Comparing the states at step 58 as if they were simultaneous
would introduce a spurious difference. This is why the exact comparison
ends at 57.

## Pressure and gravity over the first 523,365 years

At step 93 the cloud was still diffuse. The [centre](centre.csv) cooled
from 174.82 to 112.09 K. The maximum density moved from shell 1 at
step 79 to shell 81 at step 93. At the latter step the central density
was 74.1% of the maximum. The [fixed-radius moments](fixed.csv)
distinguish a change in force from a change in the comparison region.

The first radius where density falls below half its central value
can move between shells. Over this interval the number of shells
before the crossing ranged from 80 to 88 and began at 85. Use all
three counts throughout. For N shells, sum over the N−1 faces with
both neighbours in the region. Weight each signed face acceleration
by radius and the mean of the adjacent shell masses. Normalize by
the magnitude of the inward gravity moment, including the halo.
Pressure includes gas and turbulent contributions. The net also
includes gravity, radiation, viscosity and advection. These moments
are measured from the saved Float32 profiles. Fixed radii were checked
at the stored precision. The checks retain the separately recorded
net acceleration and bound discrepancies due to rounding of each term.

| Shells | Outer radius (R☉) | Pressure range | Net range |
|---|---:|---:|---:|
| 80 | 7.486e6 | −3.252 to +4.427 | −4.261 to +3.414 |
| 85 | 2.545e7 | +0.676 to +1.087 | −0.469 to +0.078 |
| 88 | 5.304e7 | +0.531 to +0.761 | −0.468 to −0.286 |

For the inner 80 shells the pressure maximum occurs at 79 and the
minimum at 93. The reversal persists at a fixed radius, even as
the wider 88-shell region has a net inward moment throughout. The
regions exchange mass. The moment is neither the acceleration of
a material shell nor a test of static equilibrium. Check the phase,
amplitude and location of this feature under refinement before
interpreting it physically.

The largest step was 0.0230 of the instantaneous central gas free-fall
time. This ratio does not establish resolution of local sound waves.
The [solver](solver.csv) spent 1,323.3 seconds in the 93 accepted
step calls including retries and 297.0 seconds in the first call
including compilation. Peak process RSS at 93 was 6.13 GB.
The [recorded imbalances](conservation.csv) sum to +5.064e39 erg
versus 9.310e45 erg escaping in H₂ lines. This is a signed sum and
can hide cancellation. It uses the recorded ledger, without an
independent endpoint energy calculation.

Reproduce with the run above and the analysis scripts at 3c95f09.
The histories and hashes extend to 310. The exact comparison with
the shorter run still ends at 57.

```sh
python3 -B test/test_force_window.py
python3 -B scripts/force_window.py "$RUN" 1 93 --shells 80 85 88 > fixed.csv
python3 -B scripts/cloud_centre.py "$RUN" 1 93 > centre.csv
```

## Radiation transport screen and public replay

The [interior flux check](radiation.csv) used the 94 saved checkpoints
from initialization through step 93. None of the 55,836 interior
face and group samples exceeded both neighbouring cE values. The
largest ratio to their maximum was 0.9974625 in group 3 at step 1.
The [weak-band experiment](../../../freefall/contraction/trace/flux/mask/scale/README.md)
illustrates why this screen alone cannot certify the group solution.

```sh
python3 -B scripts/radiation_faces.py "$RUN"/ck/ck_0000000{00..93}.h5 > radiation.csv
```

During live monitoring, a versioned public snapshot through step 105
contained 106 frames, 100 shells and 124 fields per frame. Its
5,257,600 profile bytes matched the local export prefix exactly.
Time, central temperature, log number density, step duration and
protostar flag matched diagnostics.csv on every frame. The cumulative
ratio agreed with the sum of signed ledger discrepancies divided by
the sum of absolute escaping line energies to within 1e−13 relative,
allowing for differences in floating-point summation order. This checks
publication and display inputs. The physical solution remains provisional.

### Separate refinement experiments

The following fresh runs target the elapsed time of step 93 in the
reference, 16516135376983.941 seconds. Use the same 601792e checkout,
one-thread environment and tables as above. They do not continue the
reference trajectory.

```sh
bin/titan run z19 --nz 100 --rtol 0.0025 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 16516135376983.941 --wall 10800 --out "$D/z19-spectral-r93-t0025"
bin/titan run z19 --nz 199 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 16516135376983.941 --wall 14400 --out "$D/z19-spectral-r93-n199"
```

The first halves the curvature tolerance. The second keeps the first
shell and bisects the 99 logarithmic intervals outside it. The coarse
outer faces of shells 80, 85 and 88 should coincide with the finer
outer faces of shells 159, 169 and 175. The unchanged innermost cell
limits the scope of this spatial check. The final interior dual cell
also covers a different radial interval at each resolution. Compare
the force profiles at shared faces alongside the integrated moments.
Verify times, grids, reservoir conditions and controls before comparing
endpoints. Budgets do not guarantee arrival at the requested time.

The [endpoint radiation check](../../../freefall/contraction/trace/flux/mask/scale/closure/README.md) tests the algebraic flux equation over the first 130 steps.

The [shared-face comparison](nested/README.md) identifies an initial pressure gradient that depends on how the digitized enclosed mass is sampled.

The [later contraction](slow/README.md) reaches steps comparable with the central free-fall time and needs a separate accuracy check.

The [H₂ histories and line depths](chemistry/README.md) distinguish the
three-body crossover from the molecular fraction and optical thickness.

The [later radiation check](lw/README.md) finds a large relative error
in the Lyman–Werner flux equation during contraction.

## Resource and energy record through step 246

At 4.305063 Myr the central temperature was 451.05 K. The protostar
flag remained zero. The first 246 accepted steps used 4,204 solver
seconds including the initial compilation. Of 23,497 GMRES iterations,
12,636 occurred in the last 45 steps alone. Those 45 steps took
1,505 solver seconds and included 14 Newton rejections and no local
error rejections. The reported peak resident size was 6.13 GB and
step 246 allocated 1.03 GB cumulatively. Neither number measures
the size of the saved state. Wall seconds exclude output and the
time spent on subsequent uncommitted attempts.

The signed and absolute sums of energy imbalances were 1.541e43
and 2.024e43 erg, respectively. Escaped line energy totalled
2.750e47 erg. Over 492 coupled stages the maximum relative and thermal
closure measures were 9.445e−7 and 4.420e−7 or less. The small signed
imbalance relative to escaped energy (5.605e−5) does not constrain
the [weak UV band](lw/README.md).

The original 206 input and checkpoint hashes through 201 verified
before extending the list to 251. At publication, the 247 frames
over Funnel matched the run clocks, central scalar histories, flags
and cumulative energy ratios. The 12,251,200 profile bytes matched
the local export exactly.

## Checkpoint record through step 310

The [history checker](../../../../../RUNS.md) reproduced the record
through 246 before extension. It then matched the checkpoint clocks
against the solver and diagnostic records through 310. The hashes for
247–249 also match the separate [trace](lw/trace/README.md). From the
repository root, with RUN set to this managed run, verify with

```sh
python3 -B scripts/cloud_prefix.py "$RUN" 310 docs/verification/continuum/gain/coupled/long
```

Steps 247–258 advanced 8,220 years in 982 solver seconds. Of their
9,880 GMRES iterations, 6,946 occurred in the first of these steps.
The first 258 steps used 33,377 GMRES iterations, 30 Newton rejections
and 12 error rejections in 5,186 solver seconds including compilation.
A single unusually expensive step strongly affects throughput.

At 4.313283 Myr the central gas reached 507.81 K. The protostar flag
and nuclear luminosity were both zero. Signed and absolute sums of the
energy imbalance reached 1.550e43 and 2.033e43 erg with 2.778e47 erg
escaped in lines. All 516 recorded stages had relative and thermal
closure measures below 9.728e−7 and 4.420e−7 respectively.

At the verified pause at step 262, 4.315313 Myr, the central temperature
was 525.65 K and the protostar flag remained zero. The [heat and force
comparison](heat/README.md) separates the innermost cell from the
contracting region and whole cloud. The clock and all retained digests
were checked with the command above.

Through step 280 the recorded signed and absolute imbalances sum to
1.715e43 and 2.198e43 erg respectively, against 2.878e47 erg escaped
in H₂ lines. Step 263 includes a power-related pause, so its wall
time should be excluded from throughput measurements. The [chemistry
and line audit](chemistry/late/README.md) covers steps 237–280.
A separate live check through step 285 matched all 286 exported
clocks, central temperatures, log densities, timesteps, protostar
flags and cumulative imbalance ratios over Funnel. All 14,185,600
profile bytes matched the local export.

The [central transport check](chemistry/transport/README.md) separates
mixing, chemistry and advection when the central reactions begin
destroying H₂. Step 290 includes a seven-second pause for browser
tests. At step 292, 4.335986 Myr, the centre was at 1,964.5 K. The
solver used 1,282 GMRES iterations and one Newton retry for this
step. The cloud had no identified protostar.

At step 300, 4.336250 Myr, the two innermost shells were destroying
molecules while the cloud as a whole continued forming H₂. The
[volume and detailed balance checks](chemistry/dissociation/README.md)
compare the instantaneous rates with independent calculations.
The history checker verified all 301 checkpoints through this step.
The live viewer supplied matching time, temperature, central log density,
step duration, protostar flag and cumulative imbalance ratio across all
301 frames. Its 14,929,600 profile bytes matched the local export.

The [additional ten steps](chemistry/dissociation/README.md#faster-central-dissociation)
extend the verified checkpoint and history record through 310.
A later Funnel check through 311 matched the same six scalar quantities
and all 15,475,200 profile bytes. The central chemical change time is
now much shorter than the step. The integrated test at 291 does not
establish time accuracy at this later stage.

The [step 310 refinement](chemistry/dissociation/refine/README.md)
found a 1.61% change in final central H₂ fraction from one step
to four. The [next ten steps](chemistry/dissociation/README.md#central-heating-and-timestep-loss)
extend the verified record to 321 checkpoints. Rapid central heating
and shorter steps warrant a separate test of the convection model.
The Funnel replay through step 322 matched all six scalar checks
and 16,020,800 profile bytes across 323 frames.

The [heating analysis through 330](chemistry/dissociation/README.md#rapid-heating-of-the-innermost-shell)
includes a [first-face flux reconstruction](chemistry/dissociation/face/README.md).
The stored histories and digest manifest cover 331 checkpoints.
The public explorer matched the same six scalar checks across 334
frames through 333 and all 16,566,400 profile bytes. Steps 332 and
336 include browser test pauses. Exclude them from timing.

The [pressure and energy checks](chemistry/dissociation/acoustic/README.md)
trace fast heating of a tiny expanding region to inward convective
transport. We verified histories and checkpoint digests through 350.
Steps 341–350 advanced 844.55 simulated seconds in 285.28 solver
seconds using 1,236 GMRES iterations, four Newton rejections and
three error rejections. The explorer matched all six scalar checks
and 17,657,600 profile bytes through step 355.

## Pilot stopped at step 377

The [final status](status.toml) records a time resolution failure
at 4.33663636 Myr before a protostar was identified. The [checkpoint
record](latest.toml) matches the [digest manifest](prefix.sha256).
The replay verified all 378 checkpoints including the initial state.
The six explorer checks over Funnel matched all 378 frames and the
18,748,800 profile bytes matched the local export. The signed
cumulative imbalance divided by the sum of absolute escaped H₂
energies was 6.244e−5. The process peak resident set was 6.13 GB.

The [last 27 steps](chemistry/dissociation/acoustic/README.md#numerical-stop)
took 405 solver seconds to advance just under seven seconds of model
time. The absolute simulation clock reached its precision limit
during a rapid increase in inward heat flux. The physical validity
of this transport is unresolved. Keep this run as a failure case.

### Checking time targets

The direct Julia driver could report success a full second early
at 10¹⁴ s. Revision 0782e76 removed the relative stopping tolerance
and shared the managed runner's endpoint logic. This change leaves
the managed pilot's steps and clock precision unchanged. The regression
in `test/test_experiment.jl` includes the last second, completed and
unbounded targets, and a step below the minimum allowed duration.

With one Julia thread, one BLAS thread and `-O0`, the final
`bin/titan test` suites passed 272 smoke, 38 workflow, 778 integration,
12,309 solver and 184 production checks. A separate
`bin/titan run eulerian --out "$CHECK" --nz 12 --steps 2` reached
step 2 at 5,000,000 s and wrote the corresponding checkpoint.
Use a fresh CHECK directory. Exclude these runs from performance
estimates because some checks were paused to share the CPU budget.

### Diffusion comparison

A separate comparison starts from z = 19 using the [v1 turbulent
diffusion coefficient](../quarter/diffusion/README.md) with a target
equal to the pilot time at step 330. Use the same checkout, runtime
and line tables as above. The target and budgets are experimental
controls. The only change to the physics configuration is α_t.
Exclude steps 95 and 96 from performance estimates because they
span pauses for driver and thermodynamic validation.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 136853835481474.06 --alpha-t 0.01 --wall 14400 --out "$TRIAL"
```

The trial reached the [common time at step 261](chemistry/dissociation/acoustic/contrast/matched/README.md).
At this epoch its central gas is 719 K and the pilot centre is 3,959 K.
The escaped H₂ energy differs by 0.22% over the evolution and the
instantaneous luminosity differs by 13.36%. The linked analysis resolves
where these changes occur and how they compare to gravity and pressure.
