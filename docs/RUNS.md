# Reproducible Titan v2 runs

Use a Git checkout, Julia 1.12 (tested with 1.12.6), and Python 3.11+ for
the command-line supervisor. The Julia API can run without Python. The
supervisor uses only Python's standard library. Run from the checkout root.

```sh
export JULIA_NUM_THREADS=2
bin/titan setup
bin/titan doctor
bin/titan list-problems
bin/titan validate configs/popiii_default.toml
bin/titan test smoke
bin/titan run eulerian --out runs/cloud --steps 2 --snap 1
bin/titan status runs/cloud
bin/titan branch runs/cloud --out runs/control --steps 1
bin/titan resume runs/cloud --steps 1
bin/titan compare runs/cloud runs/control
```

`bin/titan compare` requires both `time` and `time_lo` to match.
At a late epoch two different endpoints can print the same leading
time in seconds. Use the same absolute `--until` on both runs to request
a shared endpoint. The central density difference and maximum density
and radiation energy differences include stored remainders, even when
the leading values agree. Missing remainders in older files count as zero.
If either run uses the RACPPK thermodynamic spectrum, pass the original
table root with `bin/titan compare LEFT RIGHT --h2-tables DIR`. Evaluating
the surface radii requires the sound speed from that equation of state.
Use `--existing-cache` to avoid waiting for a package image build in
another checkout.

A cold Julia build can take many minutes. Smoke bypasses automatic image
generation. Setup instantiates Julia dependencies. With an installed
environment, status and list-problems need no Julia start. The launcher
defaults to two Julia threads and one BLAS, precompile and image worker.
The solver can still allocate substantial memory during compilation.

For a short check on a cold checkout, use
`bin/titan run eulerian --out runs/check --nz 12 --steps 2 --existing-cache`.
This passes `--compiled-modules=existing` to Julia. It can load a matching
package image and otherwise compiles code as needed in this process.
It skips building a new package image. This can save memory during
startup. Repeated launches without a matching image may each pay the
compilation cost. The default still allows a reusable image to be built.
The option also works on `branch`, `replay` and `resume`. Each invocation
records the option in its event log. All source and restart checks apply.

**For exact reproduction, preserve the package image environment.** The
same flag can use a prebuilt image in one process and compile locally
in another. The checkpoint records how the worker loaded Titan in
`runtime.titan_load_mode`. An exact resume checks this before advancing.
The modes distinguish loading from source, a package image, a module
cache with native images disabled, and a system image. This checks
the loading mode only. It cannot prove identical machine code or
dependency images. Compare the continued state against an uninterrupted
control before relying on bitwise identity. Use the original checkout
to resume an older run. Use `branch` to record a changed runtime.

When comparing revisions, check the radiation discretization even if
the input files match. With `slab_flux = true`, the [Run 110 replay](verification/perf-integration/opaque/predicted/README.md)
showed that changing the interface opacity average alone could trigger
six radiation error retries at a saved state. Compare the initial face
residuals and the accepted clock before interpreting branch timing.

For the two-step, 12-zone Eulerian check above, one Julia 1.12.6
thread on Apple silicon advanced 5,000,000 s in each trial. Measurements
span the launch event to the final status write. They include startup.

| Package image at launch | Policy | Elapsed (s) | Resident memory observed |
|---|---|---:|---:|
| Missing | Default | 895 | ≥21.49 GB in the compiler process |
| Missing | Use existing only | 413 | 6.40 GB peak in Julia |
| Present | Use existing only | 64 | 3.11 GB peak in Julia |

The cold tests used solver `4a8c9a74`. The second invocation added
`--compiled-modules=existing` to Julia directly while the first was
building its image. The warm test used the new launcher at `90c90f15`.
The compiler figure is a lower bound from process samples. The other
values use the maximum resident set reported by the system timer.
These observations are specific to the checkout, cache and machine.

The configuration and conservation files matched byte for byte.
Comparing HDF5 datasets with `h5diff` gave identical initial states.
Both cases using the built image matched at step 2. Against that
control the cold existing-only trial differed in two step-2 values.
Radiation energy differed by two Float64 spacings and flux by three.
The largest relative difference was 4.54 × 10⁻¹⁶. Longer calculations
can amplify small differences. Keep the original revision of the
launcher for resumes because the source contract includes `bin/titan`.

## Experimental density storage

Use `--compensated-density` on a fresh fixed cloud or on an explicit
Eulerian branch. It can be combined with `--compensated-exchange`.
Both options preserve existing remainders and initialize only the
additional storage to zero. Neither is accepted on resume.

For a fresh Eulerian calculation the Julia configuration accepts
`HydroConfig(compensated_density=true)` or `compensated_density = true`
under `[hydro]` in its TOML representation. The default is off. This
option adds one Float64 per shell to the state. A log-density update
can be a small fraction of the spacing of two neighbouring densities.
Retain the rounding remainder when adding the increment and include
it in both mass and internal energy storage, their TR-BDF2 history,
and the independent energy sum. An increment smaller than one spacing
can then accumulate across steps. The remainder comes solely from the
update arithmetic. It cannot correct a failed continuity solve.

The EOS and transport coefficients still use the rounded density.
Momentum, composition, turbulent transport and the enclosed mass constraint
still use ordinary precision. Moving grids would also need consistent
volume and mesh prediction updates. No existing run enables this on
resume. A checkpoint with this setting uses `titan-v2.4` and requires
`/state/rho_lo` in g cm⁻³. The physical density for differencing is
the two-word sum of `rho` and `rho_lo`. Difference each word separately
before summing. For a comparison with the setting as the sole change,
use `python3 scripts/compare_cloud_states.py --compensated-density BASE TRIAL`
on equal-clock cloud checkpoints. Check the primary inputs, boundaries
and solver revision separately.

Run `julia --project=. test/test_density_storage.jl` for sub-spacing
increments, differentiation, stage history, rollback and checkpoint tests.

## Experimental isotope transport

For an advecting cloud, `--balanced-isotopes` selects two numerical
settings at initialization. The default remains the historical method.
For a short comparison from this checkout with a precompiled environment,
choose a fresh directory and run the following in Bash.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
w=$(mktemp -d)
bin/titan run eulerian --out "$w/control" --nz 12 --steps 2 --every 1
bin/titan run eulerian --out "$w/trial" --nz 12 --steps 2 --every 1 --balanced-isotopes
python3 scripts/compare_cloud_states.py --balanced-isotopes \
    "$w/control/ck/ck_000000001.h5" "$w/trial/ck/ck_000000001.h5"
bin/titan resume "$w/trial" --steps 1
```

The comparison requires matching grids, two-part clocks and all other
configuration fields. It reads molecular populations when present.
Check the initial and boundary data separately. The two commands above
use the same cloud recipe. This short test uses analytic H₂ cooling.
For line transfer add identical verified table options to both runs.
Resume reads the numerical settings from the checkpoint. Changing them
on resume would invalidate the continuation.

* `hydro.balanced_isotope_flux = true` reconstructs the 19 nuclear
  abundances together. An inward extrapolation on widening shells can
  give negative face abundances even from positive cells. Bounded
  interpolation keeps each face within its two adjacent values. If
  reconstructed gains and losses of baryon mass differ, reduce the
  larger set to preserve the donor sum of AᵢYᵢ. Existing cell drift
  remains visible. The setting requires a nuclear network and an
  advecting mesh. It leaves the gas mass flux, chemistry, radiation,
  mixing and reaction rates unchanged.
* `solver.isotope_projection = "underflow"` keeps positive trace
  isotopes in the Newton solve above the existing underflow guard.
  The historical `"extended"` rule can freeze depleted species when
  their weighted residual is small. Both the predictor and the
  post-GMRES correction use the selected rule. The abundance weights,
  positivity mapping and convergence thresholds stay the same.

The Julia API allows the settings to be studied separately. Both
defaults are omitted from serialized configurations to preserve old
input hashes. Check the time resolution of burning, accepted residuals,
species inventories and total energy before interpreting a solution.
A bounded face does not establish a converged abundance evolution.
The tests in `test/test_isotope_flux.jl` cover nonuniform grids,
reversed flow, cross-species derivatives, mass sums and both active-set
checks. The managed continuation test is in `bin/titan test workflow`.

## Choose a physical problem

| Recipe | Initial grid | Outer gas boundary | Default error tolerance |
|---|---|---|---|
| z19 | logarithmic from 0.03 solar radii, fixed | inflow | 0.02 |
| abn02 | exponential grading, Lagrangian | constant pressure | 0.01 |
| eulerian | logarithmic from 0.03 solar radii, fixed | inflow | 0.02 |

Use `z19` for the [first output of ABN02](verification/z19.md).
The historical `eulerian` and `abn02` recipes start with the red gas
profile nine Myr later. All three use the static z = 19 halo.

For the [red dotted infall and outer temperature decline](verification/red/README.md),
use `bin/titan run eulerian --cloud-msun 20000 --nz 200 --rtol 0.005`
with the line tables and other flags in the linked recipe. The mass
option selects the radius from panel B (66.83 pc for this example).
Without it the red inflow ends at 22.55 pc. Beyond the measured range of
each of temperature, velocity and H₂ fraction, Titan holds that field's
last value. Read the individual mass limits before extending the domain.

For the experimental [density reconstruction](verification/red/density/README.md)
add `--red-density --cloud-msun 20000` to a fresh eulerian run. Specify
the mass once. This changes the initial distribution and the inflow
density. The new cloud needs its own output directory. Use the original
checkpoint, with neither initial option, to resume either formulation.

Each starts with 100 zones, six radiation groups,
coupled primordial kinetics, nuclear reactions, neutrinos and convection.
The recipe overrides the defaults in configs/popiii_default.toml. Read the
resolved config.toml and boundary.toml in each run. All three use three-body
chemistry and default to analytic H₂ cooling coupled to the IR group.
Radial Lyman–Werner shielding is separate. Supply `--h2-tables ROOT` to
use the experimental implicit line calculation instead. The
[seven required input hashes](verification/h2/tables.toml) must match.
The same option is required on resume, branch and checkpoint export for
a coupled run. Historical zero-level checkpoints retain their original
flag and equations with a warning. Check `h2_ali_requested`,
`h2_ali_coupled` and `h2_cooling` in status.toml.

For a diagnostic of the diffuse cloud, `run z19 --no-convection`
omits the stellar convection model for the entire calculation. Compare
with a fresh run at the same physical times using identical inputs
except for this flag. The initial gas, radiation, chemistry, velocity
and mesh are unchanged. This removes the turbulent velocity equation
and associated heat, pressure, energy exchange and species transport.
It leaves hydrodynamic advection and radiative transport active.
Check `convection_enabled` in status.toml and `[convection]` in config.toml.
Continuation inherits the saved choice. This experiment cannot establish
when to activate stellar convection or serve as a stellar evolution run.

For a separate z19 initialization experiment use `--support-msun M`.
At the first face enclosing M solar masses, keep the original enclosed
gas mass and all exterior shells. In the interior require the pressure
drop at each free face, including the joining face, to supply a common
fraction of the inward gas and halo acceleration. The fraction follows
from the mass constraint using the original outer neighbour pressure.
Reject nonpositive support, support above unity and failed iteration.
The requested M, actual face and fitted fraction are different quantities.
The log records the realized fit. The default remains the original grid
and panel B mass profile.

The discrete drop is f G (Mgas + Mhalo) (dm_left + dm_right) / (8πr⁴).
At fixed pressure per unit density and fixed gravity the new mass is
linear in f. Iterate that solve with the gas EOS, original temperature
and H₂ profiles sampled in enclosed mass, and updated self gravity.
The 32-epsilon relative initialization test allows roundoff from powers,
interpolation and sums. A run that fails to reach it within one iteration
per Float64 precision bit aborts before the first step. Pressure differences
below one spacing remain unresolved near zero.

One test uses M = 72.48364088190752, the mass coordinate at the largest
outward velocity in panel E. This is a threshold. On the 101-shell
grid of Run 106 the first enclosing face holds 126.79960 solar masses.
Doubling all shells moves the join to 94.69494 solar masses. Check the
reported mass and radius when comparing grids. Repeat at other mass coordinates and resolutions
to assess the join. The signed velocity is sampled at the new enclosed
masses, with homologous extrapolation to zero inside its first measurement.
Radiation and molecular populations initialize on this new cloud.
The fit is never applied on restart or during evolution and supplies
no model of nonthermal pressure. Use the same gas physics, time targets
and mesh in the control.

```sh
bin/titan run eulerian --h2-tables ../popiii_lit --compatible-gravity-work --nz 12 --every 1 --snap 1 --steps 2 --out runs/line-test
bin/titan resume runs/line-test --h2-tables ../popiii_lit --every 1 --snap 1 --steps 2
julia --project=. scripts/export_checkpoints.jl runs/line-test runs/line-replay --h2-tables ../popiii_lit
bin/titan explore runs/line-test
```

For sparse replay, append `--steps 0,2,4` to the export command. This
requires the selected checkpoints to exist and to have been published.
They are written in step order. Omit the option to rebuild all available
frames. If the originating configuration uses collision-induced
absorption, export verifies and loads those tables from the same
root before evaluating the saved populations. Compare a sparse replay
of a run saved at every step with
`python3 -B test/check_cloud_replay.py RUN REPLAY 0 2 4`.
The final arguments are the exact step numbers in replay order.

This example also enables the separate experimental fixed-grid
[gravity work correction](verification/gravity/README.md). A new run
can set `--h2-tol` to control the allowed relative change of the line
budget and the shell thermal error after refreshing transport. The
default is 1e−6. See the [coupling check](verification/h2/evolution/README.md)
for definitions and limitations.

On a fresh coupled primordial run, `--h2-spectrum racppk` selects
the 302 bound levels from the verified H₂ states file for the free
energy, molecular excitation and reverse rates. Line transfer still
uses its 63 selected levels. HD currently shares the H₂ excitation
sum, so this option also affects HD and leaves the independent
isotope exchange fits unchanged. The default `dunham` uses the
original 258 levels and preserves older configuration hashes.

Use the same `--h2-tables` directory on resume. The checkpoint
stores the selection and table manifest digest. Both resume and
branch inherit them. Changing levels at a fixed temperature changes
the stored energy, so compare fresh runs from the same initial data.
The following check requires the external line and collision data.

```sh
julia --startup-file=no --project=. -t1 test/test_h2_spectrum.jl "$TABLES"
```

New coupled runs and explicit branches accept `--h2-iteration secant`
as an experiment. Branches inherit the parent settings unless overridden.
The default is `picard`, including for old checkpoints. Resume uses the
saved method and requires the same tables. Both methods recompute line
transport after each gas solve. The experiment uses successive signed
shell energy errors to predict the next material coefficients. It skips
invalid predictions and reserves a gas solve with unmodified transport
coefficients before accepting either stage. Both convergence tests and
the transfer quadrature are unchanged. A prediction can change Newton
work, step selection and roundoff. Compare matched physical times.

### Experimental screening of the opaque H₂ core

Use `--h2-opaque-core` with `--h2-tables` on a fresh fixed Eulerian
cloud or a branch of a coupled fixed-grid run. For example, with
`TABLES` set to the verified table directory and a new output path,

    bin/titan run eulerian --h2-tables "$TABLES" --h2-opaque-core --nz 12 --steps 2 --every 1 --snap 1 --out runs/screen-test

The small cloud checks the interface and may have no eligible core.
The default traces every shell. Screening replaces deep, continuum-
dominated ray segments by local source functions while retaining the
angular and frequency grids and the coupled level and gas solves.
See the [eligibility rules and tests](verification/perf-integration/opaque/README.md).
The `h2_opaque_core` status flag reports permission to screen. It
does not establish how many shells passed the optical tests.

A branch inherits the parent's setting unless screening is explicitly
enabled. It retains the parent's populations. The usual endpoint replay
check will reject a branch if its populations differ under the new line
operator. Resume inherits the checkpoint setting and has no override.
Compare the same physical interval against full transfer, including local
cooling and the timing of rapid changes, before using this approximation
for science.

### Starting the H₂ population iteration

On a fixed Eulerian TR-BDF2 cloud with line tables, `--h2-local-start`
uses the local level populations at the updated gas state as the first
iterate of intermediate transfer solves. It works independently of the
choice of H₂ iteration. The full ray sweep, spin and population checks,
and both energy checks are unchanged. An unconverged ALI start gets
another solve from the usual LTE populations. No estimated start enters
the transfer cache. Every refresh eligible to close the endpoint starts
from LTE, so a fresh explorer can reproduce its populations. This is
an experimental change to the numerical trajectory. Check energy,
profiles and work over the same physical interval before using it for
science. The default is off.

The [graded cloud comparison](verification/graded-transfer/options/README.md)
measures these options separately and together on archived states. For
new numerical comparisons the combined flags are
`--h2-iteration midpoint_secant --h2-local-start`.

To compare from an existing fixed Eulerian TR-BDF2 checkpoint use
`bin/titan branch "$parent" --out "$child" --h2-tables "$TABLES" --h2-iteration midpoint_secant --h2-local-start`.
The parent must already have coupled transfer. Keep the branch as a
separate numerical experiment. A resume cannot change these settings.

On a fixed Eulerian TR-BDF2 cloud, `--h2-iteration midpoint_secant` also
estimates the first endpoint field from the start and converged
trapezoidal midpoint of this attempt. The time fraction of the latter
is p = (2 − √2)/2. For escape factors, mean intensities and absorption
per unit mass, the estimate is F(p) + (1−p)(F(p)−F(0))/p. It uses
the ordinary starting sweep when the midpoint closed on its first
field, extrapolation failed or the solver fell back to backward Euler.
The endpoint must still converge after a fresh formal transfer.
This is experimental. Check signed line energy drift and convergence
against `secant` at the same tolerance and physical time. The option
does not set `--h2-tol` or change existing checkpoints.

`status.toml` records `h2_iteration` and `h2_predictions_this_process`.
The count includes attempted stages and resets at restart. A value of
zero means no prediction was used. No prediction history carries over
between steps. Run `julia --project=. test/test_h2_reuse.jl "$TABLES"` to test
the coefficient checks and exact field reuse with the original data.

During H₂ population iteration, the formal solution updates the two
inputs to statistical equilibrium, `J_eff` and `β_eff`. For profiles
where both transmission weights round to one, every transition has
the same frequency sum for `β_eff` at that crossing. The solver sums
the quadrature weights times the profile once and retains the separate
signed line sources. The final sweep at the resulting populations
recomputes both inputs along with `Jbar`, `Lstar`, continuum absorption
and luminosity. Read these latter quantities only after the final sweep.

For each transition the total optical depth varies monotonically with
the nonnegative profile value. When the continuum depth and the total
depth at the sampled peak are identical in Float64, every bin has the
same transmission weights. Both sweeps reuse the continuum weights in
that case. The line depth itself still enters the population response,
continuum subtraction and heating. A tiny depth can produce a measurable
excess even when adding it to the continuum leaves the total unchanged.

Along an incoming ray, a velocity bin sees only the continuum until
it first enters a line profile. For each transition the continuum is
flat across that velocity grid. Propagate it once and copy its current
intensity into bins as the range of possible line interactions grows.
On the return leg, the population solve can drop bins beyond the
remaining profiles. The final sweep follows the full ray range outward
because line radiation can still escape or be absorbed by the continuum.
Both legs use the existing Doppler profile test, including both signs of
the projected velocity. No additional optical depth cutoff is used.

Run `bin/titan test h2` without external tables. For an independent check with the v1 solver and data, see the
[H₂ comparison and grid study](verification/h2/README.md). The
[spin and transport check](verification/h2/iterated/README.md) explains
the separate H₂ profiles generated by `h2-check --native`. The
[implicit stage check](verification/h2/material/README.md) runs separately
from the production integrator.

To restore the [v1 H₂ collision-induced continuum](verification/h2/cia/README.md)
for a fresh coupled cloud, add `--cia --h2-tables "$TABLES"`. The literature
directory must include the four verified CIA files as well as the line and
collision tables. Resume and branch inherit the setting from the checkpoint.
Supply `--h2-tables "$TABLES"` again. The original line-only runs have zero
binary absorption in the multigroup solver. Keep their data separate from
experiments using the restored continuum.

For level-resolved H₂ the coupled transport now uses extinction from
[each line's own continuum group](verification/continuum/gain/coupled/README.md).
It takes the group's emissivity and assumes a Planck spectral shape
within that band. This differs from the historical single-band
continuum. Use the original solver revision to replay older populations
and archive the run's source and table hashes with results.

For a fresh z19 trial start with the verified inputs and save every
accepted step. The time here reproduces the early comparison endpoint.
It is only a small fraction of the collapse.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables ../popiii_lit --every 1 --snap 1 --steps 256 \
  --until 7144017782260.681 --out runs/z19-early
bin/titan status runs/z19-early
```

Compare [energy and radial profiles](verification/continuum/gain/coupled/quarter/README.md)
at identical elapsed times. The [longer control](verification/continuum/freefall/heating/README.md)
has a central density depression and a large disparity between equilibrium
and evolved radiation energy. Check the [weak radiation groups](verification/continuum/freefall/contraction/trace/flux/mask/README.md)
separately from total energy. No cloud trajectory in these checks
establishes protostar formation.

Use --nz, --inner-rsun (inflow recipes), --mesh or --rtol on a new run.

### Regular centre and shell spacing

Both inflow recipes begin at r = 0. The first shell contains the full
sphere up to the first positive face. To preserve this radius and grade
the widths smoothly across the cloud, add `--spacing sinh` to a fresh
`z19` or `eulerian` run. Use `--core-cells 1` (the default) with this
option. The choice is independent of grid motion. Use Eulerian motion
for fixed radii. Existing checkpoints keep their stored faces.

With n shells, first radius h and outer radius R, the faces are

    r_i = h sinh(i b) / sinh(b),   i = 0,…,n.

The ratio R/h fixes b uniquely for h below R/n. At equality the
grid is uniform. Larger h is inconsistent with nondecreasing widths.
The mapping extends as an odd function through the origin. Widths
are proportional to cosh((i − 1/2)b) and their successive ratios
approach exp(b). No join radius or additional slope parameter is needed.
For n = 100, h = 0.03 solar radii and R = 22.55 pc the first widths
have ratio 1.0554 and the outer ratio approaches 1.2647. The conventional
log grid has ratios 0.2773 then 1.2773. Changing spacing redistributes
interior faces, so compare integrated quantities at common radii and
times. The enclosed mass profile and inflow prescription are unchanged.

Inspect every checkpoint from zero through LAST with the following
command. Use a run saved at every step and a fresh destination.

```sh
julia --project=. scripts/cloud_grid.jl "$RUN" "$LAST" "$OUT"
```

`grid.csv` records every shell width and ratio to the preceding width.
`origin.csv` records the central face, mass and velocity and compares
stored enclosed masses to independently integrated densities. Signed
relative differences use the integrated mass as denominator. The
check requires a fixed spherical grid with zero inner mass in the
configuration. It reports even very small nonzero solved boundary values.

### Reproducing the logarithmic controls

With `--spacing log` (the compatibility default), `--core-cells` sets the number of
equal radial shells from the origin to `--inner-rsun`. They count
toward `--nz`. The default is one. To refine the central sphere
alone, keep `--nz` minus `--core-cells` fixed. For instance, compare
`--nz 100` with `--nz 103 --core-cells 4`. Both use the same 99
outer shells. Test this on fresh clouds so that line transfer is
initialized separately on each grid. A checkpoint keeps its grid.

To resolve the inner logarithmic shells on a fresh `z19` or `eulerian`
cloud, use `--bisect-log N`. This inserts one log midpoint in each
of the first N logarithmic shells. Keep the parent count
`nz - core_cells - N` fixed. For example, starting from `--nz 101`,
choose `--nz 137 --core-cells 2 --bisect-log 35` to subdivide the
central sphere and the next 35 shells. This preserves every original
radius, including the outer 65 shells. The shell widths change abruptly
at the join. Inspect the velocity and fluxes there. When using
`--support-msun`, verify that each fit ends at the same physical
radius. A new intermediate face can cross the requested mass first.

For more than two children per parent use `--refine-log N PARTS`
on a fresh run. Count the original logarithmic shells as
`nz - core_cells - N*(PARTS-1)`. For example, `--nz 209 --core-cells 4
--refine-log 35 4` quarters the same central sphere and 35 logarithmic
shells. The core is uniform in radius and the next 140 shells are
uniform in log radius. The outer 65 remain unchanged. This grid contains
every face of both the 101- and 137-shell examples. The Julia keyword
is `refine_log=(35,4)`. Use either this option or `--bisect-log`.

For [controlled diffusion experiments](verification/continuum/gain/coupled/quarter/diffusion/README.md),
--alpha-t sets the nonnegative coefficient for turbulent energy diffusion
on a fresh run. The v2 default is 1. A restart retains the stored value.
Changing --mesh changes grid motion while preserving the initial profile
and boundary. Choose compatible physics and inspect the resulting boundaries.
A resolution change starts new initial conditions. No interpolation from
a different resolution is implicit.

--steps is an additional step budget, default one. --until is an absolute
simulation time in seconds. --wall is a wall-time budget checked between
steps, excluding initialization. A long step can exceed it. --every sets
checkpoint cadence and --snap sets diagnostics cadence. Zero snapshot
cadence retains endpoints. Milestones are sampled on diagnostic frames.
For event timing use --snap 1 and refine the timestep. A threshold crossing
is a diagnostic candidate. It does not establish equilibrium or halt a run.
The scratch driver's feedback stop and state repairs are intentionally
excluded. The legacy scripts/run_production.jl keeps the old absolute step
budget and wall hours, and accepts managed resumes only.

### Checkpoint size

Titan writes the angular IR history, H₂ level populations and nuclear
abundances with the standard HDF5 byte shuffle and lossless DEFLATE
level 1. Shuffle groups the corresponding bytes of nearby Float64
values. Level 1 prioritizes write speed. Matrices below 12,000 bytes
stay contiguous to avoid paying several KiB per chunk index on small
grids. Both layouts use the same reader, units and precision. No
additional plugin or change to checkpoint cadence is needed.

For example, rewriting copies of the 101-shell z19 step 1384 and
137-shell step 438 checkpoints with this writer reduced them from
267,426 to 208,791 bytes and from 438,162 to 319,813 bytes respectively.
Sizes depend on the state and HDF5 library. To check a saved file,
write to a fresh scratch path and compare the complete decoded state
and configuration. In Julia with the matching Titan project loaded,

```julia
using Titan
state, cfg = load_checkpoint(source)
mktempdir() do dir
    dest = joinpath(dir, "copy.h5")
    save_checkpoint(dest, state, cfg)
    @assert isequal(load_checkpoint(dest), (state, cfg))
    @show filesize(source) filesize(dest)
end
```

Leave published checkpoints in place. A storage layout change alters
the file SHA-256 used by the run manifest even when every value agrees.

## Inspect runs locally

```sh
bin/titan explore runs/cloud
bin/titan explore runs/cloud runs/branch runs/previous/export
```

Open the printed loopback URL. Ctrl-C stops the viewer independently
of the solver. No publication, file copying or Internet access is required.
The server reads only the selected directories. Run numbers follow argument
order. The table distinguishes a saved export, a managed process and an
unverified writer. Inspect the underlying status if the solver stops.
A numerical stop carries no implication for stellar death.

### Inspect timestep limits and memory

Open the TR-BDF2 curvature chart and select a step. When a saved frame,
accepted solver row and complete time checks agree, the readout identifies
the peak field and shell or face. The curvature CSV includes rejected
checks and the three stage coordinates. A peak identifies the largest
normalized curvature. Other controls can set the next step. Missing
checks leave the raw controller value visible.

For runs with memory counters the performance charts show per-step
allocations, garbage collection time and process peak resident memory.
The steps CSV retains the original byte counts and seconds. Samples
must agree with the accepted step number, both parts of its clock and
the duration. An older run without measurements has no memory charts.
Cumulative allocation across steps can greatly exceed resident memory.

To preserve a replay with the joined diagnostics, choose a new destination
and pack a stable output directory. A concurrent change during the read
invalidates the snapshot attempt. Keep the solver checkpoints separately
for continuation.

```sh
bin/titan pack-explorer runs/cloud runs/cloud-display
bin/titan explore runs/cloud-display
```

The optional `--compact` switch uses XZ for equal-size frames. The
default uses gzip. Both retain the original profile precision. The
restored server, archived chemistry tables and moving-grid replay
fixtures come from `103de192`. Use `python3 -B test/test_explorer_server.py`
to exercise loopback serving, replay checks and live updates.


- At the last frame, refresh follows new frames every 30 seconds. Scrubbing
  backward holds a frame for inspection. A version change during reads
  triggers a warning and preserves the last complete view for retry.
- Pin a profile and scrub to compare times. Across runs the default requires
  the same step. Choose **exact elapsed time** for convergence tests.
  It requires identical saved seconds, even if step numbers differ.
  Missing seconds or a one-tick difference suppress the overlay. Check
  that the starting epochs agree before interpreting the comparison.
  Choose **nearest time** to allow different times. Nearest matches
  report the signed offset, take the first frame on ties and do no
  interpolation. A warning marks a target outside the comparison run’s
  saved range. A large offset or repeated density can put the selected
  frame in a different physical phase.
- Pin a profile and select another in the same run. **Run cost and
  time resolution** reports work after the earlier step through the
  later one, including steps between sparse profiles. **Interval CSV**
  includes both the sum of accepted step durations and the difference
  in stored clocks. Step timings have four significant digits in
  perf.csv and include retries. Compilation can dominate the first
  step after a restart. Missing iteration counts leave a blank total.
  Missing steps or incompatible clocks disable the interval export.
- Choose a zone and field in the probe and press **Track zone**. The plot
  keeps that zone number even if you move the probe. Press the button
  again to replace the selection. While this track is selected, History
  CSV adds a column such as `zone_2_logT` in the probe's units. Blank
  cells mark missing zones or missing values. Overlays require matching
  field definitions. Changing meshes can put the same numbered zone at
  different radii or enclosed masses. Gas can flow through a fixed zone.
- In Track, choose Peak density, Central / peak density, or the peak zone,
  radius, enclosed mass or gas temperature. History CSV includes these
  quantities. The peak is the first maximum of the stored Float32 log
  densities. A tie can result from rounding. A missing density anywhere
  leaves the peak undefined for that frame. Radius and enclosed mass
  refer to the zone centre. A switch between maxima can look like motion
  even on a fixed grid.
- Choose **log₁₀ peak density** as the Track horizontal axis or match
  profiles by **nearest log₁₀ peak density**. In both cases the coordinate
  is log₁₀ of the largest gas mass density in g cm⁻³. The readout gives
  the density itself. The offset in dex is log₁₀ of the peak density
  ratio (overlay / selected). Reversals can make the nearest
  frame a later crossing. For [first crossings with exact checkpoint
  brackets](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/density/README.md),
  use scripts/cloud_density.py.
- **Density peak · Δt / free-fall time** in Track and
  `peak_dt_over_t_ff` in History CSV use the accepted step duration and
  the endpoint peak gas density. The reference time √(3π / (32 G ρ))
  is for a uniform pressureless sphere. The ratio measures sampling
  relative to that timescale. It excludes pressure and halo gravity.
  Missing data and the initial frame leave a blank. The step chart
  uses central density and includes accepted steps between profiles.
- **Jeans length / shell width** in Structure compares the wavelength
  λⱼ = cₛ √(π / Gρ) with each radial width Δr. This is the neutral mode
  of the uniform gas dispersion relation ω² = cₛ² k² − 4πGρ at k = 2π/λⱼ.
  It omits halo, turbulent and nonlocal radiation forces. Use it to locate
  regions for mesh refinement. It cannot establish accuracy of shocks,
  ionization fronts or cooling layers. The first width assumes an inner
  boundary at zero. Profile CSV gives `jeans_cm` and `jeans_over_dr`.
  Track provides both quantities at the centre and the density peak.
  The minimum ratio and first zone attaining it require a valid ratio
  everywhere. Zero Mach, zero speed or unresolved width leaves gaps.
  See the [checkpoint comparison](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/first/README.md#resolution-across-the-mesh).
- **Centre · acoustic time** in Track uses the first outer radius
  divided by the endpoint sound speed. This is a crossing time for
  the innermost shell on a grid that begins at the origin. The browser
  infers sound speed from the magnitude of the mean face velocity
  divided by the zone Mach number. Both must be nonzero. History CSV
  exports `centre_sound_s`, `centre_dt_over_sound` and
  `centre_dlnT_per_crossing`. The last quantity divides the signed
  change in ln T by the step length in acoustic times. It requires
  consecutive profiles with consistent clocks and unchanged saved
  first outer radius. A positive value means heating. The
  [first-law comparison](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/README.md)
  checks the export against the original checkpoints.
- Under Structure, compare H nuclei density with Step / H₂ chemical
  time. Track and History CSV give both at the centre and the density
  peak. Profile CSV includes nH_tot and dt_over_chem by shell.
  The density is ρ (X_H + X_D) / m_H in cm⁻³, reconstructed from
  Float32 log fields. A missing isotope log leaves this undefined.
  The ratio is Δt |R_net| / n(H₂), where n(H₂) = xH2 nH_tot / 2.
  It uses the accepted step duration at the saved endpoint even if
  frames are sparse. The ratio estimates the importance of local
  chemistry over a step. It excludes transport and cannot establish
  timestep accuracy. A zero net rate gives zero. The ratio is absent
  at step zero and wherever the abundance is zero or unavailable.
- **H⁻ density / free electron density** compares the algebraic trace
  abundance with free electrons. The probe and Profile CSV expose
  `hm_over_e` from the H nuclei density above and the two stored logs.
  Track and History CSV give the first maximum and its shell number
  (`max_hm_over_e`, `max_hm_zone`) only for complete profiles. A ratio
  near unity challenges the trace assumption. This is a diagnostic
  with no feedback to the chemistry solver.
- **H₂ fraction change per step** is (x_end − x_start) / x_start. It
  measures the signed abundance change from all processes together.
  At the density peak the comparison uses the current peak zone at
  both times. The probe and Profile CSV expose `h2_step_change`.
  History CSV uses the prefixes `centre_` and `peak_`. A missing prior
  step, a changed grid of stored outer radii or a zero starting fraction
  leaves a blank. Small changes can disappear in Float32 output.
  The same fixed shell can contain different gas over time.
- Hover or tap a profile to read linked values without moving the plots.
  The radiation face profiles compare |F|/c on the outer face of a shell
  with the larger of the two adjacent cell energies, separately by group.
  Unity marks a useful check for weak groups. A ratio above one can also
  reflect the staggered grid. Inspect the absolute flux and the energy
  density together. Logarithmic profiles omit zero flux. The ratio is
  unavailable on the outer boundary.
- In **Equilibrium / evolved radiation**, compare the energy and
  radial pressure ratios. The second divides aT⁴/3 at the gas temperature
  by the sum of group energies times their Eddington factors. Select
  `radial_stress` for that sum in dyn/cm² or `lte_pressure_ratio` for
  the ratio. A missing group energy or factor leaves a gap. Neither
  curve includes gas pressure. Use the run revision to determine the
  actual buoyancy calculation. See the [pressure replay](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/donor/buoyancy/).
- Positive cv_heat denotes gas heating by the difference of convective
  powers across a shell, divided by shell mass. It is computed before
  conversion to solar luminosities and Float32 storage. The H₂ curve
  uses minus the net line loss per volume divided by density.
- Click a profile or enter a zone to read the stored field and its definition.
  The momentum panel shows the outward signed RHS per dual cell mass on the
  **outer face** of each zone. The outer boundary has a separate equation and
  has no sample. Pressure includes turbulent pressure. Advection contributes
  to momentum change, so the net term need not equal material acceleration.
  The net comes from the assembled row before Float32 component rounding.
  Fresh dynamical Eulerian exports include the instantaneous velocity
  rate at fixed radius. At each interior face the dual mass M is the
  mean of its adjacent shell masses. The difference of the left and
  right zone-centred outward mass fluxes gives dM/dt. Titan exports
  mom_mass_term = −u (dM/dt) / M and computes mom_du_dt = mom_net +
  mom_mass_term before rounding to Float32. Both use cm s⁻² with outward
  positive. The velocity panel requires these fields. Resuming older
  binary histories preserves their original columns. To obtain these
  diagnostics for saved states, replay into a separate export directory.
  The browser computes relative_momentum = |mom_net / mom_gravity| from
  those stored samples. Zero gravity is undefined. The probe and CSV
  distinguish an exact zero from a missing value on the logarithmic plot.
- Profile CSV includes every zone and field at the selected step. History
  CSV includes every sampled step. Empty cells mean unavailable. Logarithmic
  fields retain their stored base-10 values. For managed runs the viewer adds
  solver and conservation columns by exact step, leaving the initial frame
  blank where appropriate. Use the full solver.csv and conservation.csv for
  unsampled steps. The source digest identifies the sorted JSON file-hash
  mapping in provenance.json. The provenance digest identifies that file
  byte for byte.

To preserve a growing coupled H₂ cloud record from step zero with one
snapshot and checkpoint per step, choose a directory outside the run.
Use Python 3.11 or later with h5dump. The following example records
the first 246 accepted steps and then checks them without writing.

```sh
python3 -B scripts/cloud_prefix.py "$RUN" 246 "$RECORD" --extend
python3 -B scripts/cloud_prefix.py "$RUN" 246 "$RECORD"
```

Use a higher committed step with `--extend` to grow the same record.
For analyses that need an earlier checkpoint, add `--at-least` to
the verification command. This requires coverage through the specified
step and still checks all later data in the archived record.
The default requires an exact match to the requested length.

For a v2.4 branch created with `bin/titan branch --rtol`, pass the
expected new tolerance explicitly. Use absolute step numbers and a
separate record for each branch. For example, to check a branch
starting at 954 with its first two accepted steps, use

```sh
python3 -B scripts/cloud_prefix.py "$CHILD" 956 "$RECORD" --parent "$RUN" --trial-rtol 0.00125 --extend
python3 -B scripts/cloud_prefix.py "$CHILD" 956 "$RECORD" --parent "$RUN" --trial-rtol 0.00125
```

This requires h5diff with `--exclude-attribute`. It checks the
starting state, controller and metadata against the parent, verifies
both archived source trees and requires the same recorded runtime.
Only `solver.dterr_rtol` may change in the configuration. A tolerance
trial remains a separate experiment. Without `--trial-rtol` the
parent check still requires identical configurations.

Extending the record compares it with the managed run.
This checks the checkpoint step, elapsed seconds and Δt against the
histories, checks stage order for each integrator and compares all
previously recorded bytes before writing. It skips later steps being
appended. The record contains the four CSV histories and SHA-256 hashes
of inputs and checkpoints. Preserve the managed run separately for
restart. A digest verifies file identity only.

For offline recomputation from durable checkpoints, use a **new** directory.

```sh
julia --project=. scripts/export_checkpoints.jl runs/cloud runs/recomputed
bin/titan explore runs/cloud runs/recomputed
```

For a legacy coupled H₂ cloud saved at every step without reaction
channels, keep the original line transfer and add local chemistry,
convective heating and radiation face checks from checkpoints. The
following assumes the 342-step control and a new directory. The
independent check requires h5dump and a spherical regular centre.

```sh
julia --project=. scripts/replay_h2_sources.jl "$RUN" "$REPLAY" 342
python3 test/check_cloud_replay.py "$RUN" "$REPLAY"
bin/titan explore "$RUN" "$REPLAY"
```

See the [control replay](verification/continuum/freefall/heating/slowdown/budget/replay.md)
for exact checks and for including the original solver timings.

The exporter checks the latest checkpoint and recorded configuration and
boundary. It skips unpublished steps and reports individual loading failures.
Only the latest checkpoint has an authoritative digest. Recomputed profiles
use the current checkout. Keep them separate from the original run.
The explicit `--legacy-abn02` option assumes the old graded-grid boundary
for historical production directories lacking boundary metadata.

### Accepted continuum diagnostics in the explorer

When a spectral run includes `radiation_budget.csv`, use the continuum
panel and time histories to locate the largest local equation error,
inspect its numerator and denominator, and export the signed centre
and mesh terms. The explorer joins rows by step and checks the
accepted duration against the frame. Earlier runs and initial states
without these diagnostics have no values. Direct Julia outputs lack
the supervisor's source record. Keep their original run and inputs
for reproducibility. See the [restart comparison](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/accepted/).

### Central radiation balance from selected steps

For a fully sampled, fixed spherical cloud with the coupled H₂ solver,
replay both TR-BDF2 stages using the original solver project, runtime
and tables. Choose accepted steps without a forced output cap. The
example uses steps 357–359 and 367 of the
[infrared failure case](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/README.md).
Use a fresh directory for RECORD and another for REPLAY. Reuse the
original verified prefix if available.

```sh
set -e
python3 -B scripts/cloud_prefix.py "$RUN" 367 "$RECORD" --extend
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/replay_cloud_radiation.jl "$TABLES" "$RUN" "$RECORD/prefix.sha256" \
  "$REPLAY" 357 358 359 367
bin/titan explore "$RUN" --radiation-replay "$RUN" "$RECORD/prefix.sha256" "$REPLAY/radiation.csv"
```

Each replay must reproduce the full saved state exactly. The viewer
requires Python 3.11+ and h5dump. At startup it checks both checkpoint
hashes for each step, the original run inputs, geometry, stage history
and integrated budget. It joins the results only to the named run,
checking the step clocks and error estimates. Repeat the option for
additional runs. Only the reduced measurements are served. Restart
the viewer to attach a new set of replays.

Choose a replayed step to move the profiles there. Changing the
radiation group leaves the selected frame unchanged. Other steps
have no inferred values. The CSV includes every checked group, the
original run identity and the signed residual in erg. The stage file
digest appears under **How to read the balance**.

### Convective heat across a saved step

Use **Convective heat replay** to compare the energy transported
through each shell face at different time resolutions. The replay stays
on the same physical interval as the live solution advances. Choose
**View step** to move the profiles to the original endpoint. The zone
selector initially points to the shell with the largest absolute change
in log density. **All zones CSV** includes the accepted duration of
the original interval, the source and provenance hashes and a digest
of the checked measurements.

For a fully sampled, fixed spherical TR-BDF2 cloud, first create a
[time refinement](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/refinement/)
with `scripts/refine_cloud_step.jl --shells` in a fresh OUT directory.
Use the original solver, inputs and runtime. RECORD contains the
verified prefix through at least the replayed step. Run the following
from the analysis checkout with Python 3.11+ and h5dump.

```sh
python3 -B scripts/refinement_faces.py "$RUN" "$OUT" > "$OUT/faces.csv"
bin/titan explore "$RUN" --heat-replay "$RUN" "$RECORD/prefix.sha256" "$OUT"
```

Repeat the option with a second output directory to add refinements
of that step. Each replay must start with a single step. Shared levels
must agree exactly on the reported measurements. The viewer checks
both original checkpoint hashes, inputs, solver clocks, error estimate
and shell data before attaching a replay. The replay digest covers the
measurements and their association with the original run. Preserve
the raw substeps and checkpoints separately for reproducibility.

**Central H₂ balance** shows how advection, mixing and reactions
change the fraction of hydrogen nuclei in molecules. Select a recorded
step to jump to its profiles. The history includes the mass and tracer
residuals, the correction from normalization and the remaining closure
error. A blank cell indicates an unavailable measurement. These numbers
are integrated over a step and cannot be read from an endpoint rate.

The viewer reads `central_h2.csv` automatically when present. To inspect
a historical cloud, use a [verified replay](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/reversal/)
of consecutive steps with all checkpoints retained. Set STAGES to
the replay's `central_h2.csv`. Use Python 3.11+ with h5dump.

```sh
python3 -B scripts/central_h2_budget.py "$RUN" "$STAGES" > "$OUT/balance.csv"
bin/titan explore "$RUN" --tracer-replay "$RUN" "$RECORD/prefix.sha256" "$STAGES"
```

The viewer checks the original run identity, checkpoint hashes, times,
step modes and central shell endpoints. It pins the stage file at
startup. History CSV includes its SHA-256 only for the replayed rows.
The prefix identifies the input states. The separate Julia test checks
the full replayed states against those inputs. Keep its solver version
and test results with the stage file.

On a numerical clock stop, the viewer reports the last accepted step,
the rejected duration and the spacing of the simulation clock. When
the accepted durations are close to that spacing, use their sum for
the physical interval. The rejected attempt contributes no elapsed time.

The live viewer reads versioned files. If a managed run advances during
a download, the viewer requests one fresh snapshot after checking the
run and replay identities. A second conflict leaves the previous
complete view in place with a warning. Refresh to try again.

### Phone access via Tailscale Funnel

```sh
bin/titan explore --funnel runs/cloud runs/branch
```

Sign in to Tailscale first. The explicit flag publishes the selected
plots, profile data, histories and run labels on the **public Internet**.
Anyone with the URL can read and download them. The random URL path is
not authentication. Use only data approved for public access. Wait for
the Tailscale activation message, then open the printed URL with the
trailing slash on your phone. Use Ctrl-C to stop both the foreground
Funnel and the local viewer. A separate process watches a pipe from
the viewer and holds the loopback socket. When the viewer exits abruptly,
the pipe closes and the guard terminates the foreground client and its
shell wrapper before releasing the socket. Existing routes on port 10000 are left
untouched and cause the command to stop. The default viewer stays local.
Append `?run=run3` to the trailing slash to open the third run directly.
Run numbers follow the order passed to the viewer and apply only to that
session. On touch screens, tap a profile to select a shell. The readout
follows the same zone number across frames, even on a moving mesh.
See [Tailscale Funnel](https://tailscale.com/docs/features/tailscale-funnel)
for supported ports and account prerequisites.

### Verify a live or saved cloud in the explorer

Use a managed coupled H₂ run that starts at step zero and records
every step with `--every 1 --snap 1`. Set URL to the local or public
explorer address including its mount path, and RUN to the original
local directory. Select the run number from this viewer session.

```sh
python3 -B scripts/explorer/verify.py "$URL" run1 "$RUN"
```

The check reads the versioned index and profiles and uploads no local
files. It verifies the provenance digest, labels and units of each field,
all diagnostic scalars, solver statistics, energy terms and the layout
and bytes of every profile. It recomputes cumulative imbalance and
absolute escaped energy as exact rational sums of the CSV decimals
before comparing the displayed numbers. It streams profile bytes in
chunks of at most 1 MiB. An HTTP 409 means the selected version changed
or is unavailable. Retry with the current index after publication.
Sparse recordings, branch starts and standalone exports have different
history coverage and are outside the scope of this check.

### Checking a local branch or restart interval

For an Eulerian primordial run with a checkpoint and Explorer frame for
every accepted step, choose a fully published range of accepted steps.
The inherited initial state of a branch has no solver timing row, so begin
with the first accepted step after it. The example spans steps 6047–6074.

```sh
python3 -B scripts/check_cloud_export.py "$RUN" 6047 6074
```

This checks the local track against diagnostics, timing and retry rows
against solver history, and frame scalars and up to 17 Float32 columns
against checkpoints. The columns cover log temperature, log density,
log outer radius and enclosed mass, six primordial species and the seven
published log mass fractions (¹H, D, ³He, ⁴He, ¹²C, ¹⁴N, ¹⁶O). It uses
h5dump and reads one frame at a time. For a live run, choose an end step
already present in all output files. The separate HTTP test above covers
the served bytes.

### Inspecting H₂ transfer and cooling

For managed runs with a stage history, use Track to select the TR or
endpoint H₂ coupling iterations, gas loss, escape, relative power
mismatch or largest thermal mismatch. History CSV includes the results
at every saved frame. The two transfer counters, when available, include
rejected attempts. A cache hit reuses an identical transfer input.
Counts exclude profile generation. A cold restart can reduce cache hits.

Before refreshing H₂, the coupled solver checks every shell's gas
energy residual at fixed line coefficients. It subtracts the continuum
equations where the temperature row includes them. The absolute gas
power times stage duration must be at most `solver.newton_tol` times
the shell mass times sound speed squared. Otherwise the solver retries
with the same field, spending one of the existing gas solves. Exhaustion
rejects the stage. This catches a short backtracked step or a fallback
that passes the scaled Newton test with a large gas energy defect.

Each completed row of `h2_stages.csv` records work within that accepted
stage. The `solves` column counts gas solves. The `newton` and `gmres`
columns sum their nonlinear and linear iterations. The `predictions`
column counts predicted fields generated. A retry with the same field
adds a gas solve without another prediction. The final solve always
uses the unmodified transfer. The stage counters omit any earlier
discarded stage, even an endpoint retried at the same timestep.
Whole-step GMRES and transfer counts include discarded attempts.

`first_thermal` is the dimensionless thermal mismatch at the first
refresh after solving the gas. `thermal` records the last refresh.
`thermal_zone` is the one-based shell index of the final maximum,
choosing the first shell in a tie. New histories also report
`first_thermal_zone` at the first refresh and `first_relative` for
the global line mismatch at that same refresh. A gas retry can precede
it. A predicted field still requires a fresh solve even when both
errors pass. Resumed histories keep their existing column layout.
These measurements use existing
transfer and solver results and add no extra sweeps.

Stage powers are in erg/s. Positive gas loss means cooling. Positive
escape is outward. At each accepted stage the solver compares the shell
powers used in the gas solve with the refreshed luminosity differences.
The relative mismatch is the sum of absolute changes divided by the
sum of absolute refreshed shell powers. The thermal mismatch is the
maximum absolute change times the stage coefficient in seconds divided
by the shell mass times the gas sound speed squared. Both are
dimensionless. Compare each with solver.h2_coupling_tol in config.toml.
They assess iteration convergence only. A small mismatch cannot
establish that a coarse time step or grid resolves the line physics.

The [stage checks](verification/explorer/README.md#hydrogen-line-transfer)
cover both stages of TR-BDF2 and one-stage backward Euler. The verifier
also reconstructs held and escaping step energies from the stage powers.

## Continuation and recovery

Each run owns an exclusive .writer file. A directory must be new for run,
branch or replay. Status reports the local supervisor PID, last accepted
step, age, latest checkpoint, solver statistics and the last sampled
observables. During compilation status can be starting. A stale heartbeat
can mean a long step. Both the viewer and `bin/titan status` check the
local worker PID and its parent against the writer lock. A stopped
worker is `paused` and retains its lock. Missing process evidence or
a mismatched parent gives `unverified`. The saved status file retains
the solver's last report. A pause can consume the wall budget and
inflate the current step's recorded duration. Keep interrupted
intervals out of timing comparisons. If the supervisor dies, verify the Julia child has
also exited and preserve the stale lock under a different name before
resuming. Avoid sharing writable runs across hosts.

- **Resume** checks environment and input fingerprints, the saved
  configuration, boundary and checkpoint hashes. It restores the complete
  controller, rebuilds the workspace and trims logs newer than the last
  durable step. It never seeds nuclei, resets velocities or boosts dt.
  Each checkpoint records the numerical worker's runtime in latest.toml.
  An exact resume checks Julia version, platform, reported CPU, Julia
  and BLAS thread counts, BLAS configuration, optimization level,
  minimum optimization level, inlining and fast math. A wrapper can
  change these settings while leaving the Julia version unchanged.
  For a different runtime or an older run without this record, use
  branch. Analysis and checkpoint export can read old runs directly.
  These settings do not by themselves guarantee identical arithmetic
  across machines.
- **Branch** copies the last state into a new lineage. The child can change
  --rtol or use changed source code. The child pins the selected checkpoint, configuration and boundary in parent/.
  Its manifest records the parent hash, provenance digest and command.
- **Replay** starts from a checksummed regression fixture. See
  [the fixture notes](../test/fixtures/abn02/README.md). Boundary reconstruction
  is specific to the saved log grid. A replay has no authority to alter the
  original file.
- **Migrate** supports the existing legacy artificial-viscosity schema
  conversion only. It writes a new HDF5 file and a hash sidecar. Legacy
  files lack complete run provenance. Reconstruct and check their boundary
  conditions separately before advancing.

### Outputs

| File | Interpretation |
|---|---|
| provenance.json, source/, Manifest.toml, changes.patch | Git revision, input hashes, local sources, Julia dependencies and tracked changes |
| config.toml, boundary.toml | Resolved solver and physical parameters, complete external halo |
| latest.toml, ck/ | Authoritative checkpoint pointer, worker runtime and HDF5 files |
| status.toml, summary.md, events.jsonl | Atomic status, final summary, launch history |
| solver.csv | Accepted dt, next-step limiter, Newton iterations on accepted stages, all GMRES iterations including retries, rejection counts |
| step_errors.csv | Largest normalized curvature at each completed TR-BDF2 error check, including discarded proposals |
| conservation.csv | Changes in total energy, work, sources and imbalance in erg, relative imbalance normalized by the energy scale |
| radiation_budget.csv | Coupled spectral runs only. Raw continuum radiation equation errors for each accepted step, in erg and relative to local radiation energy. |
| radiation_midpoints.csv | Multigroup transient IR trials. Peak local energy defect for each converged, angularly admissible TR proposal, including retries. |
| diagnostics.csv, export/ | Frame scalars, Explorer index, profiles and timings |
| milestones/ | First sampled states meeting named criteria in the lineage |

Energy accounting uses the existing EnergyLedger stage quadrature. Check
inflow and moving-boundary terms before drawing conservation conclusions.
The controller label covers both error-based and Newton-cost growth limits.
TR-BDF2 targets a normalized curvature of 1 and accepts up to 1.2. The
existing margin limits retries near the target. This is a weighted indicator,
so check sensitivity at equal physical times. Both the managed runner and
`Titan.Driver.run!` require the stored time to reach the target. A relative
tolerance of 10⁻¹⁴ would skip a full second at 10¹⁴ s. When the remaining
gap after a proposal is positive and no larger than the greater of one
timestamp increment and the minimum dt, the solver tries two half intervals.
This avoids collapsing the next proposal to a tiny final step. The first
half must fit the current cap and both halves must fit the minimum dt.
The minimum dt is a stop
condition if the error remains too large (`error_floor`) or a hard bound
requires a smaller dt (`infeasible_dt`). If adding dt cannot advance the
two-part clock, the step fails with `time_resolution`. Inspect `failure_mode`
and `attempt_error` in status.toml. The last accepted checkpoint stays intact.

Checkpoint format titan-v2.1 records elapsed seconds as a rounded Float64
`meta/time` plus a signed residual `meta/time_lo`. A compensated sum
updates both on acceptance. A requested output is represented by a single
Float64. The final accepted duration must equal the rounded remaining
interval and any discarded residual must fit half a spacing of that
duration. There is no tolerance based on the age for declaring success.
Legacy titan-v2.0 checkpoints start with zero residual. Earlier rounding
losses cannot be recovered from the checkpoint. Use a fresh branch and
keep the original export intact when changing solver versions.

Use step numbers for identity. In the solver CSV, profiles and status,
subtract the two `time_s` values, then add the difference of `time_lo_s`.
The perf CSV calls the rounded part `t_s`. Summing `dt_s` measures physical
durations even for legacy runs. Analysis scripts that only use the rounded
epoch cannot distinguish repeated timestamps.

To audit the original single-word stops, run
`julia -t1 --startup-file=no scripts/check_clock.jl "$RUN32" "$RUN33"`.
For the 345 and 322 accepted durations respectively, the recorded time
minus their BigFloat sum was −0.06499005863 s and +0.06541729946 s.
The two-part sums agreed exactly at all 667 endpoints. The audit imposes
no intermediate output targets and does not evolve the physical state.

`step_allocated_bytes` is cumulative allocation during the last step, including
temporary arrays and JIT compilation. `step_gc_s` measures collection time.
`process_peak_rss_bytes` is the process high-water mark including the Julia
runtime, compiled code and previous steps. Compare warm steps separately.

For backward Euler the error field is a change metric or a fallback marker,
not a TR-BDF2 estimate. Diagnostic CSV uses full precision. New Explorer frames preserve
Float64 scalars with round-trip text and use Float32 profiles. Older exports
round their scalar text to 12 significant digits. Use time_s for small
intervals at late times. The diagnostic t_yr uses Julian years.

For a [reproducible profile](verification/controller/README.md), run
`julia --project=. scripts/profile_cost.jl cloud` and optionally add
`--stacks`. Supply a managed directory to restore the saved configuration
and boundary. A raw HDF5 file must match a verified fixture or the latest
managed checkpoint. A state alone cannot identify the external halo.
For an H₂ run use the solver and compiler settings recorded for the run,
and pass `--h2-tables=/absolute/path/to/tables`. The probe checks the
saved populations, times a full transfer without cache reuse, then holds
the line field fixed during the implicit operator measurements. Compare
the full directional derivative to the GMRES path at the same input.
The optional stacks sample the path used by GMRES.

### Thermal radiation correction in a coupled cloud

Use `--correct-thermal-groups` with `--h2-tables` on a fresh fixed
`eulerian` or `z19` run to test a correction for repeated gas solves.
The solver key is `correct_thermal_groups`. It defaults to false and
is omitted from older configurations. Branches and restarts inherit
the original choice. The option can be combined with `--precond-lw`.

In thermalized shells Titan solves a combined gas and radiation
energy equation. The gas check subtracts the radiation rows before
the next H₂ transfer. A small weighted Newton residual can leave a
large residual in this subtraction. When the gas check fails after
ordinary step convergence, the solver tries a diagonal Newton
correction in combined shells and in shells
whose separate gas equation fails the same check. The choice of
equation depends on the stage duration. A shorter stage can switch
to a separate gas equation while absorption still makes the gas
sensitive to small group errors. Separate gas rows passing the check
are left alone. The slope uses storage and absorption with frozen
transport and opacity. For combined shells with a compact atomic
summary (up to eight groups), include −θ V ∂Λ/∂E for stimulated
emission and absorption at fixed level populations and escape factors.
The reverse two-photon rate has twice the logarithmic response of
a single-photon rate. Both passes reuse the initial atomic slopes.
The full residual recomputes the populations and transport. Masked
entries, nonpositive slopes and nonpositive roots are skipped.

If a first correction leaves the gas equation outside tolerance,
Titan recomputes the residual with the same held H₂ field and applies
the diagonal correction once more. This uses the response of transport
and opacity to the first update. A second pass captures the leading
effect missing from the frozen slope. Further iteration returns to
the coupled solver. For relative changes bounded by a and b, Titan
charges a + (1 + a)b against the remaining Newton budget. It checks
the thermal row selection after each pass and tests the final radiation
residual sum against the original state.

The correction must fit in the remaining Newton update tolerance,
decrease the sum of absolute radiation energy residuals and pass
the original full weighted residual, convection and gas checks.
It cannot change the set of combined thermal rows.

With transient IR the proposal includes group 1. Its correction
can be smaller than the spacing of double precision energies, so
both stored words are updated and the full shift counts against
the update budget. A new transport sweep supplies the trial rays.
Only stage acceptance updates the angular history. If this proposal
fails and changed IR, Titan retries from the original state with
groups 2 and above. Runs without transient IR use only this latter
proposal. Failed proposals leave the Newton state intact.
H₂ transfer, stage acceptance and time error checks still apply.

Use `--compensated-atomic-lines` to test higher precision in the IR
and optical atomic powers. This experimental option requires the
default six primordial groups and verified H₂ tables. It enables
compensated exchange and thermal group correction. A fresh fixed
cloud starts with transient IR. A branch needs the existing transient
IR history. Resume inherits the saved choice. The solver field
`compensated_atomic_lines` defaults to false and is omitted when false.

Direct emission and absorption can nearly cancel, so the calculation
retains the radiation occupation and their difference in two words
before rounding each line power. The populations still use the rounded
stage energy. After the cache lookup the fixed-population derivative
accounts for the energy remainder. The reverse two-photon term omits
the square of that remainder. No molecule or atomic transition is
added to any group. A successful gas check can still hide a large
individual radiation residual. When an ordinary Newton step leaves
room for a correction, the solver therefore tries one further
reduction with the same acceptance conditions. Both mandatory and
optional attempts count toward the thermal counters.

In `status.toml`, `thermal_trials_this_process` counts attempted
corrections and `thermal_accepted_this_process` counts those applied.
Both include work on discarded steps and reset with a new process.
Compare profiles at common physical times and repeat with shorter
steps before interpreting a speedup. Removing stage rejections can
let the timestep grow appreciably.

### Neutral HD formation in the intersection experiment

This branch changes the switch between the two fits for H₂ + D → HD + H
in [Glover & Abel, Table A1, reaction 37](https://arxiv.org/pdf/0803.1768#page=26).
At 2,000 K the original switch produces a 6.007% drop. The later
intersection at 1,862.606660650243 K lies inside the
[shock tube range](https://kinetics.nist.gov/kinetics/Detail?id=2004MIC%2FSU432-437%3A1).
Only rates above that intersection through 2,000 K inclusive change.
The value is continuous to floating point precision. The derivative
still changes abruptly and uses the polynomial at the intersection.
Above 2,112 K the same high temperature extrapolation remains in use.

Keep this experiment separate from production histories. Start the
comparison before any shell enters the changed interval. A matching
configuration alone cannot identify this change, so record the solver
commit. The reverse reaction and the known inconsistency between the
kinetic and thermal equilibrium ratios remain unresolved. The unit
suite includes an independent high precision intersection check, rate
and derivative tests, and comparisons with tabulated fit values.

### LW response in an Eulerian cloud

Use `--precond-lw` on a fresh `bin/titan run eulerian` or
`bin/titan run z19` command. Branches and restarts inherit this setting.
Set `precond_lw = true` in the solver table for a new experimental
calculation. The default is false and omitted from serialized inputs
so older input hashes are preserved. This option requires GMRES, a
fixed spherical MG6 mesh with a regular centre, reflecting radiation
at the origin and a CMB exterior. The single-solve option below is
mutually exclusive with this setting.

On fresh bands the solver differentiates the angular sweep with
respect to the LW energy in each shell. It includes that contribution
in the inverse used by GMRES. Retain this correction when reusing the
same band, between the row and column transformations. The reduced
matrix and its factorization are workspace data. A new workspace
recomputes them. No radiation equation is removed. All Krylov products,
time and Newton tolerances, gas energy and H₂ transfer checks remain
in effect. The direction receives a direct residual check, with a
second solve on the ordinary band if that check fails.

For n shells this adds n angular sweeps and n band solves per fresh
matrix, one extra band solve per linear iteration, and about 3n²
Float64 values. The sweep work grows cubically with n. Compare warm
wall time, peak memory and converged states over matching physical
intervals before selecting this option. A lower iteration count alone
cannot establish speed or accuracy. Use `test/test_lw_response.jl`
to check the omitted derivative against the full Jacobian action.

### Angular response in an individual Newton solve

For callers that have already differentiated a single radiation
group's angular sweep, `NewtonKrylov.newton_solve!` accepts the
optional keyword `angular_response=NewtonKrylov.AngularResponse(g, D)`.
The standard timestep driver leaves it unset. This changes how the
linear system is solved and keeps the nonlinear equations, tolerances
and timestep controller intact.

Use an unscaled matrix with one column per **fractional** energy
increment in group `g`. Rows contain that group's cell energy equations
followed by its face flux equations, from the inner to the outer
boundary. Include only derivatives through the nonlocal angular
factors omitted from the band. Pass the derivative at the incoming
candidate. Keep it unchanged during the call.

The [reduced solve](../src/solver/AngularPreconditioner.jl) applies
Woodbury using the existing band factors. For N cells and M variables
per block, it stores an N by N factorization and linear scratch in
addition to the supplied (2N + 1) by N derivative. Storing every
band response would require M(N + 1) by N entries. For 100 cells
and 43 variables per block the main temporary matrix shrinks from
3,474,400 bytes to 80,000 bytes. The tradeoff is one extra band
solve per Krylov vector. Building the factor requires N band solves.

Only a fresh first iteration can use the correction. Reused scales,
an active constraint on this group, or an unusable factor leave the
ordinary preconditioner in place. A corrected direction must meet the
requested linear tolerance on a fresh Jacobian product. Otherwise
GMRES reruns with the ordinary band and counts both attempts.
The factor belongs to that linear solve and never enters a checkpoint.
Run `bin/titan test solver` for dense comparisons, allocation checks,
and the grey radiation test that forces the retry path.

### Observable definitions

Mass and radius are in solar units, luminosity in solar luminosities,
and inflow in solar masses per year.

- M_hydrostatic and R_hydrostatic use contiguous Mach below 0.1. M_star
  and R_star remain matching legacy aliases. A slow central cloud can
  satisfy this criterion before star formation.
- M_surface and R_surface preserve the Eulerian driver's density, Mach
  and shock selection. Check has_protostar. Mdot_surface samples two
  faces farther out using adjacent densities. Mdot_1e4 uses the first
  face at or beyond 10,000 solar radii and the exterior zone density.
- R_accretion_shock and M_enclosed_shock require the localized velocity
  jump. NaN means unresolved. r_ph is the separate Rosseland photosphere.
  L_ph, L_conv_ph and L_cond_ph are evaluated there.
- logn_c is log10 of central density divided by hydrogen mass. The
  primordial_nH milestones additionally multiply by initial hydrogen mass
  fraction. Neither estimates the evolving free proton fraction.

These boundaries are face estimates. Plot j_surface and j_hydrostatic
with the radius history to identify jumps of a single grid cell.

## Verification

| Command after bin/titan | Scope |
|---|---|
| test smoke | Composition, boundaries, checkpoint identity, tampering, stellar criteria, active set, overlapping worker slots |
| test workflow | Uninterrupted versus split run with a fresh workspace and stale output |
| test unit | Rates suite |
| test h2 | Constant-source transport, statistical equilibrium, optically thin and thick limits |
| test solver | Solver, AD, EOS, kinetics, network and mesh regression tests |
| test integration | Explorer frame and recording checks |
| test gravity | Pressure support, potential derivatives, energy closure, mass transport and shock propagation |
| test production | D1–D4 Jacobian, restart, convection and order gates |
| test full | Entire Julia test suite |
| benchmark | Existing end-to-end ABN02 benchmark |

```sh
bin/titan replay bounce --out runs/bounce --steps 1
bin/titan replay massive --out runs/massive --steps 0
bin/titan study --out runs/early --until 2000000 --steps 3
```

The study runs seven cases sequentially with 100/200/400 zones,
0.02/0.01/0.005 tolerances, and Eulerian, Lagrangian and adaptive motion.
Each axis varies separately. Only cases reaching the specified time enter
study.csv. Failures leave error.txt and a nonzero exit. Each case is a
checkpoint and diagnostics directory. The study root contains study.toml,
Manifest.toml and a shared source/ snapshot of the inputs. The ABN02
workflows skip generated fe_lte caches because coupled kinetics bypass them.
The example is an initial-condition check. For scientific conclusions,
repeat to meaningful epochs and compare trajectories at common physical
times, energy closure, phase timing and resolution dependence. Include
independent physical benchmarks in any validation claim.

Measured results and limitations are in the [verification report](verification/README.md).

### Time refinement from a checkpoint

Use a fresh directory and a physical interval in seconds. The following
case ran on the experimental branch. The baseline encountered Newton
failures on this input. See the [late-state report](verification/late/README.md).

```sh
JULIA_NUM_THREADS=1 bin/titan refine massive --span 1073741824 --out runs/refinement
```

Each case starts from the same checksummed fixture and controller.
The runner caps the step at the interval divided by 1, 2 or 4. It leaves
the normal stability, acceptance and retry checks enabled. Use an interval
that divides exactly at the saved clock time. A power of two seconds
usually works. A retry, shorter step, fallback or missed endpoint
invalidates the comparison and leaves the failed case for inspection.
The solver can spend a long time retrying before returning.

- `endpoints.csv` records the matched states and stellar surfaces.
- `changes.csv` compares adjacent refinements. Relative changes use the
  finer result as denominator. Profile metrics are maximum absolute
  values of cellwise changes. Radiation uses the group sum. The last
  column is the base-two logarithm of the ratio of successive differences.
  Zero differences have no inferred order.
- `energy.csv` sums signed energies in erg. The interval imbalance is
  normalized to the largest magnitude of the energy change, boundary
  work and net sources. The gravity gap adds the change in potential
  energy to interior work by gravity. Boundary transport can contribute.
  The remainder is a diagnostic and must never replace the total imbalance.

Each case retains checkpoints, solver history, the energy ledger and
Explorer output. The study root stores the source, fixture and environment.
Use the recorded command to repeat the comparison in a new directory.


On the science-gravity branch, add `--compatible-gravity-work` to
`bin/titan refine` for the experimental Newtonian thermal correction.
The default leaves the existing physics in place. Read the
[scope, limitations and numerical checks](verification/gravity/README.md)
before interpreting the energy columns.

### Compare saved epochs during cloud collapse

For fixed Eulerian meshes with coupled H₂, keep every checkpoint and
explorer frame starting at step zero. Set `--reference-step=N` to read
the first run through an already published step while later steps are
being written. The other runs must end at the reference time in seconds.
Record the input digests separately. The managed checksum covers the
latest checkpoint, and earlier files are checked for consistency with
the grid, configuration and saved clocks.

For example, step 93 of the [spectral pilot](verification/continuum/gain/coupled/long/README.md)
ends at 16516135376983.941 s. Use a fresh output directory for each test.

```sh
julia --project=. scripts/compare_clouds.jl --reference-step=93 --refine-time \
  runs/time-93 "$REFERENCE" "$TIGHTER"
julia --project=. scripts/h2_interval.jl --reference-step=93 \
  runs/grid-93 "$REFERENCE" "$FINER"
```

When both runs have advanced, use `--at-time=SECONDS` in place of
`--reference-step=N` with either script. Copy the exact `time_s` from
the solver history. Each run must have exactly one committed step at
that Float64 time. The scripts reject missing and ambiguous epochs and
never interpolate. The steps may differ between runs.

For a [diffusion comparison](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/matched/README.md),
`--vary-diffusion` permits only a change of the nonnegative, finite
coefficient `convection.alpha_t`. Use this option with `compare_clouds.jl`,
`compare_cloud_states.py`, `compare_cloud_forces.py` and
`compare_line_profiles.py`. The last script checks the integrated H₂
luminosity at each face and exports signed shell powers and chemistry.
It requires the same grid, initial state, boundary and elapsed time.

To generate the five same-grid tables from a single pair of loaded
snapshots, choose a fresh REPORT directory outside both runs. Use
the checkpoint numbers at the common time. The default accepts
identical configurations or a decrease in solver.dterr_rtol alone.
The optional `--vary-diffusion` selects the diffusion comparison.

```sh
python3 -B scripts/compare_line_profiles.py "$BASE" "$BASE_STEP" \
  "$TRIAL" "$TRIAL_STEP" --report "$REPORT"
```

Read states.csv for checkpoint differences, forces.csv for interior
face accelerations, regions.csv for force moments through each radius,
powers.csv for convective and H₂ powers, and lines.csv for individual
shell chemistry and line transport. This mode checks gravity against
the configured halo. It requires Newtonian gravity, coupled H₂ profiles
and the saved force fields. Omit `--report` for the standalone line CSV.

The time comparison checks for the same initial state, grid and boundary
and a tighter time tolerance. The grid comparison integrates piecewise
constant fields over the union of the shell edges for adjacent runs with
matching configuration and initial total enclosed mass. Check the input
tables and boundaries separately for grid comparisons. Both tools reduce
endpoint energies from checkpoints. Radial H₂ gas losses come from the
Float32 explorer profiles. Escaped line energy comes from the stage ledger.

### Compare forces through a shared radius

For nested spherical Eulerian grids, the same numbered shell usually
ends at a different radius. Compare checkpoints at exactly equal times
and use the common faces. These commands require Python 3.11+ and
h5dump. See the [nested-grid results](verification/continuum/gain/coupled/long/nested/README.md)
for the z = 19 example.

```sh
python3 -B scripts/compare_cloud_forces.py "$REFERENCE" 28 "$FINER" 28 > faces.csv
python3 -B scripts/compare_cloud_forces.py --regions "$REFERENCE" 28 "$FINER" 28 > regions.csv
python3 -B scripts/cloud_impulse.py "$REFERENCE" 1 28 80 84 85 88 > impulse.csv
```

The default compares outward accelerations at faces in cm/s².
`--regions` compares moments through each common interior face.
It includes half the last shell's mass at the boundary and uses
the gravity moment magnitude in erg as the normalization. The
pressure columns split the interior and boundary contributions.
The gravity check integrates the tabulated halo density and the
gas shell masses independently and compares with the explorer's
Float32 gravity field. This mode requires Newtonian gravity.

The impulse command uses one-based outer face indices. Give the
first and last accepted step and retain every snapshot starting at
the preceding step. Terms are signed velocity contributions in cm/s
using the trapezoidal integral of each force divided by the final
dual mass. The separate mass term accounts for a changing dual mass.
The residual includes endpoint quadrature error. For an exact stage
budget, examine the solver stages.

### Check convective heat over a coupled cloud step

A flux sampled at the end of a step can have the opposite sign from
the mean flux during that step. For a fixed spherical grid, use
`--convection` to measure the energy entering the first shell through
its outer face. Use the original solver checkout, runtime and tables.
The example uses step 253 of the spectral pilot and its existing
[endpoint replay](verification/continuum/gain/coupled/long/heat/README.md).
OUT must be a new directory.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$REFERENCE" "$OUT" 253 1 2 4 8 --convection
python3 -B test/check_cloud_convection.py "$OUT" \
  docs/verification/continuum/gain/coupled/long/heat/inner.csv > "$OUT/transport.csv"
```

The single interval must reproduce the saved state and controller
exactly. Each refinement starts at the same initial checkpoint. Bins
set target times and can include multiple accepted steps. Check the
actual durations in substeps.csv. A change of integrator ends this
diagnostic. The original run and its checkpoints stay untouched.

In convection.csv, tr and end refer to the first stage midpoint and
the full step endpoint. Flux is positive outward in erg cm⁻² s⁻¹.
Power is positive for heating in erg s⁻¹. The heat integral in erg
uses both stages of each accepted TR-BDF2 step. The independent
check integrates the linear interpolant through the two powers and
compares the original endpoint with the saved first-face replay. A
positive integral represents a gain from convection alone. Other gas
energy terms, including turbulent exchange, are separate.

Use `--shells` in place of `--convection` to also save both face
luminosities at both stages for every shell in shells.csv. Run
`python3 -B scripts/refinement_heat.py "$REFERENCE" "$OUT"` to verify the
mesh, shared powers, stage quadrature, endpoint profiles and original
explorer heating. Compare signed integrated heat with the endpoint
estimate in the resulting CSV. See [the shell 4 refinement](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/refinement/).

The same option records the first shell's gas and H₂ tracer budgets.
Use the [step 291 endpoint replay](verification/continuum/gain/coupled/long/chemistry/transport/README.md)
to check the transition to local dissociation.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$REFERENCE" "$OUT" 291 1 2 4 --convection
python3 -B test/check_cloud_convection.py "$OUT" \
  docs/verification/continuum/gain/coupled/long/chemistry/transport/first.csv > "$OUT/transport.csv"
```

In convection.csv, in_g_s is inward gas flux, face_x is the upwind
fraction and mix_g_s and chem_g_s contribute to m x, where m is shell
mass and x is the fraction of H nuclei in molecules. Prefixes tr and
end distinguish the two stage evaluations. The mass-weighted tracer
m x has units of grams. Converting it to a physical H₂ mass would
require the hydrogen abundance.

For new replays, initial, stage and final record the first shell's
fraction x, temperature T in K and density rho in g cm⁻³. The stage
state is at (2−√2) times the step duration. The tr fluxes use the
midpoint between the initial and stage states.

The checker integrates each source using both stages of every accepted
step and reports the gas mass and tracer residuals separately. For
advection_x it subtracts the initial fraction times the integrated gas
inflow from the integrated advected tracer and divides by final shell
mass. It uses the same initial fraction for all substeps to compare
subdivisions on equal terms. The difference between delta_x and the
sum of advection_x, mixing_x and chemistry_x is closure_x, subject to
roundoff. Treat this residual as a measurement. Always compare its size
with the individual terms before interpreting a cancellation.

### Integrate H₂ chemistry across a cloud

Use matched checkpoint and explorer records for the primordial network
with nuclear abundances and deuterium. The full-grid diagnostic requires
a regular spherical mesh. FIRST and LAST are accepted step numbers.

```sh
python3 -B scripts/cloud_chemistry.py "$RUN" "$FIRST" "$LAST" --zone integrated > integrated.csv
```

The command multiplies the local net rate in molecules cm⁻³ s⁻¹ by
the volume of each shell computed from checkpoint radii. Forming and
destroying totals separately sum magnitudes over shells with positive
and negative net production. Each of the six channel columns retains
its sign. These rates exclude transport. Inner loss refers to the
contiguous region of net destruction beginning at the centre. Its
reported radius is a mesh face with no interpolation.

The instantaneous chemical time uses the local number of molecules
divided by the magnitude of the net chemical rate. The largest ratio
of step to chemical time and its zone exclude cells with zero abundance.
A zero rate at positive abundance contributes zero to the ratio.
The step ratio cannot measure the actual fractional change when rates
vary or mixing and advection contribute. Compare with the stage budget.

For any completed TR-BDF2 refinement, check the target clocks against
the accepted substeps and count rejections from the stored controllers.

```sh
python3 -B scripts/refinement_cost.py "$REFERENCE" "$OUT" > "$OUT/cost.csv"
```

Keep the original reference and every bins-N.h5 for this check. A
request for N bins can require more than N accepted steps without a
rejection. The controller may propose a shorter step, and the target
scheduler avoids leaving a single floating-point tick when it can
divide the remainder into two admissible steps. Allocation totals sum
over all calls, including compilation in a cold process. They do not
measure peak memory.

New substeps.csv files include the incoming timestep proposal, the
target cap and the next proposal in seconds, plus counts of rejected
attempts. The one-bin replay has no target cap. The checker follows
the proposals from checkpoint to checkpoint, checks the caps and
reports how often the scheduler split a one-tick remainder. Older
records can recover total rejection counts but lack proposal history.

For a new fixed-grid replay with --convection, inspect the central
contributions to the TR-BDF2 timestep estimate.

```sh
python3 -B scripts/cloud_curvature.py "$REFERENCE" "$OUT" > "$OUT/curvature.csv"
```

The script checks the proposal history, central state continuity and
trial endpoints. It reads dterr_rtol from the starting checkpoint.
The three e terms for density, temperature and H₂ use the difference
between successive slopes of the logarithm over a unit step. The
H₂ term uses log(x + 0.05), as in ErrorControl.jl. The additional
e_log_xH2 uses log(x) and is blank if any sample is zero. This
comparison changes no state or acceptance decision. It can differ
in either direction from the shifted measure. The saved err_est
also includes other variables and shells. None of these indicators
measure the actual error against a refined trajectory. The check
requires a central column below 1 g cm⁻² so the solver uses full
weight for these variables.

### Diagnose the first interior convective flux

For a regular spherical Eulerian cloud with Newtonian gravity, the
[parcel replay](verification/continuum/freefall/heating/README.md#frozen-parcel-response-and-velocity-balance)
can be reduced to the first interior face with Python 3.11+ and h5dump.

```sh
python3 -B scripts/cloud_face.py "$RUN" "$REPLAY" > face.csv
```

Use the same run and the convection.csv and parcels.csv from one
invocation of cloud_parcels.jl. The checker matches both shells to
the checkpoint, then evaluates the two flux terms from the reported
optical depth and thermodynamic coefficients. It requires the first
face to be inside the tabulated halo's constant density core. The
nonzero root zero_flux_w holds the background coefficients fixed.
It is absent for zero loss or nonpositive driving. Its difference
from the saved velocity is a sensitivity measure in cm/s. The
velocity equation includes advection, diffusion and drag and need
not settle at that root.

### Check enthalpy transport against local energy scales

For a spherical Eulerian cloud with coupled lines and convection, use
a one-based interior face and an inclusive interval of saved steps.

```sh
python3 -B scripts/cloud_enthalpy.py "$RUN" 1 20 83 > face83.csv
```

The diagnostic estimates a common face power from both neighbouring
shells, checks consistency at export precision and divides flux by the
positive turbulent speed. It reports this contrast in erg cm⁻³ alongside
the evolved radiation energy density, the equilibrium radiation energy
density and a gas thermal scale. Blank ratios indicate an unresolved
power or nonpositive speed. See the [early coupled comparison](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/README.md)
for equations and an independent full-precision check.

### Examine turbulent heat transport at a shell boundary

The [parcel replay](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/README.md)
reconstructs a coupled cloud from checked checkpoints. Its separate
export adds temperature contrast, density deficit, driving, loss,
buoyancy, speed and convective flux at each shell's outer face.
Open **Convection and conduction** and compare the net deficit with
the two contributions. Dotted lines are negative. Probe the speed
and signed flux in the same zone or track them over recent seconds.
The final surface has no neighbouring shell, so the parcel fields
there are missing. The replay preserves the solver history and the
original radial fields. It does not advance the calculation.

### Check the central sound crossing, momentum and gas energy

Use a fixed Eulerian spherical cloud with regular centre, coupled H₂,
a checkpoint and explorer output at every step. FIRST must be at
least one. Use a fresh OUT and the solver project that produced the
run. The following example compares six shells including the centre.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_energy.jl "$RUN" "$OUT" "$FIRST" "$LAST" 6
python3 -B scripts/cloud_acoustics.py "$RUN" "$FIRST" "$LAST" > "$OUT/acoustics.csv"
python3 -B test/check_cloud_energy.py "$RUN" "$OUT" > "$OUT/comparison.csv"
```

Add `--peak-change` to the acoustic command to select the shell with
the largest absolute Δln ρ at each step. This uses checkpoint values.
The explorer offers signed Δln ρ and Δln T profiles for consecutive
steps with identical saved radii. Its “Largest density change” histories
leave the zone and both changes blank when rounding prevents a unique
selection. See the [comparison with checkpoints](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/).

The acoustic calculation uses the first shell radius and gas sound
speed. Dividing the magnitude of the mean of the two checkpoint
velocities by the stored Mach number recovers this speed, with
Float32 rounding. A zero stored Mach number leaves the estimate
blank. The Julia replay also reports the EOS sound speed directly.
The free-fall reference assumes uniform, pressureless gas at the
central density. It excludes the halo. Temperature and density
rates are changes of natural logarithms over one accepted step.
The mean momentum rate divides the change in face momentum by the
step duration and final dual mass. The individual force columns
are endpoint accelerations in cm s⁻², positive outwards. The
pressure difference is inner minus outer, including gas and
turbulent pressure, in dyn cm⁻².

In energy.csv the rates from conv through total are instantaneous
changes of specific internal energy in erg g⁻¹ s⁻¹. Heating is
positive. The script evaluates the same gas residual that prepares
the H₂ transfer. It reads the actual coupled line loss from the
matching saved frame at Float32 precision. This avoids repeating
the transfer and cannot verify its populations independently.
Combined matter and radiation rows are excluded by a hard check.
The total includes all terms and corrects for changing shell mass.
The other column contains the remainder after the named terms,
including compatible energy corrections and nuclear and neutrino
terms. It cannot measure a conservation error. Use conservation.csv
for that purpose.

The checker uses the gas and turbulent pressures to reconstruct the
first interior pressure force. It also compares the summed convective
power to the outer flux and reports the mean change in central specific
energy between successive endpoints. Strongly time-dependent sources
can make the endpoint rate and the interval mean quite different.

## Radiation equation errors in spectral cloud runs

At convergence of a line-coupled stage, Titan already evaluates all
residuals to refresh transfer. The driver uses the unweighted continuum
energy rows from this evaluation. These have units of erg/s, positive
when storage plus outward loss exceeds the supply. Only the accepted
stages enter radiation_budget.csv. An endpoint alone has weight one
for backward Euler, including fallback. TR-BDF2 uses 1/√2 and
1 − 1/√2. Multiply the weighted rows by the accepted step duration
before summing. This ledger describes accepted steps only.

- `centre_group1_erg` is the signed sum in the first shell and group.
- `signed_erg` sums signed contributions over the full mesh.
  `absolute_erg` sums their magnitudes before any cancellation.
- For each shell divide the sum of magnitudes by its final radiation
  energy across all groups. `relative` gives the largest ratio.
  `shell` is its first location and `group` the first group with the
  largest contribution there. Both count from one. `gross_erg` and
  `energy_erg` are that shell's numerator and denominator. An empty
  shell with a nonzero error gives infinity. Empty shells with no
  error are skipped and the peak fields are missing if all are skipped.

Inspect this local measure alongside the global energy budget. Neither
tests the physical closure or provides a discretization error estimate.

### Experimental power matching for time-dependent infrared transfer

For a fresh fixed spherical `z19` or `eulerian` cloud, `--transient-ir`
evolves group 1 half-chord means. Use `--matched-ir` to enable this
solver with additional coupling of the outgoing rays to the face power.
The saved radiation configuration has both `transient_ir = true` and
`matched_ir = true`. Branches and resumes inherit both choices. Missing
keys mean false. Neither option changes the chemistry, H₂ line transfer,
other groups or the timestep controller.

### Radiation energy precision

The experimental setting `radiation.compensated_exchange = true`
requires the fixed, transient IR grid. It is off in older runs.
On a fresh Eulerian or z19 cloud, `--compensated-exchange` enables
transient IR. On a branch it requires an existing transient IR history.
The branch keeps the full original low word for IR, adds zeros for
the other groups and retains the parent clock and controller.
No field is recomputed and the parent is read-only. For a cloud with
coupled H₂ lines provide the same `--h2-tables` directory on each call.

```bash
w=$(mktemp -d)
bin/titan run eulerian --out "$w/cloud" --nz 12 --transient-ir --steps 1
bin/titan branch "$w/cloud" --out "$w/wide" --compensated-exchange --steps 1
python3 scripts/compare_cloud_states.py --compensated-exchange \
    "$w/cloud/ck/ck_000000001.h5" "$w/wide/ck/ck_000000001.h5"
bin/titan resume "$w/wide" --steps 1
```

When constructing a state directly, set the configuration first. Each
radiation group then carries a Float64 remainder in addition to the
rounded energy density. The extra memory relative to transient IR
alone is 8 × (groups − 1) × shells bytes per state. Opacity, emissivity,
fluxes and the H₂ transfer still see the rounded field.

When emission and absorption nearly cancel, the product of light
speed, opacity and a lost energy increment can be important for the
gas residual. The explicit absorption product includes the weighted
remainder of both endpoints and the rounding error of their weighted
mean. The derivative follows the smooth product, as in the original
IR update. The low words also enter fixed-volume storage, BDF history,
the thermal correction, the energy ledger and checkpoint continuation.
The separate gas and total energy checks and all solver tolerances
remain unchanged.

The new mode writes `titan-v2.3` with `/state/E_lo` in the same
layout as `/state/E`. Loaders reject missing or invalid low words.
The older mode continues writing `titan-v2.2`. Use
`scripts/compare_cloud_states.py --compensated-exchange BASE TRIAL`
for equal-time profiles with only this switch changed. The residual
budget in each accepted step measures the time integral of the absolute
radiation equation defects before cancellation. Dividing by the final
radiation energy in the same shell can produce a large ratio where
exchange is stiff. Compare this diagnostic and the gas energy balance
across timestep refinements before using a trial as a scientific result.

### IR reconstruction

On a fresh fixed cloud `--ir-rings P` subdivides each projected annulus
into P impact rings, uniformly in half chord height at its outer radius.
P defaults to one. A larger value enables transient IR and stores
`radiation.ir_rings` in the checkpoint. A restart inherits that resolution.
At N shells the angular history takes 32 × P × N(N+1)/2 bytes. This
changes the group 1 pressure and flux quadrature only. The H₂ line solver
has its own angular grid. The incoming CMB is isotropic. Rays carry signed
departures from it, so cool absorbing matter can reduce the intensity
below the incident value. Use the net lab-frame power to measure escape.

For a fresh fixed cloud, `--reconstruct-ir` implies `--transient-ir`
and can be combined with `--matched-ir`. This experimental option
stores `reconstruct_ir = true` in the radiation configuration.
The default remains false, including for older checkpoints. A restart
inherits the saved setting. Each half chord still stores one mean in
each direction with its rounding tail. The solver uses the local
stationary intensity profile consistent with that mean, limiting the
reconstructed source if the inferred incoming intensity would be
negative. The physical source in the new transport step is unchanged.
This preserves a steady solution on a prescribed grid. Accuracy across
moving fronts and under joint time and spatial refinement still needs
verification.

The implicit energy row uses lab-frame face power including advection,
pressure work and the correction for a moving gas in the incident bath.
Its first moment equation blends a thin ray constraint (weight w) and
the thick momentum equation (weight 1 − w). A correction to a stored
shell mean alone cannot propagate changed illumination to outer shells.
Use the same optical-depth weights to transfer a fraction of the power
difference into the outward hemisphere at each interior face.

In power divided by c, let P be the net ray power there, L the lab
power, and H the outward hemisphere contribution including the bath.
The incident intensity of each outward beam is multiplied by

    1 + δ = 1 + (1 − w) (L − P) / H.

P already includes the response to earlier faces. Incoming rays and
the tangent condition at the origin are unchanged. Over a half chord of
effective depth d = (χ + 1/(c θ Δt)) ℓ the change in the incident beam
contributes exp(−d) times that change to the exit and
(1 − exp(−d))/d times it to the stored mean. Recompute the pressure
ratio K/J. Its feedback through pressure work is iterated eight times,
including in Newton products. This is sufficient to reduce a contraction
factor of 0.01 to roundoff. The actual absolute error in δ must meet
`newton_tol` before accepting the stage. A negative incident intensity,
negative gain or missing positive H at a required match also triggers
rollback. No intensity floor is applied.

Keep P on the inner shell's side. The outer shell already received
δH through the rays, so subtract this term once when reconciling its
stored mean with the energy row. This also applies to backward Euler.
The method assumes a common fractional change across outgoing directions.
It cannot recover missing angular structure from one moment. Check
spatial and angular resolution, amplification and the power available
from each shell before interpreting a new trajectory.

Run `julia --project=. test/test_matched_ir.jl` for a prescribed
hemispheric pulse, derivative checks, shell balance, and checkpoint
continuation with both integrators.

### Experimental midpoint check on a fixed illuminated sphere

With transient IR and multiple groups, the TR-BDF2 solver also checks
the unweighted energy rows for groups 2 and higher before BDF2. Group
1 has separate angular history and endpoint positivity checks. Hold
the converged fluxes, opacity, emission, advection and work fixed. For
row R in erg/s, decreasing the endpoint energy density E to zero leaves

    R₀ = R − (V / tr_dt + Δm c κ_E / 2) E

Here V is the shell volume and Δm is the stage mass. If R₀ is positive,
no nonnegative E can close that frozen row. Sum positive R₀ within each
shell and multiply by tr_dt × (1 + B_BDF), the TR weight in the full
step budget. Divide by the same local Δm cₛ² used in the H₂ thermal
check. A fraction above the requested relative timestep accuracy
(`dterr_rtol`) rejects the proposal. This is a separate local budget,
without the embedded estimator's allowance for controller overshoot.
It cannot detect every radiation error. Transport and material
coefficients can change when the coupled system is solved again.

The response near a positivity boundary has no assumed power law.
Bisect the timestep and cap growth on the first acceptance after a
retry. This counts toward `rejected_error` and never by itself
triggers backward Euler fallback. At the minimum timestep the solver
returns `radiation_floor` without advancing. Nonfinite defects fail.

The `step_errors.csv` ledger records a check only after both TR-BDF2
stages converge. `check` counts those evaluations within each attempted
`step`. Failed stage solves, rejected radiation midpoints and backward
Euler advances have no curvature estimate. Resume trims any rows past
the committed checkpoint. `dt_s` is the proposal in seconds. `accepted`
records whether `value` met the controller's `limit` in units of
`rtol`. The first maximum in solver traversal order wins a tie.

New histories also record `material_family`, `material_k`,
`material_component` and `material_value`. These identify the maximum
over all terms except radiation energy `E`, with the same weights and
stages. When radiation leads, the Explorer shows this competing term
in the curvature readout. The Curvature CSV includes both accepted
and rejected checks. Resuming an older ledger preserves its width.
Missing material fields mean the competing peak was not recorded.
An endpoint checkpoint lacks the intermediate values needed to
reconstruct that peak.

For an individual check led by `E`, dividing every radiation error by
a factor f ≥ 1 would give `max(material_value, value/f)` on those
same stages. This diagnostic does not change acceptance or predict
how the stages would evolve at a larger timestep. Use a coupled replay
and compare observables at matching physical times before changing policy.

On a new run or branch, experimental `--chemistry-rtol-factor 4`
allows four times the global curvature tolerance for all six
`x_chem` abundances. The reported `x` weight includes division by
this factor. The default is one. Resume inherits the checkpoint setting.
The nuclear network, thermal and radiation error terms, nonlinear
convergence and H₂ transfer tolerances are unchanged. Larger steps
can change all coupled fields. Compare shock crossings, abundances
and radiative fluxes at matched physical times against a refined
trajectory before using a relaxed factor in another regime.

The entries `before`, `mid` and `after` are the actual stage values
in solver units. With γ = 2 − √2, form the absolute difference of the
two slopes over fractional step lengths γ and 1 − γ, then multiply
by `weight` × (1 − γ) / (3 × `rtol`). For velocities `u` and `w`
use the values directly and divide by the speed `scale` in cm/s.
Their `k` counts faces starting at one on the inner boundary. For
`rho`, `T`, `E`, `x` and `y`, first take the natural logarithm of
each value plus `scale`. Here `k` counts shells from one. The
`component` is the one-based radiation group, chemistry species or
network nuclide respectively for `E`, `x`, `y`, and zero otherwise.
The estimate measures curvature in these coordinates. It cannot
establish the physical error of a particular observable.

In `radiation_midpoints.csv`, `step` is the attempted step and
`check` orders its evaluated midpoints. `dt_s` and `tr_dt` are
the proposed full and TR durations in seconds. `shell` maximizes
`fraction`, the ratio of `erg` to `acoustic`, both in erg.
`group` gives its largest contributor, zero for no excess. Indices
start at one. `limit` and `retry` describe this check alone.
The step can still fail later. Resume discards rows beyond the durable
step. The per-step status count `rejected_radiation` includes only
these accuracy rejections.
The step output costs one row. The in-memory pair of residual vectors
is transient and never needed for restart.

For a spectral run matching the project and runtime, select a verified
interval with at least two steps and use a fresh OUT directory.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. \
  test/check_radiation_budget.jl "$TABLES" "$RUN" "$PREFIX" "$OUT" "$FIRST" "$LAST"
```

The test compares all continuous and restarted states with the original
checkpoints, exercises recovery from a stale tail and compares the
radiation, line and total energy records byte for byte.
