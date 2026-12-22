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

A cold Julia build can take many minutes. Smoke bypasses automatic image
generation. Setup instantiates Julia dependencies. With an installed
environment, status and list-problems need no Julia start. The launcher
defaults to two Julia threads and one BLAS, precompile and image worker.
The solver can still allocate substantial memory during compilation.

## Small working copy

For solver and explorer development, a partial clone can skip the
historical archive and saved verification runs. Keep both molecular
table manifests because the supervisor hashes them for provenance.
Use a new directory and a server that supports Git object filters.

```sh
git clone --filter=blob:none --depth=1 --no-checkout \
  --branch science-red-verification https://github.com/yipihey/titan.jl.git titan-small
cd titan-small
git sparse-checkout set --no-cone '/*' '!/archive/' '!/docs/verification/' \
  '/docs/verification/h2/tables.toml' '/docs/verification/h2/cia/tables.toml'
git checkout science-red-verification
bin/titan list-problems
```

Run `bin/titan setup` to instantiate the Julia environment. Git ignores
`Manifest.toml`. For a replay, copy the manifest from the recorded run
before setup. The external molecular tables are still required.
To fetch a saved study, use e.g.
`git sparse-checkout add --no-cone '/docs/verification/lw-predictor/'`.
For all cross-study checks, fixtures, history links and reference files
at this revision, run `git sparse-checkout disable` while online.
These commands leave existing run directories in other checkouts alone.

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
outward velocity in panel E. Repeat at other mass coordinates and resolutions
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

## Inspect runs locally

Open the HTTP address printed by `bin/titan explore` and keep that
process running. The viewer generates the run catalog for the selected
directories. Opening `explorer/index.html` directly cannot load it.
To reuse a local bookmark, pass the same available `--port` at startup.

```sh
bin/titan explore runs/cloud
bin/titan explore runs/cloud runs/branch runs/previous/export
bin/titan explore --first-run 66 runs/retained runs/next
bin/titan pack-explorer runs/cloud runs/cloud-view
bin/titan explore runs/cloud-view
```

For the experimental moving cloud, `bin/titan explore --cloud-clock DIR`
opens the three adaptive histories by themselves. Add a managed run or
an existing export to show the link in the main explorer. Use the
[physical clock verification](verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/README.md)
to generate DIR. The viewer pins the three source contracts and reads
only their published numeric profiles. The live page checks for new
verified frames every 45 seconds. A changed prefix forces a full
reload. The profile CSV and shell history export retain both words
of the elapsed time and the signed per-step energy terms.

The third example publishes just `run66` and `run67`. When retiring the
first 65 entries, keep the remaining paths in their original order so
existing links still refer to the same data. Omitted runs have no data
routes on this server. Their files stay on disk.

To monitor a continuation of a packed infrared run, explicitly pair
the saved profiles with the directory written by `cloud_ir_coupled.jl`.

```sh
bin/titan explore --first-run 66 --stream-progress "$PACK" "$LEG" "$PACK"
```

The parent directory of `$LEG` must exist. Leave the output path
itself free for the driver to create. Until the first checkpoint
is published, the explorer shows just the saved profiles.
Refresh reads only completed log rows through the last checkpoint write.
It checks consecutive step numbers and both words of the clock against
the last saved frame, then checks the size and SHA-256 of the latest
checkpoint. The provisional notice shows Newton iterations on the
accepted attempt and GMRES iterations including retries. It does not
infer whether a worker is still running. The directory pairing is
supplied by the operator. These checks do not prove ancestry or verify
the new material and angular states. Keep the profile slider and exports
on the saved history until the full replay audit passes. A missing
or inconsistent log never replaces the snapshot.

When the driver writes `stages.csv`, the live notice also shows the
retained TR and BDF counts and the GMRES work outside them. The latter
can include both discarded endpoint solves and failed attempts. Each
pair is checked against the step clock, angular digest, observer version,
closure errors and totals. The time error estimate is for the accepted
duration only. It cannot explain a failure at a larger duration.

The last two commands in the first example make and open a frozen, losslessly compressed
snapshot. Choose a new directory outside the run. Use the managed
directory as input to include its joined histories and provenance.
A bare export has only its own metadata. To preserve a checked replay,
pass the same `--ir-replay`, `--depth-replay`, `--tracer-replay`, `--radiation-replay` or
`--heat-replay` arguments used with `explore` when packing the managed
run. Each replay must refer to that source. For example, with an HD audit
and its checkpoint manifest, use

```sh
bin/titan pack-explorer "$Z" "$PACK" --ir-replay "$Z" "$PIN" "$AUDIT"
bin/titan explore "$PACK"
```

Add `--depth-replay RUN PREFIX AUDIT` to either command that reads
the managed run. It can coexist with the HD or IR replay. Generate the
audit from [verified H₂ optical depths](verification/z19-gravity-time/thick/README.md)
using `check_line_depths.py --explorer`. Open the H₂ optical depth button
or add `?run=run1&view=h2-depth` to the viewer URL for the first run.
The history export includes the selected transition, its quantum numbers,
the central optical depth and a separate upper bound over all rays.
The comparison only covers the supplied checkpoints. Later frames have
empty cells and no depth replay identifier.

The frozen copy includes the joined measurements and replay identifiers.
Reopening it requires no external inputs. Keep the original checkpoints
for continuation and the audit files to independently verify the replay.
Packing a live run requires a stable published version during the read.
If it changes, retry after publication.

The radiation and photosphere legends show the photon energy limits in
eV. The server reads them from the configuration identified by the
checkpoint and checks the number and indices of the saved energy fields.
The radiation budget identifies the band with the largest local error
ratio. Packed copies retain the limits. Cross-run group profiles require
identical limits at full precision. If the limits are missing, for
example in an older snapshot or a bare export, inspect each run's
groups separately. Gas profiles can still be compared.

### Sharing a compact offline replay

Use `pack-explorer --compact` for an offline download with at least two
equal-sized frames. It keeps every Float32 bit and groups the differences
for each byte position in time order before XZ compression. The reader
checks the original profile digest and uses the same browser protocol.
This needs Python's `lzma` module. For frequent requests or changing
frame sizes, the default gzip format allows direct compressed delivery
to compatible clients. Both formats are for inspection. Retain the
original checkpoints and configuration for continuation.

On the 375-frame Run 102 export through step 1828, 20,149,500 bytes
of profiles became 4,523,966 bytes with gzip or 3,349,528 with XZ.
The complete snapshot directories occupied 5,164,548 and 3,990,115
bytes respectively by file length. Reading and checking the snapshots
on the run host took about 0.06 and 0.32 seconds in a single warm
measurement. Both returned identical profiles, frame index and
performance history. Compression depends on how the profiles evolve.

For a recipient without a checkout, include the viewer and the packed
snapshots once in a single archive. This example uses a clean checkout
at the revision that created the snapshots. It includes the small fixture
catalog that the command parser reads at startup. Use a fresh directory.

```sh
mkdir replay
git archive HEAD bin/titan explorer/index.html test/fixtures/abn02/library.toml \
  scripts/explorer/serve.py scripts/explorer/reviews.json \
  scripts/cloud_prefix.py scripts/force_window.py scripts/compare_cloud_states.py \
  scripts/central_h2_budget.py scripts/explorer_profiles.py scripts/clock_profiles.py \
  scripts/stream_progress.py | tar -xf - -C replay
git rev-parse HEAD > replay/revision.txt
bin/titan pack-explorer --compact runs/cloud replay/cloud
bin/titan pack-explorer --compact runs/branch replay/branch
tar -czf replay.tar.gz replay
```

After extraction, start the viewer from inside `replay` with
`python3 -I -B bin/titan explore cloud branch` and open the printed
local address. This uses Python 3.11 or later and its standard library.
Keep the solver inputs and checkpoints separately for restart.

### Live transfers

Compression for live and ordinary saved runs is automatic. For histories
with equal frame sizes, the viewer sends the first frame in each response
and lossless differences for the rest. The same encoding applies to new
packed copies. Existing byte-plane archives still open. A changing grid
can use the original layout. See the [measurements](verification/explorer/transfer/README.md).
The browser
retains the active profiles, index and timing table in memory. On refresh
it offers a SHA-256 digest for each available prefix. For each match
the server sends just the remaining bytes. It checks the index after
joining the solver histories, so even a correction to a past step can
trigger a full index transfer. A restart can replace any of the three
files. Older viewers and browsers without secure hashing load full files.
The browser reuses derived profiles only through the unchanged part of
the history. A scalar correction invalidates that frame and its successors.

On reopening a run, a browser may keep a compressed profile in its
private HTTP cache. It must contact the server before reuse. The server
checks the requested run version and hashes the entire profile again.
An unchanged profile can then load without another body transfer.
The catalog, index, performance rows and partial profiles use no-store.
See the [transfer measurements and format](verification/explorer/transfer/README.md).

Open the printed loopback URL. Ctrl-C stops the viewer independently
of the solver. No publication, file copying or Internet access is required.
The server reads only the selected directories. Run numbers follow argument
order. The table distinguishes a saved export, a managed process and an
unverified writer. Inspect the underlying status if the solver stops.
A numerical stop carries no implication for stellar death.

- At the last frame, refresh follows new frames every 30 seconds. Scrubbing
  backward holds a frame for inspection. A version change during reads
  triggers a warning and preserves the last complete view for retry.
- Pin a profile and scrub to compare times. Across runs the default requires
  the same step. Choose **exact elapsed time** for convergence tests.
  It requires identical saved seconds, even if step numbers differ.
  Missing seconds or a one-tick difference suppress the overlay. Check
  that the starting epochs agree before interpreting the comparison.
  To share a pair, use `?run=run2&compare=run1&step=27&view=contrasts&zone=119`
  with the names from your catalog. This opens the two runs at exact elapsed
  time and leaves saved checkboxes unchanged on subsequent visits. An
  unavailable or duplicate run produces a warning and no overlay.
  Choose **nearest time** to allow different times. Nearest matches
  report the signed offset, take the first frame on ties and do no
  interpolation. A warning marks a target outside the comparison run’s
  saved range. A large offset or repeated density can put the selected
  frame in a different physical phase.
- Choose **central nH crossing** to compare collapse stages. For example,
  `?run=run93&compare=run94&nh=1e8` shows each run's first saved frame
  at or above 10⁸ cm⁻³. Append `&side=before` to see both preceding
  profiles. Use the Before and After buttons to move between the pairs.
  Scrubbing away from the crossing hides the overlay. The table and
  CSV keep the two endpoint times, age offsets, temperature, H₂ and HD.
  The milestone uses Xₚρ_c/m_H with Xₚ from the verified initial
  configuration. Density is reconstructed from the logged central
  value. Check the HDF5 state for a value indistinguishable from the
  threshold at this precision. Missing composition, gaps or changes
  in the first shell can prevent a comparison. The mass density
  alternative `&density=1e-14` takes g cm⁻³ and uses nearest-density
  overlays. See the [checkpoint comparison](verification/pressure-precision/growth/acceleration/stages/brackets/README.md).
- Use `?run=run56&view=binding` to compare the instantaneous power
  from net neutral three-body H₂ formation with H₂ line cooling.
  The radial profiles and time histories report signed binding power
  and its ratio to positive gas loss after continuum return. A gap
  indicates unavailable data or, for the ratio, nonpositive line loss.
  The equation of state already includes the binding energy. A ratio
  above one cannot by itself establish that the gas heats up.
- Use `?run=run102&view=h2-front&step=1652` to follow the inner boundary
  of a molecular envelope. From a centre with fewer than half the hydrogen
  nuclei bound in H₂, find the first shell at or above half. The history
  export gives the number of shells inside it, the inner face radius in cm,
  enclosed gas mass in solar masses and the outward increase in molecular
  fraction. Missing data, a molecular centre or no crossing leave a gap.
  These quantities use saved Float32 profiles. The boundary advances by
  whole shells. Its speed alone cannot establish a shock. Use
  `view=molecular` for a molecular region connected to the centre.
- Use `?run=run60&view=h2-net` to see when chemical channels oppose
  one another. The signed fraction divides the separately saved net
  H₂ rate by the sum of absolute channel rates. Each channel already
  includes reverse reactions. A small fraction warns against attributing
  net heating to the neutral three-body term alone. Separate Float32
  rounding can give a magnitude slightly above unity. The same quantity
  is available in Structure, at the density peak and in CSV exports.
- Use `?run=run95&view=lw-energy&step=451` to plot the largest local LW
  fraction of radiation energy. The radial plot divides group 3 energy
  by the sum over six groups in each shell. Missing energies leave a gap
  in that shell and in the history maximum. The profile and history CSVs
  export both quantities. Compare the energy fraction with the rate
  in `view=lw-step`. A small energy fraction alone cannot establish the
  effect on the chemistry or the gas energy. See the
  [checkpoint checks](verification/z19-wide/three-body/hd-cycle/join/intersection/lw.md).
- Use `?run=run92&view=lw-range&step=194` to count shells outside the
  10–10,000 K temperature range documented for H₂ self-shielding.
  Structure and profile CSVs give the individual flags. The count is
  a lower bound when Float32 rounding hides which side of a boundary
  the temperature lies on. This diagnostic leaves the rates unchanged.
- Use `?run=run92&view=hd-exchange&step=151` for the signed HD
  exchange rate divided by that same sum of absolute rates. Negative
  values indicate loss of H₂. The [stationary comparison](verification/pressure-precision/exchange/pool/README.md)
  tests how conflicting equilibrium ratios can drive this exchange.
- Open **Accepted steps and run cost** with `?run=run55&view=steps`
  or scroll down. The central temperature and density plots use
  every accepted step, even between sparse profiles. Clicking a
  point selects the nearest available profile. The step readout
  retains the actual measurement.
- Pin a profile and select another in the same run. **Interval CSV**
  reports work and central extrema after the earlier step through the
  later one. The temperature range is the difference between the
  highest and lowest recorded temperatures in this interval. The
  export gives the first step at each extremum. It also
  includes both the sum of accepted step durations and the difference
  in stored clocks. Step timings have four significant digits in
  perf.csv and include retries. Compilation can dominate the first
  step after a restart. Missing iteration counts leave a blank total.
  Missing steps or incompatible clocks disable the interval export.
  For fully sampled profiles, compare the signed sum of energy errors
  with the sum of their magnitudes and the total absolute H₂ escape.
  The peak is the first step with the largest error magnitude. The
  displayed error retains its sign. Each total requires all its inputs
  and matching step durations and clocks. Sparse or unmatched energy
  records leave gaps. The Track selector also offers a signed step
  imbalance divided by the magnitude of that step's escaping H₂ energy.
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
- **Compare H₂ formation in the centre and cloud** opens the selected
  run’s Track view. A direct link takes the form `?run=run1&view=h2-formation`.
  For the first observed central rise above H⁻ production, the explorer
  reports two consecutive accepted steps with both channels positive.
  The crossing compares neutral three-body production against H⁻.
  The curves compare the same three-body channel against total net
  chemistry in shell 1 and the cloud, including reverse reactions
  and excluding transport. Negative ratios and values above one are
  possible. The two curves use only the selected run.
  History CSV gives `centre_neutral_over_net`, `cloud_neutral_over_net`
  and the signed volume integrals `cloud_neutral_s`, `cloud_hm_s` and
  `cloud_net_s` in molecules/s. The cloud ratio divides the integrals.
  This requires a spherical mesh with a regular centre in the config
  identified by the latest checkpoint. Missing rates or unresolved
  shells leave gaps. `cloud_net_roundoff_s` propagates Float32 half-spacing
  estimates for each log radius through the enclosed volume and includes
  each rate mantissa’s rounding error. The cloud ratio is blank when
  this estimate reaches the magnitude of the net integral. It excludes
  integration and model errors. See the [checkpoint comparison](verification/continuum/angular/continued.md#explorer-comparison).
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
- Open the H₂ line tab or append `?run=run100&view=h2-power&step=1500`
  to the explorer URL. For full spheres with continuum return recorded,
  the power panel integrates each shell over its volume. Cooling and
  heating are positive magnitudes. Their difference is net gas loss.
  The continuum return has already reduced that loss. Add it back
  only to reconstruct the exchange before the return. The half-power
  button selects the first shell enclosing half the positive cooling.
  The signed difference from line escape uses rounded profile data.
  Use the saved solver closure for a conservation check. Line escape is
  a steady boundary power and the photospheric continuum luminosity
  can refer to a different radius and transport time. See the
  [five-frame replay](verification/accretion-cost/wings/power/README.md).
- For the mean velocity change on fixed primordial cloud grids, select
  **Centre · step mean acceleration / |gravity|** or use
  `?run=run106&view=step-acceleration&step=166`. Probe `step_accel`
  at any interior face. The browser differences the outer speeds recovered
  from consecutive shell means, divides by the accepted step duration and
  normalizes by the mean endpoint gravity magnitude. The ± value propagates
  the rounding widths for the two speeds. A skipped frame, mismatched
  clock or changed grid leaves a gap. The [checkpoint comparison](verification/infrared-recovery/cloud/nested/graded/dynamics/faces/README.md)
  shows why the instantaneous central force can be misleading.
- Click a profile or enter a zone to read the stored field and its definition.
  The momentum panel shows the outward signed RHS per dual cell mass on the
  **outer face** of each zone. The outer boundary has a separate equation and
  has no sample. Pressure includes turbulent pressure. Advection contributes
  to momentum change, so the net term need not equal material acceleration.
  The net comes from the assembled row before Float32 component rounding.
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

For a primordial cloud, add `--checkpoints FIRST LAST` to compare an
inclusive interval directly against local HDF5 checkpoints with h5dump.
The check uses both clock words, the central temperature and log₁₀(ρ/m_H),
and the profile bytes for outer radii, gas temperatures, densities and
all six chemical fractions. The binary profiles must match after Float32
conversion. This check reads one complete frame at a time in the selected
interval. Choose completed checkpoints even if later frames are visible.

The check reads the versioned index and profiles and uploads no local
files. It verifies the provenance digest, labels and units of each field,
all diagnostic scalars, solver statistics, energy terms and the layout
and bytes of every profile. It recomputes cumulative imbalance and
absolute escaped energy as exact rational sums of the CSV decimals
before comparing the displayed numbers. The default streams profile bytes
in chunks of at most 1 MiB. An HTTP 409 means the selected version changed
or is unavailable. Retry with the current index after publication.
Sparse recordings, branch starts and standalone exports have different
history coverage and are outside the scope of this check.

### Inspecting H₂ transfer and cooling

For managed runs with a stage history, use Track to select the TR or
endpoint H₂ coupling iterations, gas loss, escape, relative power
mismatch or largest thermal mismatch. History CSV includes the results
at every saved frame. The two transfer counters, when available, include
rejected attempts. A cache hit reuses an identical transfer input.
Counts exclude profile generation. A cold restart can reduce cache hits.

Newer stage histories also give Newton and GMRES iterations, the number
of solves with predicted coefficients, the thermal mismatch on the first
refresh and the one-based shell with the largest final thermal mismatch.
Track and History CSV show these only when recorded. Each count covers
one accepted stage. Whole-step GMRES includes retries. A step can also
repeat a stage with a rebuilt Jacobian. In those cases the recorded
stage counts need not add up to the step totals. A predicted field
always requires another gas solve using freshly transferred coefficients.

Diamonds on the accepted Δt plot mark the first rejected proposal
(`tr_first_dt_s`, in seconds). Select a step to read the first and
accepted durations and the breakdown of accuracy retries. The step
CSV gives `tr_midpoint_retries` for radiation midpoint rejections
and `tr_curvature_retries` for time error rejections. This requires a
TR-BDF2 step with a matching profile, at least one accuracy rejection,
zero stage failures and one ordered record in `radiation_midpoints.csv`
per attempt. A missing record leaves a gap. The midpoint history
cannot identify the specific variable that limited a curvature test.

The Steps plots and CSV separate `gmres_h2` (the sum over recorded
accepted H₂ stages) from `gmres_outside_h2` (all attempts minus that
sum). Both count linear iterations. The difference includes any
discarded work, even if there was no timestep rejection. A missing
stage, mismatched clock or duration, or sum larger than the total
leaves a gap. Pin two snapshots to sum over the intervening steps.
The interval breakdown requires complete records throughout.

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
| status.toml, summary.md, events.jsonl | Atomic status, snapshot at the end of the previous completed invocation, launch history |
| solver.csv | Accepted dt, next-step limiter, Newton iterations on accepted stages, all GMRES iterations including retries, rejection counts |
| conservation.csv | Changes in total energy, work, sources and imbalance in erg, relative imbalance normalized by the energy scale |
| radiation_budget.csv | Coupled spectral runs only. Raw continuum radiation equation errors for each accepted step, in erg and relative to local radiation energy. |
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
- In the explorer, choose **Explain selected mass change** on a surface
  mass or radius track. **Per step** compares the enclosed mass at the
  larger of the two surface radii, held fixed for the interval. The
  remainder of the change comes from switching faces. Use **Earlier
  change** and **Later change** to inspect switches, or **Cumulative**
  to sum the signed terms across consecutive valid intervals.
  The history CSV gives `surface_step_flow`, `surface_step_shift` and
  `surface_step_growth` in solar masses. The first two sum to the third
  up to rounding. Missing data or an unmatched radius leaves a gap.
  See the [Run 100 comparison](verification/accretion-cost/surface/README.md)
  for the effect of choosing the smaller radius instead.
- Under **Nuclear burning**, inspect enclosed deuterium mass, mean
  mass fraction and the contributions of fixed-radius evolution and
  surface selection. The [checkpoint comparison](verification/accretion-cost/surface/deuterium/README.md)
  explains the export uncertainties. The explorer derives these
  histories from existing fields.
- The grey photosphere and each radiation group select the outermost
  face where the relevant optical depth exceeds 2/3. On fixed grids
  with the required profiles, dots mark changes of face. Under
  **Photospheres of the groups**, compare the change in signed grey
  continuum luminosity at fixed radius with the effect of the face
  choice. The history CSV includes `L_ph_change`, `L_ph_fixed`,
  `L_ph_shift` and `L_ph_error` in L☉. See the
  [Run 100 flux check](verification/accretion-cost/ionization/correction/managed/extended/phase/README.md).
- When present, Mdot_flux is the signed instantaneous spherical Eulerian
  mass flux through each outer face, positive inward. It uses the same
  upstream reconstruction and boundary flux as the mass equation.
  Mdot_flux_surface samples the selected face and Mdot_flux_outer
  samples the same face as Mdot_surface, capped at the last interior
  face. Both histories have gaps before surface detection. Changes in
  enclosed mass also depend on face selection and time integration.
  Older exports retain their original fields. Use a separate export
  when replaying checkpoints with additional fields.
- R_accretion_shock and M_enclosed_shock mark a candidate sonic transition.
  Titan checks the next six faces beyond the slow region. Refinement
  shortens the search distance and smooth infall can meet the velocity
  test. NaN means unresolved. Compare the explorer's central density and
  H₂ criterion with has_protostar. In the [nested grid replay](verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/README.md)
  the two first passed 33 steps apart on Run 101.
  r_ph is the separate Rosseland photosphere.
  L_ph, L_conv_ph and L_cond_ph are evaluated there.
- logn_c is log10 of central density divided by hydrogen mass. The
  primordial_nH milestones additionally multiply by initial hydrogen mass
  fraction. Neither estimates the evolving free proton fraction.

These boundaries are face estimates. Plot j_surface and j_hydrostatic
with the radius history to identify jumps of a single grid cell.
The core histories `core_static_at_peak` and `core_viscosity_at_peak`
use the same face as `core_imbalance_face`. Both are signed and
normalized by the magnitude of gravity. Opposing artificial viscosity
can maintain slow flow despite a large pressure and gravity imbalance.
These endpoint forces exclude advected momentum and mass changes.
The history `core_previous_extent` takes the current forces over the
previous step's Mach 0.1 core faces. Compare with `core_imbalance`
to isolate the effect of changing the selected faces. Gaps mark
unavailable comparisons, including missing steps, an empty previous
core or different stored grid radii. Float32 log radii can hide small
grid changes.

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

### Compress saved verification tables

The Run 66 Lyman–Werner checks read `shells.csv` from new experiments
and `shells.csv.xz` from archived solver blocks. The radiation stage
checks use the same reader for `stages.csv`. Keep just one representation
at a given path. For a separate plain copy, run
`xz -dc path/to/shells.csv.xz > "$OUT/shells.csv"` in a fresh output
directory. The Python checks use standard-library LZMA. The Julia
preconditioner comparison needs `xz` on PATH for archived inputs.

In the through170–through220 Run 66 replays, 37 block tables take
10,282,388 bytes in XZ instead of 46,243,447 bytes in CSV. Decompression
reproduced every byte. The block checks covered 244,700 shell rows and
the 15 interval and refinement endpoint checks reproduced their original
update tables. This reduces the checked-out data. Git retains old blobs.

The mixed IR checks also read paired `mixed.csv` and `shells.csv`
tables from XZ. Across 21 verification directories, 73,052 data rows
occupy 6,355,528 bytes, down from 17,774,763 bytes. All 42 files
decompressed byte for byte. Repeating the early260 quarter-step
checks reproduced both stiff.csv and integral.csv exactly.
Compare an archived directory with fresh output using
`python3 -B test/verification_csv.py "$ARCHIVED" "$FRESH"`.
This compares all file contents including CSV headers and line endings,
expanding only files with a `.csv.xz` suffix. Missing, extra or
ambiguous entries fail the comparison.

An additional 13 tables from the mixed IR, ion, force and Lyman–Werner
checks occupy 4,419,492 bytes in XZ, down from 15,109,390 bytes.
Each table decompresses to the original bytes. The hydrogen inventory,
step 246 stiff exchange, steps 260 and 264 LW competition and step 264
force summaries also matched byte for byte. The
[Run 67 replay test](verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/README.md#fixed-radius-velocity)
uses `xz` on PATH for archived reference tables. It checked all 60
frames at 375 and 1280 pixels. The browser receives the same profile
data as before.

For a completed trial archive with many repeated tables, use Python
3.11 or newer and a fresh output path. Both gzip and XZ tar inputs
are supported.

```sh
python3 -B scripts/repack_steps.py trials.tar.gz smaller.tar.xz
tar -xJf smaller.tar.xz -C "$OUT"
```

The packer groups equal filenames in step order and verifies the
paths, types, modes, sizes and SHA-256 digests of the contents after
compression. It needs temporary disk space for the uncompressed tar.
Keep the smaller copy only if it saves space. Changing the container
changes the archive checksum. Update links and replay commands and
compare the analysis tables before replacing an archived copy.
Live export files and checkpoints have separate version and restart
checks. Leave them in place.

### Archive offline Julia trial records

The thermal retry probe with `--store-trials` saves a separate
`call-N.jls` for each captured solve. Consecutive records can share
most of their contents. Keep numeric order and use a Zstandard
window large enough to reach the previous record. A 32 MiB window
(`--long=25`) covered several of these 3 MB records at once.

For a completed probe, use a fresh absolute `$OUT` outside the probe
directory. This example needs Python 3, tar, zstd and shasum. It leaves
the originals in place. Run it separately for each probe. Keep the
archive, checksum list and the original Julia environment together.

```sh
(
    set -eu
    mkdir "$OUT" "$OUT/restore"
    cd "$PROBE"
    python3 -B - <<'PY' > "$OUT/files"
from pathlib import Path
paths = sorted(Path(".").glob("call-*.jls"), key=lambda p: int(p.stem[5:]))
if not paths or any(p.is_symlink() or not p.is_file() for p in paths):
    raise SystemExit("Expected ordinary trial files")
for p in paths:
    print(p.name)
PY
    while read -r f; do shasum -a 256 "$f"; done < "$OUT/files" > "$OUT/debug-calls.sha256"
    COPYFILE_DISABLE=1 tar -cf "$OUT/debug-calls.tar" -T "$OUT/files"
    zstd --single-thread --long=25 -5 "$OUT/debug-calls.tar"
    cd "$OUT/restore"
    zstd -d ../debug-calls.tar.zst -o restored.tar
    cmp restored.tar ../debug-calls.tar
    tar -xf restored.tar
    shasum -a 256 -c ../debug-calls.sha256
)
```

The two uncompressed tar files and restore directory are temporary
verification copies. To restore only the probes in a fresh directory,
use `zstd -dc /path/to/debug-calls.tar.zst | tar -xkf -` and verify
against the accompanying SHA-256 list. Deserialize only trusted data.
Missing call numbers can occur in the source. Preserve them as gaps.

Two local thermal probes ending at steps 195 and 245 had 108 saved
records totaling 329,844,323 bytes. Their two compressed archives used
12,090,043 bytes. All restored records matched the original SHA-256
digests. Compression depends on the data. An independent sample of
Run 100 checkpoints 1400–1499 took 18,896,479 bytes for a 26,932,224
byte tar with the same settings. The sample archive was discarded
after a byte comparison.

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

### Check the nuclear isotope inventory

For a spherical Eulerian cloud with an inner wall and prescribed inflow,
select two or more saved steps in increasing order. The first is the
reference for every row. This read-only command needs Python and h5dump.

```sh
python3 -B scripts/cloud_isotopes.py "$RUN" "$FIRST" "$LAST" > drift.csv
```

In each shell let q = Σ AᵢYᵢ − 1 for the 19 nuclear abundances. The
calculation uses both density words when available and exact fractions
of the stored numbers and binary64 shell volumes. `initial_g` is the
initial sum of m q. Its change `defect_g` is the sum of `carried_g`
(initial q times the mass change) and `abundance_g` (final mass times
the change in q). The species columns split the latter by mass number.
`gross_g` sums its shell magnitudes, and `outer_ten_g` sums the signed
values over at most ten outermost shells. `changed_entries` counts
individual abundances that differ from the initial checkpoint.

`implied_inlet_defect` divides the change in the summed defect by
the prescribed mass inflow integrated over the two-word clock.
It estimates how far from unity the inflow normalization would need
to be to explain the entire change. Compare it with the outer shell
value `outer_defect`. Checkpoint endpoints alone cannot measure the
intermediate fluxes. `proton_scale_erg` multiplies the proton term
by −χ_H/m_H for comparison with the gas energy sensitivity. This
scale excludes other species, temperature and excitation changes.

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
before summing. Corrections to the state and step acceptance are
unchanged.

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
