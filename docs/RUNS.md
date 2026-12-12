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

## Choose a physical problem

| Recipe | Initial grid | Outer gas boundary | Default error tolerance |
|---|---|---|---|
| abn02 | exponential grading, Lagrangian | constant pressure | 0.01 |
| eulerian | logarithmic from 0.03 solar radii, fixed | inflow | 0.02 |

Both start with the digitized ABN02 halo, 100 zones, six radiation groups,
coupled primordial kinetics, nuclear reactions, neutrinos and convection.
The recipe overrides the defaults in configs/popiii_default.toml. Read the
resolved config.toml and boundary.toml in each run. Both recipes use three-body
chemistry and analytic H₂ cooling coupled to the IR group. Radial Lyman–Werner
shielding is separate. Level-resolved line transfer is unavailable in these
equations. New ABN02 inputs requesting it fail at setup. Historical zero-level
checkpoints retain their original flag and equations with a warning. Check
`h2_ali_requested`, `h2_ali_coupled` and `h2_cooling` in status.toml. Run `bin/titan test h2` without external
tables. For an independent check with the v1 solver and data, see the
[H₂ comparison and grid study](verification/h2/README.md).

Use --nz, --inner-rsun (log grid only), --mesh or --rtol on a new run.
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

- At the last frame, refresh follows new frames every 30 seconds. Scrubbing
  backward holds a frame for inspection. A version change during reads
  triggers a warning and preserves the last complete view for retry.
- Pin a profile and scrub to compare times. Across runs the default requires
  the same step. For different timesteps choose nearest time. Nearest matches
  report the signed offset, take the first frame on ties and do no
  interpolation. A large offset or repeated central density can put the
  selected frame in a different physical phase.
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

For offline recomputation from durable checkpoints, use a **new** directory.

```sh
julia --project=. scripts/export_checkpoints.jl runs/cloud runs/recomputed
bin/titan explore runs/cloud runs/recomputed
```

The exporter checks the latest checkpoint and recorded configuration and
boundary. It skips unpublished steps and reports individual loading failures.
Only the latest checkpoint has an authoritative digest. Recomputed profiles
use the current checkout. Keep them separate from the original run.
The explicit `--legacy-abn02` option assumes the old graded-grid boundary
for historical production directories lacking boundary metadata.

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
Funnel and the local viewer. Existing routes on port 10000 are left
untouched and cause the command to stop. The default viewer stays local.
See [Tailscale Funnel](https://tailscale.com/docs/features/tailscale-funnel)
for supported ports and account prerequisites.

## Continuation and recovery

Each run owns an exclusive .writer file. A directory must be new for run,
branch or replay. Status reports the local supervisor PID, last accepted
step, age, latest checkpoint, solver statistics and the last sampled
observables. During compilation status can be starting. A stale heartbeat
can mean a long step. If the supervisor dies, verify the Julia child has
also exited and preserve the stale lock under a different name before
resuming. Avoid sharing writable runs across hosts.

- **Resume** checks environment and input fingerprints, the saved
  configuration, boundary and checkpoint hashes. It restores the complete
  controller, rebuilds the workspace and trims logs newer than the last
  durable step. It never seeds nuclei, resets velocities or boosts dt.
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
| latest.toml, ck/ | Authoritative checkpoint pointer and HDF5 files |
| status.toml, summary.md, events.jsonl | Atomic status, final summary, launch history |
| solver.csv | Accepted dt, next-step limiter, Newton iterations on accepted stages, all GMRES iterations including retries, rejection counts |
| conservation.csv | Changes in total energy, work, sources and imbalance in erg, relative imbalance normalized by the energy scale |
| diagnostics.csv, export/ | Frame scalars, Explorer index, profiles and timings |
| milestones/ | First sampled states meeting named criteria in the lineage |

Energy accounting uses the existing EnergyLedger stage quadrature. Check
inflow and moving-boundary terms before drawing conservation conclusions.
The controller label covers both error-based and Newton-cost growth limits.
TR-BDF2 targets a normalized curvature of 1 and accepts up to 1.2. The
existing margin limits retries near the target. This is a weighted indicator,
so check sensitivity at equal physical times. The minimum dt is a stop
condition if the error remains too large (`error_floor`) or a hard bound
requires a smaller dt (`infeasible_dt`). If adding dt cannot advance the
Float64 clock, the step fails with `time_resolution`. Inspect `failure_mode`
and `attempt_error` in status.toml. The last accepted checkpoint stays intact.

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
