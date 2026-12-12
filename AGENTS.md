# Working on Titan v2

Use the checkout that contains Project.toml and src/Titan.jl. The historical
main tree can have a different layout. Check git status, git worktree list,
the active project and any running calculation before editing. Use a separate
worktree for solver development. A process can keep running code that differs
from files on disk. Never infer its exact revision from current HEAD alone.

## First checks

- Run `bin/titan list-problems` and `bin/titan test smoke`. See
  [the run guide](docs/RUNS.md) for installation, cold compilation and test tiers.
- Run `bin/titan run eulerian --out runs/check --nz 12 --steps 2` for an
  end-to-end check. Pick a fresh output path. Read `bin/titan status runs/check`.
- To investigate a failure, preserve the run and read status, solver.csv,
  conservation.csv and latest.toml. Replay a nearby fixture or branch from
  the last intact checkpoint. Record the exact command and result.
- Use a separate Julia process per simulation. Set JULIA_NUM_THREADS explicitly
  and budget for compilation and BLAS. Keep run directories and writer locks
  separate. Check both the supervisor and Julia PIDs before recovering a lock.

## Code map and invariants

- src/Composition.jl owns the nuclide layout and primordial abundances.
  src/experiments/ABN02.jl owns the two initial grids and boundaries.
- src/hydro/Residuals.jl includes ZoneResponse and ResidualAssembly.
  src/solver/NewtonKrylov.jl includes GMRES, BandAssembly, NewtonScaling,
  ActiveSet and JacobianChecks. Trbdf2 includes StageHistory, ErrorControl and
  TimestepLimits. Keep residual and AD paths consistent.
- src/diagnostics/StellarDiagnostics.jl defines stellar surfaces.
  ExplorerFrame, the run CSV, and milestone labels must agree on definitions.
  Record units and distinguish unobserved quantities from zero.
- Keep physics in typed configuration. No ENV physics switches. Keep caches
  transient. Check exact continuation with a fresh workspace and thread count
  held fixed. Never patch accepted state inside resume.
- Separate mechanical refactors from numerical changes. Preserve the exact
  comparison case before changing a numerical policy. Run workflow, solver
  and production gates for solver edits. Report failed or unrun gates. Review
  any relaxed tolerance against errors from a fixed input and independent
  tests. No retuning a gate based only on a failing measurement.
- See docs/V2_PRODUCTION_PLAN.md for prior tradeoffs. In particular, the
  Dec 7 active-set metal and Hessian shortcuts were removed. Recheck the
  exact model before proposing similar speedups. New network links need
  external rate checks in addition to internal detailed balance.

## Late accretion checks

Read [the step 6400 report](docs/verification/late/README.md) before
changing species weights, high-temperature reactions or Eulerian gravity.
The standard production tests can pass while the massive fixture has a
large energy imbalance over an accretion interval. Compare signed energy
terms over equal physical times and inspect the gravity gap. Keep the
unmodified fixture and record rejected stage results. The experimental
solver heavily downweights nearly saturated species. Check the underlying
equations before treating a small weighted residual as chemical agreement.
