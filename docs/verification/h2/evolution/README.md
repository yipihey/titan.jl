# Implicit H₂ transfer during ABN02 evolution

This is an integration and restart experiment on a coarse 12-shell initial
cloud. It does not establish a converged collapse history. Full runs still
need validation of the opaque phase, physical and numerical time scales,
and cumulative conservation through chemical and dynamical transitions.

## Coupling

The trial starts with the same digitized cloud and outer inflow as the
Eulerian recipe, with the [gravity correction](../../gravity/README.md).
Use the [pinned line data](../tables.toml). Each checkpoint stores the
SHA-256 of that manifest, the resolved tolerance and the full 63 × nz
endpoint population matrix. The checkpoints use the same gas, network,
radiation and timestep-controller state as the rest of Titan. A zero-level
historical state cannot be converted into a coupled continuation.

Start with a transfer sweep at the stage guess. Evaluate the
[local response](../material/README.md) inside Newton. A new sweep at the
converged trial uses the exact θ-weighted gas and velocity from the
residual, including the IR Planck opacity for the continuum. The ray
origin and its velocity are zero by central symmetry. Solve each distinct
transport problem from a Boltzmann guess, using 1e−12 for the
absolute population and ortho fraction changes. This keeps the solution
independent of any scratch data left behind by a rejected step.

Write h[k] for the power removed from shell k by the held radiation
coefficients and f[k] for the outer minus inner H₂ luminosity of that
shell in the new sweep. Positive rates cool the gas. Require both

```text
relative = Σ |h − f| / Σ |f|
thermal  = max_k Δt_stage |h[k] − f[k]| / (dm[k] cs[k]²)
```

to be at most `solver.h2_coupling_tol`. The former measures the change
in redistributed and escaping energy without cancellation between shells.
For zero total absolute luminosity divergence it requires exactly zero
loss. The latter compares the change with a local hydrodynamic energy
scale. It is not a temperature error estimate. The default 1e−6 matches
the production Newton tolerance in magnitude. The radiation iteration
budget shares the Newton iteration limit. Exhaustion follows the step
rejection path. Failure of the inner population solve raises an error
and restores the old state. No analytic H₂ exchange runs in parallel.

The midpoint of the first TR stage has weight 1/√2. The BDF endpoint
has weight 1 − 1/√2. Backward Euler uses its endpoint alone. For each
accepted step, `h2_stages.csv` lists the held and escaping powers in
erg/s, the two defects and number of Newton solves per stage. The
time-weighted escaping energy is included once in outward flux work.
The last two columns in `conservation.csv` compare that energy to the
time-weighted gas loss in erg. Endpoint frames obtain the field and
require exact agreement with stored populations. The displayed H₂
luminosity is instantaneous, so multiplying it by the full step duration
would give a different quadrature.

This experiment used one continuum mean for all lines. The subsequent
[group-specific solver](../../continuum/gain/coupled/README.md) assigns
each line to its own band. Both treatments use CMB illumination
without a stellar line source. The collision tables have finite temperature
ranges and omit electron-impact rates. The cold transfer solve is deliberately
expensive. Validate warm starts separately before using the checkpoint
populations to accelerate convergence.

## Reproduction

Use Julia 1.12.6, the [verification manifest](../../abn02-manifest.toml)
and a fresh directory per run. Set Julia, image, precompile, OpenBLAS
and Accelerate threads to one as in the [run guide](../../../RUNS.md).
The verification launcher passed `--compiled-modules=existing -O0 -t1`
to Julia. The first pair used the prototype runner at `9cd779f`.
The equivalent managed commands below use the same physics and add
archived source, a writer lock and input checks. The stricter run used
the managed command at `f72da55`.

```sh
D=runs/h2-evolution
T=../popiii_lit
bin/titan run eulerian --nz 12 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 4 --out "$D/full"
bin/titan run eulerian --nz 12 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 2 --out "$D/split"
bin/titan resume "$D/split" --h2-tables "$T" --every 1 --snap 1 --steps 2
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/check_h2_evolution.jl "$T" "$D/full" "$D/split"
bin/titan run eulerian --nz 12 --compatible-gravity-work --h2-tables "$T" --h2-tol 1e-12 --every 1 --snap 1 --steps 4 --out "$D/strict"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/export_checkpoints.jl "$D/strict" "$D/rebuilt" --h2-tables "$T"
for f in frames.f32 frames.json track.csv; do cmp "$D/strict/export/$f" "$D/rebuilt/$f"; done
bin/titan explore "$D/strict"
```

For Chrome with Node and Playwright, use the printed viewer URL in a
second shell with `node test/coupled_explorer.cjs "$URL" "$D/strict"`.
The test expects the chosen run to contain at least two frames.

## Four accepted steps on 12 December 2026

The [standard](standard/config.toml) and [strict](strict/config.toml)
settings differ only in the outer transfer tolerance. Both have the
same [boundary](boundary.toml). All steps used TR-BDF2 and none were
rejected. The controller advanced 2.0, 3.0, 4.5 and 6.75 million seconds.
The initial central density was 1.85161e−18 g/cm³ and the temperature
was 252.918152 K. Each run covered just 1.625e7 seconds.

| Quantity | [Standard](standard/h2_stages.csv) | [Strict](strict/h2_stages.csv) |
|---|---:|---:|
| Total stage solves | 8 | 13 |
| Largest accepted relative power defect | 1.0604e−11 | 6.1698e−13 |
| Largest local thermal defect | 9.675e−15 | 4.424e−15 |
| Last central temperature (K) | 252.91869148333151 | 252.91869148337554 |
| Integrated escaping energy (erg) | 4.343175559670572e40 | 4.343175559671492e40 |
| Signed total energy imbalance (erg) | −4.78861e37 | −2.66151e37 |
| Warm step wall time (s), steps 2–4 | 2.10–2.25 | 2.61–3.08 |
| Process peak RSS including compilation (GB) | 5.87 | 6.12 |

The [standard](standard/conservation.csv) and [strict](strict/conservation.csv)
ledgers both show a largest single-step imbalance of 0.481% or less
relative to that step's escaping H₂ energy. The difference of integrated
escaping energies is only 2.12e−13 relative, whereas the change in the
two summed energy discrepancies is about 2.13e37 erg. The latter is
comparable to the variation of the [single-stage ledger](../material/README.md).
Differences of large stored totals limit the precision of this comparison.
The largest endpoint change in the saved log₁₀ energy density profile of
group 3 is 1.34e−5 at Float32 precision. Check the radiation field and
local energy differences independently before inferring physical accuracy
from the close central temperatures.

On arm64 macOS the first timed step included compilation (87.3 and
83.8 seconds). The last step allocated a cumulative 17.1 and 31.8 MB
respectively. These are unoptimized development measurements. Compilation
memory dominates the storage of the one-dimensional state. Each standard
checkpoint occupies 21,371 bytes, including controller and level populations.

A fresh single-thread process resumed the second standard calculation
after step two. All five decoded checkpoint states matched exactly,
including the populations, gas, radiation, network and controller.
All 78 checks in `test/check_h2_evolution.jl` passed. Six output files
matched byte for byte, including the two energy histories, diagnostics
and three explorer files. See the [standard hashes](standard/SHA256SUMS)
and the [strict hashes](strict/SHA256SUMS). Runtime columns and HDF5
container metadata are excluded from the byte comparison.

The stricter calculation exported five out of five checkpoints to a new
directory. Its profile file, frame index and time series matched the live
output byte for byte. In Chrome with touch emulation at 375 × 812 through
the public Funnel, 300 H₂ profile values and four step budgets matched
the managed files. The test initially expected a JSON null for an absent
step-zero budget. The viewer uses NaN internally for unavailable values,
so the final test checks NaN explicitly. All 45 visible canvases stayed
fixed during the cursor test at four viewport widths. The standalone
line checks and analytic export checks also passed after switching viewers.

The solver and production suites on the coupled solver revision passed
12,309 and 184 checks respectively. They cover the baseline equations.
The workflow suite passed 26 checks. The H₂ suite passed 201, smoke 111
and explorer server 8. The restart and transfer measurements above test
the new path independently of those baseline suites.

## Identical field reuse

Revision `ce0a13b` retains one converged field for fixed tables and
solver controls within a process. Reuse requires exact equality of radii,
velocities, densities, temperatures, the five collider profiles, continuum
extinction and CMB temperature. The key owns its arrays. A failed sweep
invalidates the entry. Repeated measurements at an accepted endpoint
still check the saved level populations. No field is checkpointed.

On the four-step standard problem above this avoided 9 of 22 calls,
including all five frame requests. The first solve initializes the cloud,
then three new fields are needed per step. The solver.csv counters cover
the step including retries. Process totals in status.toml also include
initialization and frames. Restart with empty scratch can cost another
sweep. The four-step result matched the earlier uncached reference in
all five states, the three science CSV files and all three export files
(`test/check_h2_evolution.jl`, 78 checks). Run the following additional
test to exercise one-ulp key changes, invalidation and replay integrity.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_h2_reuse.jl ../popiii_lit
```
