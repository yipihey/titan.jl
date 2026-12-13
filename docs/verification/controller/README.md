# Timestep, memory and restart checks

These measurements use Julia 1.12.6 and the [pinned environment](../abn02-manifest.toml).
Run from the checkout under test, with one Julia thread per process. Use the
same probe path for both revisions.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_IMAGE_THREADS=1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. docs/verification/controller/profile.jl cloud
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/profile_cost.jl cloud --stacks
```

## The cloud replay

The [five-step comparison](cloud.csv) begins at the same checksummed
100-zone Eulerian ABN02 cloud. Each process reads the original configuration,
including the historical inactive ALI flag. The sizes in bytes are Julia's
summary of the state and Newton workspace, which excludes other caches,
compiler code and process overhead.

| Quantity | 3e64f65 | 2b1bcce |
|---|---:|---:|
| State | 35,176 | 35,176 |
| Workspace before first use | 23,851,167 | 18,930,383 |
| Workspace after five steps | 23,851,295 | 20,758,239 |
| Allocation during step 5 | 143,762,992 | 143,762,992 |

The 25-lane preconditioner no longer reserves three unused 43-lane buffers
in this case. If both Jacobian widths are used, the solver retains both.
The 13% saving applies to this workspace alone. Temporary allocations on
the four warmed steps are unchanged. The first step includes compilation
and the peak process RSS is above 6 GB for both diagnostic processes.
These figures do not establish production throughput. Measure optimized
wall time separately and report simulated seconds per wall second by phase.

The compared step summaries agree exactly on time, dt, solver mode, Newton
iteration count, normalized error, central density and temperature. The
five steps reach 26,375,000 s. Exact state and restart equivalence are
separately tested by the workflow and production tests.

## Error policy

Previously, the integrator could accept arbitrary curvature within 1% of
the minimum timestep. The managed driver then refused the accepted step.
Now all callers get the same failure result. The controller still aims
for 1 and accepts up to 1.2. The margin is inherited numerical policy.
The cloud replay never exercises it. Its adequacy for stellar evolution
requires independent convergence studies of physical observables.

The first production run passed D1 through D3, including 50-step restart,
and failed D4. That test set minimum and maximum dt equal to force a
prescribed grid. Its initial normalized errors on the four tested grids
ranged from 3.31 to 12.46, so the corrected adaptive driver refused all
four. D4 now checks this decision on each grid, then uses the shared
two-stage harness for the prescribed-step order experiment.

An earlier isolated D4 rerun passed all 11 checks. The measured orders were
2.0672 and 2.0973 at the original fixed endpoint of 0.4 s. The order gate
remains 1.8 to 2.2. This checks the smooth radiative relaxation problem.
It does not calibrate stellar timesteps or the empirical mass weighting,
thermal and convection limits, or backward Euler fallback.

### Closed radiation boundaries

After the reflecting-wall corrections, the integration checkout
`caab8fe7` passed 351 production assertions but failed the two D4 order
assertions. At 0.4 s, errors against the 16-times finer calculation
were 1.694e−14, 1.672e−14 and 1.562e−14. The fixture has an absorption
time τ = 1/(cρκ) = 0.0083391 s. A uniform closed box obeys
dE/dt = (aT⁴ − E)/τ, with E + ρ cᵥ T constant. Its equilibrium defect
decays at least as fast as exp(−t/τ) because increasing radiation
energy lowers the gas temperature. By 0.4 s that exponential is
below 2e−21. The late errors no longer resolve the transient.

D4 retains all four original grids through 0.4 s and checks uniformity,
energy conservation and the final equilibrium. It measures convergence
at one absorption time with the same step counts, noise floor and
order bounds. It now compares with both the 16-times finer solution
and an independent fourth-order integration of the scalar equation.
The 512- and 1024-step scalar calculations agree within 1e−12.
The reference at τ is T = 19463.689858 K, E = 739.3238583 erg/cm³.
The isolated D4 suite passed 63 checks. No evolution controls changed.

## Frozen first stage

The cost script now restores the matching grid, boundary and solver
configuration. It profiles the first implicit stage at the proposed dt
without a predictor or timestep retries. These are minimum warmed timings
in the diagnostic build on the cloud input. They cannot be summed to
predict step duration, since Newton and Krylov iteration counts vary.

| Operation | ms per call | Bytes allocated |
|---|---:|---:|
| Residual | 25.24 | 1,322,256 |
| Jacobian product | 356.42 | 2,281,056 |
| Precompute | 0.006 | 55,648 |
| Band assembly | 613.86 | 12,464,656 |
| Factorization | 41.30 | 0 |
| Band solve | 1.85 | 0 |

Among 8,904 samples inside the directional residual, 7,097 included
the convection block and 6,330 included lresp_dJ within that block.
These counts overlap. Profile the exact directional response in an
optimized build before changing it. The band preconditioner already
uses a cheaper approximation. An approximation there does not establish
the accuracy of the Jacobian product used by GMRES.

## Optimized profile at step 165

The 100-cell z = 19 trial at a120310 uses 63 H₂ levels, 231 lines and
the original continuum treatment. To repeat [the measurement](step165/timing.txt)
with Julia 1.12.6, make a new directory with [this saved
manifest](step165/latest.toml), the run's boundary.toml and config.toml,
and ck/ck_000000165.h5 from that run. Do not change the live manifest.
Use the new script with the original solver checkout as the Julia project.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia --compiled-modules=existing \
    -O2 -t1 --startup-file=no --project="$ORIGINAL" scripts/profile_cost.jl \
    "$FROZEN" --h2-tables="$TABLES" --stacks
```

The saved endpoint populations reproduced exactly. An uncached transfer
took 1.616 s. A GMRES product took 68.2 ms and allocated 2.04 MB. On
the single seeded direction, the GMRES and full response products
were identical. This checks neither the accuracy of the derivatives nor
their finiteness for other directions. Of 1,928 samples in the GMRES
directional residual, 1,412 involved the convection thermodynamics
response and 1,138 included lresp_dJ. The counts overlap. At this cost
24 products take about as long as one transfer. Both the number and
the cost of Krylov iterations matter.

The Newton workspace occupied 20.76 MB and line coupling 1.99 MB.
The process peak was 6.28 GB including compilation before stack sampling.
The workspace sizes alone do not explain that peak. Cumulative allocation
figures in the timing log are per call and must not be added to RSS.

## Later collapse with spectral radiation

The [step 272 profile](step272/) repeats the operator checks for
the 100-zone donor cloud near 2,000 K. It includes warm costs for
17 consecutive steps and identifies the nuclear composition path
in the convection response. Different states, solver versions and
continuum treatments prevent a direct speed comparison with step 165.
