# Molecular core in the graded z = 19 cloud

[Run 106](../graded-start/README.md) used source 471c4992, 101 fixed
spherical shells, coupled H₂ line transfer and binary continuum opacity.
This [history](history.csv) checks all 100 accepted endpoints from step
300 through 399. The central reference hydrogen density Xρ/m_H rose
from 2.19e10 to 3.79e13 cm⁻³ with X = 0.75.

## Central collapse

The left face stayed at rest at radius zero. The central temperature
rose from 847.70 to 1640.00 K. Its excess over the second cell never
exceeded 2.42e-8 K. The maximum central density ratio to the second
cell was 1 + 3.35e-10 or less. This excludes a large isolated central
temperature excursion in the captured states. A flat unresolved core
or a systematic error affecting multiple cells could pass this check.

The molecular fraction of hydrogen nuclei rose from 0.26835 to 0.98994
at step 385 and then declined to 0.98062 by 399. The [central rates](rates.csv)
extend through 404, when the fraction reached 0.97435 at 1691 K.
In the saved source, `_neutral_h2` in `src/kinetics/PrimordialNet.jl`
pairs three-body formation with its collisional reverse by detailed
balance. This signed channel and the total chemical rate both switched
sign between steps 384 and 385 and stayed negative through 404.
At 404 neutral collisions contributed −4550.65 of the net −4553.40
H₂ molecules cm⁻³ s⁻¹. The magnitude of Lyman–Werner destruction
stayed below 8e−16 in those units throughout 380–404.

These are endpoint chemical rates. A negative endpoint rate at the
abundance maximum is compatible with formation earlier in the step.
Closing the abundance change requires stage weights and transport.
An [ideal-gas cross-check](equilibrium.csv) reconstructs the reverse rate
from translational partition functions, atomic spin weights and a direct
sum over the hash-checked RACPPK table used by Run 106. At 385 the gross
forward and reverse rates are 466.102 and 469.843 molecules cm⁻³ s⁻¹.
Across 380–404 the maximum absolute discrepancy in the neutral net rate
divided by the sum of gross rates is 7.43e−9 or less. Compare `net_full`
with `recorded`. The legacy script names the alternative 258-level
Dunham calculation `net_eos`. Using it at 404 changes the predicted net
rate from −4551 to −3617. Near equilibrium even small changes in the
partition function matter. This tests implementation consistency using
the same binding energy, levels and abundances. It cannot establish the
accuracy of those inputs or the three-body rate coefficient.

The local free-fall reference time is √(3π/(32Gρ)) at the endpoint,
using central gas density only. The logarithmic central density increase
per reference time ranges from 1.114 to 1.741. This is a local rate,
not a prediction of time remaining to a singularity. At 399 the accepted
step was 1.11e7 s and the reference time was 2.28e8 s. Pauses for
diagnostics affect wall timing only. No wall times enter these metrics.

## Line energy

The largest positive shell share ranged from 11.13% to 14.56% and
occurred in shells 54–58. Shares use only positive shell powers. The
signed sum uses every shell and differs from the outer line luminosity
by at most 5.12e-8 relative to the larger magnitude. The integrated
continuum return reached 4.42e-6 or less of net gas loss.

In the archived run source, ResidualAssembly.jl disables analytic H₂
emission when line stages are present. ZoneResponse.jl retains HD in
the molecular IR term. H2Material.jl subtracts continuum absorption
once from the line rate, and the energy residual adds this net loss
times volume. The saved h2_line_net already includes that subtraction.
The returned column is a separate diagnostic and must not be subtracted
again. Power columns are in erg/s. This endpoint check does not measure
stage-lag errors, resolve individual line shapes or establish accuracy
when continuum absorption dominates.

## Solver work

The [work table](work.csv) gives means per accepted step for three windows
without retries. Both stages together account for all recorded Newton and
GMRES work. The ratio of summed GMRES to summed Newton counts rises from
3.97 to 5.19 to 11.18. In the last window the midpoint and endpoint
average 118 and 123 GMRES iterations respectively. Both warrant inspection.
The stage solve counts include the gas and line coupling iterations.
Wall seconds per step peak in the middle window at 44.27 and fall to
33.57 in the last one as the number of transfers and Newton iterations
falls. These counters cannot assign wall time to individual kernels.
Wall times are machine-specific and the sample excludes scheduling
pauses. The 101-shell run differs from the older 300-shell run.

## Reproduction

Use a managed copy of the run with checkpoints and exported frames
through step 410 (the work script reads through 409 and checks the next step number). The script checks the frame geometry, gas fields and
velocity against the checkpoint after Float32 rounding. It integrates
using full-precision checkpoint radii and verifies each timestep with
the compensated clock. Stored radiation profiles still have Float32
precision. Supply a new output file.

```sh
python3 test/test_molecular_core.py
python3 scripts/audit_molecular_core.py "$RUN106" 300 399 "$OUT/history.csv"
python3 scripts/cloud_chemistry.py "$RUN106" 380 404 > "$OUT/rates.csv"
python3 scripts/cloud_dissociation.py "$TABLES" docs/verification/continuum/gain/coupled/long/chemistry/dissociation/dunham.csv "$OUT/rates.csv" > "$OUT/equilibrium.csv"
python3 docs/verification/molecular-core/work.py "$RUN106" > "$OUT/work.csv"
bin/titan test h2
```

## Convection response setup

### Nonfinite derivatives in the convection cache

The fixed and evolving composition paths cache derivatives of the
local response Jacobian along unit input directions. Previously both
could replace a nonfinite component with zero. A unit derivative
can overflow while a product along the requested direction is
representable. Keep the original column, and if its contraction
is nonfinite, repeat automatic differentiation directly along
the active input directions. The retry uses no magnitude cutoff.
If it still fails, the nonfinite result remains visible to the
caller. Zero seed components skip the affected columns.

For f(x) = (10¹⁶⁰ x)² at zero the unit second derivative exceeds
Float64 range. A direction of 10⁻¹⁰⁰ gives 2e220. The regression
checks this scaled result with a cold and a warm cache and verifies
that a unit direction still reports failure. A second check invalidates
the populated composition Hessians in a 16-zone ABN02 residual.
The five directional products agree with the unperturbed cache in
the initial and hot states. These forced failures test the recovery
path. They do not demonstrate a failure in an archived calculation.

```sh
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia -O1 --project=. --startup-file=no --compiled-modules=existing test/test_lresp_exact_second_order.jl
```

### Allocation benchmark

A 36 s macOS sample of Run 106 showed runtime construction of the
response cache type in `_lresp_setup`. Many native frames lacked symbols.
The profile motivated an isolated benchmark and cannot measure an
end-to-end improvement. Moving the cache allocation into each branch
keeps the same eight-group cutoff, concrete cache types, fresh storage
and thermodynamic equations.

Run [setup.jl](setup.jl) from this checkout, pointing Julia at each
project in turn. The baseline was ddbf2031 with the same local manifest
and Julia 1.12.6, one thread. The median of five warmed batches of
100,000 calls includes storing the result in an escaping reference.
The nine-group test exercises the large cache path with synthetic edges.

| Groups | Before (ns/call) | After (ns/call) | Before (bytes/call) | After (bytes/call) |
|---|---:|---:|---:|---:|
| 6 | 5893 | 137 | 2448 | 1648 |
| 9 | 16118 | 9721 | 45216 | 44416 |

The new code passed 122 second-order response checks and eight residual
checks, including identical Float64 values and matching cold and warm
partials. Neither running cloud used the change. Full-step timings need
a matched replay.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for project in "$BASE" "$CANDIDATE"; do
    julia --startup-file=no --project="$project" --compiled-modules=existing docs/verification/molecular-core/setup.jl
done
julia --startup-file=no --project=. --compiled-modules=existing test/test_lresp_exact_second_order.jl
```
