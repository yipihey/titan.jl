# Does the arithmetic preserve active deuterium burning?

The [change that reduced cold envelope drift](../../../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495/isotopes/README.md)
also retains active burning on this fixture. Its large improvement
in the cold gas energy budget does not repeat here. The strongest
temperature sensitivity is to the timestep near the centre.

![Temperature in shell 2, endpoint temperature differences and deuterium heat by shell](thermal.svg)

The upper three panels use revised arithmetic. The bottom panel
shows the shorter control runs below. Lines join accepted endpoints
and the two bar charts use identical shell indices.
[Temperature history](history.csv) · [Radial data](radial.csv) ·
[Matched times](times.csv) · [Final profiles](profiles.csv)

## Experiment and limitations

Start each trajectory from the unmodified [historical fixture](../../../README.md)
at step 2637. Its centre is at 1.1171 million K. Its innermost face
is at −0.704 cm, and the legacy transfer flag has no H₂ line levels.
Titan reports that line transfer does not run. These tests are
isolated numerical comparisons outside the flagship lineage.

Both methods use the same solver revision, compatible gravity work,
[bounded joint isotope transport and underflow guard](../README.md).
The revised variant factors isotope storage, advection, the BDF
history and the incoming energy calculation. It also changes the
constant reference for gas internal energy and restores the original
reference in the timestep estimator. Mixing and burning remain active.
The test process installs the factored arithmetic and energy convention. Their settings are absent from the HDF5 configuration.
Do not use these diagnostic files for a managed continuation.

Each grid covers 63,737.661441429984 s. Eight targets take 15 steps,
with a first interval twice as long as each subsequent interval.
The 16 and 32 target grids take equal steps. None of these six
trajectories retries a step. The [restart checks](restart.csv)
reinstall the corresponding arithmetic in a new process, read each
penultimate checkpoint and use a fresh workspace. All six reproduce
the full intermediate and final states, error estimates and iteration
counts and reload the final state exactly.

## Integrated and local balances

[Budgets](budgets.csv) · [Individual isotopes](isotopes.csv) ·
[Face and abundance checks](summary.csv) · [Stage residuals](local.csv)

The D inventory change less inflow and signed net nuclear production
is the signed gap. Net destruction is also counted from d + p heat
and pp production after neutrino losses. These checks share the
nuclear rates. They test integration and bookkeeping. Each local
residual includes advection, turbulent mixing and nuclear reactions.
The local column sums absolute residuals over both stages of each
step and all 100 shells, with the TR-BDF2 integration weights.
Both D columns divide by net moles destroyed. The last column sums
absolute total energy imbalances in the original energy convention.

| Steps | Arithmetic | GMRES | Signed D gap | Local D sum | Energy (erg) |
|---:|---|---:|---:|---:|---:|
| 15 | Control | 566 | −1.12e−7 | 2.06e−7 | 1.139e38 |
| 15 | Revised | 589 | −9.54e−9 | 1.14e−7 | 1.139e38 |
| 16 | Control | 575 | −1.10e−7 | 2.24e−7 | 1.417e38 |
| 16 | Revised | 598 | −8.43e−9 | 1.24e−7 | 1.272e38 |
| 32 | Control | 1046 | −1.24e−7 | 6.18e−7 | 2.474e38 |
| 32 | Revised | 999 | +9.51e−8 | 3.22e−7 | 2.432e38 |

The smaller local sums persist across all three partitions. The
signed gap changes sign on the finest revised grid. The gross ³He
residuals increase on all three grids. Neither the signed D gap nor the
energy discrepancy is converged. No reconstructed isotope leaves
the interval between its neighboring values at the sampled stages.
The estimator with restored reference matches the ordinary estimator
on every accepted state.

With 32 steps the revised method destroys 2.71419 × 10²⁴ mol of D
net, with 2.77471 × 10²² mol entering at the outer boundary. Integrated
d + p heat is 1.43863 × 10⁴³ erg. Shell 29 supplies 78.69% and shell 2
supplies 0.00088%. Changing arithmetic on this grid moves the final
temperature by at most 1.12 × 10⁻⁷ K. Refining the revised calculation
from 16 to 32 steps changes integrated d + p heat by 0.0063%, yet
changes the final temperature of shell 2 by 89,295 K.

The warm 32-step trials took 133.9 and 125.5 seconds of solver time
respectively with one Julia thread and one BLAS thread per process.
Peak process memory including compilation was 3.00 and 3.82 GB RSS.
The budget table includes compilation in the first partition of each
method. Linear work is nearly identical
in aggregate and does not establish a general speedup.

## Why did the time estimator accept the first step?

The [recorded controller terms](temperature.csv) use the same
stage temperatures as the solver. The controller estimates curvature
in log temperature, normalized by a relative tolerance of 0.02.
It multiplies that term by a mass-dependent weight in selected
subsonic central shells. The minimum weight of 0.05 applies in shell 2.
The step accepts at an overall estimate of 1.2 or less if the other
solver checks also pass.

| First step (s) | Shell 2 before weighting | Shell 2 after weighting | Maximum over all terms |
|---:|---:|---:|---:|
| 7967.21 | 3.519 | 0.176 | 0.535 |
| 3983.60 | 3.229 | 0.161 | 0.297 |
| 1991.80 | 2.630 | 0.132 | 0.135 |

On all six trajectories, the first step is the only one with
unweighted temperature curvature above 1.2. A change to that step
could alter every later estimate. Simply reweighting saved steps
cannot predict an adaptive trajectory.

### Isolated controller test

Advance just the first 1991.801920 s of the **control** with the
original weight and with unit weight on temperature only. Density,
velocity, chemical and radiation weights stay fixed. Retain all
original acceptance limits. The original single step reproduces
both saved states of the 32-step grid. See [accepted steps](startup.csv) for the elapsed times, retries,
linear work and intermediate temperatures.

With one scheduled target and unit temperature weight, Titan
rejected the original proposal three times and first accepted
383.17 s. It reached the target in five steps with 199 GMRES
iterations. At eight targets, both controllers use identical
timesteps. Comparing the HDF5 state groups for every intermediate
and final state gives exact agreement. The controller metadata
can still differ. No changes were made to the running solver.

The [refinement comparison](refinement.csv) also includes 16, 32
and 64 target runs with the original weights. Here n denotes the
number of subdivisions of the **full** interval, so n/32 targets
are used. Scheduled targets cap the adaptive proposals and can
force extra short advances. The comparison uses only clocks shared
exactly with the 64-target run. Its endpoint serves as a numerical
reference. The peak difference samples each schedule's own
targets, excluding any intermediate advances made to get there.

| Targets | Temperature weight | Steps | Shell 2 endpoint (K) | Difference from 64 targets (K) |
|---:|---|---:|---:|---:|
| 1 | Original | 1 | 3,530,545 | +215,119 |
| 1 | Full | 5 | 3,824,484 | +509,058 |
| 4 | Original | 4 | 3,789,084 | +473,659 |
| 4 | Full | 15 | 3,872,968 | +557,542 |
| 8 | Either | 8 | 3,910,390 | +594,964 |
| 16 | Original | 16 | 3,873,263 | +557,838 |
| 32 | Original | 32 | 3,427,455 | +112,030 |
| 64 | Original | 64 | 3,315,426 | 0 |

**Keep the controller unchanged pending further investigation.**
Full temperature weight makes the coarse result closer to the
eight-step value and farther from the 64-step value. The last two
schedules differ by as much as 335,284 K at common targets.
No monotone convergence is established. Even the largest normalized
error recorded over the 64 steps is below 0.009. Small local
curvature can coexist with a large change of trajectory.

In contrast, the endpoint temperature of shell 29 ranges over
only 0.037 K. The next diagnostic should separate pressure work,
radiation exchange, turbulent transport and advection in the inner
shells at the onset of the divergence. This historical calculation
does not establish the behaviour of a regular grid starting at zero.

## Reproduce the comparison

Run these commands in Bash at the verification root with Julia 1.12.6,
Python 3.12, h5dump and h5diff. The [archives](states.tar.xz) and
[stage measurements](checks.tar.xz) contain both intermediate and
accepted states, the solver Manifest, work records and raw measurements.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/late/deuterium/transport/solver/arithmetic
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/states.tar.xz" -C "$w"
tar -xJf "$d/checks.tar.xz" -C "$w"
python3 -B test/check_burning_arithmetic.py "$w" "$w/analysis"
python3 -B test/plot_burning_arithmetic.py "$w/analysis" > "$w/analysis/thermal.svg"
for x in "$w/analysis/"*; do cmp "$x" "$d/${x##*/}"; done
```

To regenerate the trials, set N to a clean solver checkout at
`0db9254212b418d7c7093a24365c0016fb078801` with its matching
environment instantiated. Continue in the same shell. Use a separate
Julia process for each invocation to keep the arithmetic changes local.
Performance counters depend on compilation and machine load.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
cmp "$N/Manifest.toml" "$w/Manifest.toml"
for file in cloud deuterium; do
    cmp "$N/test/fixtures/abn02/$file.h5" "test/fixtures/abn02/$file.h5"
done
jl=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
r="$w/new"
mkdir -p "$r/local"
for m in joint joint_restored; do
    "${jl[@]}" test/trial_burning_inventory.jl "$m" deuterium "$r/$m" 8 16 32
    "${jl[@]}" test/check_isotope_option.jl --last "$r" "$r/$m-restart" "$m"
    cp "$r/$m-restart/work.csv" "$r/$m-restart.csv"
    "${jl[@]}" -O1 test/burning_deuterium_rows.jl --typed "$r/$m" "$r/local"
    for x in "$r/$m/"*/*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
    for x in "$r/$m/"{steps,energy}.csv; do cmp "$x" "$w/${x#"$r/"}"; done
done
"${jl[@]}" -O1 test/check_burning_inventory.jl --species deuterium "$r" joint joint_restored
"${jl[@]}" -O1 test/burning_face_sums.jl "$r" "$r/faces.csv" joint joint_restored
for m in first temperature finer_start finest_start; do
    case "$m" in
        finer_start) grids=(512 1024) ;;
        finest_start) grids=(2048) ;;
        *) grids=(32 128 256) ;;
    esac
    "${jl[@]}" test/trial_burning_inventory.jl "$m" deuterium "$r/$m" "${grids[@]}"
    for x in "$r/$m/"*/*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
    for x in "$r/$m/"{steps,energy}.csv; do cmp "$x" "$w/${x#"$r/"}"; done
done
for x in "$r/"{joint,joint_restored,faces}.csv "$r/"*-{faces,species,thermal}.csv "$r/local/"*.csv; do
    cmp "$x" "$w/${x#"$r/"}"
done
python3 -B test/check_burning_arithmetic.py "$r" "$r/analysis"
```
