# Can the solver account for nonlocal IR flux in fewer iterations?

**Yes in this interval.** Adding infrared flux to the Lyman–Werner
preconditioner cuts linear iterations by 30–36% on all three schedules.
The largest change in mean IR flux is 6.56 × 10⁻⁶ erg cm⁻² s⁻¹.
The energy balance is more sensitive. Keep this as an offline experiment
until the absolute errors are understood over longer intervals.

[Trial and gas storage archive](factor.tar.xz) · [Checksums](inputs.sha256) ·
[Work](work.csv) · [Profiles](fields.csv) · [Flux](flux.csv) ·
[Angular energy](energy.csv) · [Factor builds](builds.csv)

## Cost and agreement

Both solvers use the [two-sided interface rule](../../README.md) with
one ray history sample per half chord. The comparison starts at Run 99
step 1396 and spans 8262.454572 s on 101 shells. For each schedule read
the original LW solve first and the combined solve second. Both land
on the same two-word clock with zero rejections. Both reproduce their
two-step checkpoint exactly after a restart.

| Steps | Newton | GMRES | Wall excluding compilation (s) | Absolute imbalance (10³⁴ erg) | With wider gas storage (10³⁴ erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 14 → 13 | 98 → 68 | 42.6 → 38.4 | 0.411 → 3.598 | 0.611 → 3.555 |
| 2 | 22 → 20 | 138 → 89 | 70.4 → 53.1 | 2.760 → 0.980 | 1.812 → 3.741 |
| 4 | 37 → 37 | 228 → 159 | 112.9 → 102.4 | 10.881 → 11.760 | 12.061 → 15.098 |

All 40 recorded assemblies including restart used 33 IR columns on
faces 2–34 in addition to 101 LW columns. At four steps, the trial
allocated 2.05 GB cumulatively versus 2.29 GB and used 3.46 GB peak
process memory versus 3.42 GB. These are single samples on a shared
machine using one Julia thread and one BLAS thread. The timing includes
H₂ transfer. First-step allocation counts also include compilation.

On the four-step schedule, maximum absolute endpoint differences are
1.91 × 10⁻¹⁰ K in temperature, 1.65 × 10⁻⁹ cm s⁻¹ in radial velocity
and 8.44 × 10⁻¹⁵ in H₂ fraction. The mean flux difference between
solvers is 1.04 × 10⁻¹⁴ of the peak. Halving the timestep from two
to four steps still changes the mean flux by 107.56 erg cm⁻² s⁻¹ at
face 41 for [LW](lw/peak.csv) and [both groups](both/peak.csv).
The physical uncertainties in the [ray history](../README.md) remain.

## Sensitivity of the energy ledger

The last two columns sum absolute imbalances over individual steps.
For the last column, recompute the gas storage term in every shell
from the same checkpoints. Hold the boundary, source and radiation
terms fixed. The 128- and 192-bit evaluations give the same gas
storage corrections after rounding to Float64. This is a diagnostic
of the stored states. It does not rerun the solver at higher precision.

The [storage check](storage.csv) reverses the apparent improvement
at two steps. At four steps the signed sum with wider gas storage
drops from +1.030 × 10³⁵ to +6.523 × 10³⁴ erg, while the absolute sum
rises by 25%. The latter reaches 9.26 × 10⁻⁶ of the 1.631 × 10⁴⁰ erg
of escaping H₂ line energy. That ratio gives a scale for the residual,
without assigning the error to the lines. Both runs use 21 H₂ transfers
and three reuses. See the separate [LW](lw/work.csv) and
[combined](both/work.csv) ledgers. The difference in absolute sums
persists with wider storage, and the signed sums depend on cancellation.

## What the trial changes

The band preconditioner freezes nonlocal radiation. Titan already
corrects its inverse for Lyman–Werner (LW) energy perturbations. The
new trial appends the response of the predicted IR flux to changes
in comoving flux on faces with a moment term. The right-hand side,
full Jacobian products, original GMRES residual check, Newton tests,
timestep limits and radiation scheme are identical. The combined
factor follows the existing assembly and reuse schedule and the
same fallback to the ordinary band on an unsuccessful GMRES solve.

Let M map interface jumps to changes in transmitted power divided by
c at every face. Let B be the active square part of M, and P insert
each active jump times its projected face area. For a change in the
vector of laboratory targets dL in those units, the jumps solve
B db = dL. The change in *arriving* power is (M − P) db. Only that
arrival is missing from the flux part of the band. Multiply by the
negative ray weight, scale the input by the timestep centering,
face area and Newton flux scale divided by c, and convert the outer
row to flux units. At the reflecting origin the change is zero.

The [column probes](../columns.csv) compare this map with direct
repeated sweeps at fixed material and pressure work, one column at
a time. For the 33 active columns at three stage lengths the largest
difference in flux units divided by the perturbed face's input scale
is 3.77 × 10⁻¹⁶. This is a test of the chosen approximate response.
The correction omits changes in extinction, emission and the pressure
factor. The full nonlinear solve still evaluates all of them.

A single Woodbury correction incorporates both sets of columns,
including coupling through the common band inverse. For band H,
row insertion U, response D and column extraction V, the small
factored system is I + V H⁻¹ U D. A combined factor uses the same
number of extra band solves per Krylov vector as the LW factor.
It requires one more band solve per added column at assembly.

## Reproduction

Use Bash and Python 3.12 with h5dump and h5diff at the verification root.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
d=docs/verification/continuum-work/face/interface/paths/factor
w=$(mktemp -d)
for dir in "$d" "$d/../.." "$f"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w" surge
tar -xJf "$d/../../interface.tar.xz" -C "$w" joint
tar -xJf "$d/factor.tar.xz" -C "$w"
python3 -B test/check_interface_factor.py "$w/surge" "$w/joint" "$w/factor" "$w/audit"
for x in "$w/audit/"*.csv "$w/audit/"*/*.csv; do cmp "$x" "$d/${x#"$w/audit/"}"; done
```

Use Julia 1.12.6, solver N and v1 table directory LIT as in the
[interface replay](../../README.md#reproduce). To rerun the trial in
a fresh process, continue in the same shell. Allocation counts and
times may change. Compare the actual states, stage fluxes and budgets.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
r="$w/new"
mkdir "$r"
julia --project="$N" --startup-file=no --compiled-modules=existing -t1 test/precision_defect.jl --observe --interface-factor --single "$LIT" "$w/surge" "$r/factor" 1397 1 2 4
mkdir "$r/wide"
for name in lw both; do
    data="$w/joint"
    if [[ $name == both ]]; then data="$r/factor"; fi
    julia --project="$N" --startup-file=no --compiled-modules=existing -t1 -O1 test/precision_storage.jl --partitions "$LIT" "$w/surge" "$data" "$r/wide/$name" 1396
    for x in "$r/wide/$name/"*.csv; do cmp "$x" "$w/${x#"$r/"}"; done
done
cmp "$r/factor/factors.csv" "$w/factor/factors.csv"
for x in "$r/factor/"*/trial-*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
for x in "$r/factor/"*/{sequence,radiation}.csv "$r/factor/"[124]/stage.csv; do
    cmp "$x" "$w/${x#"$r/"}"
done
```
