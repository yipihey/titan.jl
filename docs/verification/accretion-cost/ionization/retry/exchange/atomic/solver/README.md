# Does the atomic line response improve the coupled solve?

At Run 100 step 1143 the next proposed step spans 13,543.960814 s.
The [managed calculation](../../../README.md) used 490 GMRES iterations
to reach the same time in three steps after two rejected attempts.
The [second thermal correction](../../README.md) already brought this
down to 108 on one full step. Including the direct atomic response
reduces it further to **44**. It also changes the next proposed timestep.
This is a local test on copies of the same physical lineage.

[Work and conservation](results/effort.csv) · [Matched states](results/paired.csv) ·
[Atomic slopes](diagonal.csv) · [Gas checks by stage](integrated/bands.csv) ·
[Refinement](integrated/profiles.csv) · [IR flux differences](integrated/peak.csv) ·
[Raw schedules](schedules.tar.xz) · [Checksums](inputs.sha256)

## What changed?

In a shell with a combined gas and radiation energy equation, the
independent gas check subtracts the radiation rows. Each radiation
row contains a line term −V Λ(E). A small error in the group energy
can produce a large gas residual. The [previous local analysis](../README.md)
found a strong hydrogen response in the 0.7551–11.2 eV band. The
new correction uses the same formula for all groups.

For a stage of duration h, weight θ and group energy E, the correction
divides the negative radiation residual by

    V/h + θ Δm c κ − θ V ∂Λ/∂E.

The last term is evaluated at fixed temperature, populations, escape
factors and composition. It includes the stimulated downward and
upward terms. The reverse two-photon contribution is quadratic in E.
The solver freezes the slope of the atomic lines for both proposals,
refreshing the residual and continuum opacity between them. The
nonlinear check still uses the coupled gas, species and radiation
equations. H₂ transfer and the incoming CMB boundary stay unchanged.
Nonpositive or nonfinite slopes cannot authorize a local update.

The three entries in the work table are independent experiments.

* **probe** uses the earlier two-pass correction with continuum
  absorption and storage in the diagonal.
* **slope** repeats the three-atom calculation only when the gas check
  needs a correction. It verifies the non-IR line powers against the
  original residual before using the derivative.
* **native** accumulates the derivative while calculating the atomic
  powers and carries it in the compact summary, avoiding that repeat
  solve. It applies to the existing optional thermal correction for
  combined rows with up to eight groups. Separate gas rows and models
  using the full atomic representation retain the continuum diagonal.
  The slope is a solver aid. It does not enter the residual or change
  the derivatives used by the Newton solver.

## Same clocks, different numerical work

The integrated calculation took all seven requested steps directly.
Every one of its 28 calls to the thermal correction passed. The
continuum-only comparison accepted 28 of 47 calls. Calls can include
two passes. A failure returns to the coupled solver and can ultimately
cause a step rejection. Neither experimental method rejected a step here.

| Steps | GMRES, probe → native | Newton, probe → native | H₂ transfers each | Peak time estimate, native | Gross radiation error, probe → native (10³⁷ erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 108 → 44 | 22 → 10 | 6 | 0.34110 | 3.46 → 1.99 |
| 2 | 110 → 87 | 24 → 20 | 11 | 0.08559 | 4.29 → 3.37 |
| 4 | 203 → 190 | 41 → 38 | 21 | 0.02144 | 16.05 → 4.29 |

Gross radiation error sums absolute local equation residuals with
the stage weights. The magnitude of the signed sum **increased** on
all three schedules. It is sensitive to cancellation. The largest
local gross error relative to stored group energy rose from 0.460
to 0.663 on two steps. The largest independent gas residual over
all 14 accepted stages was 0.613 times its existing tolerance.
The overall energy imbalance relative to escaping H₂ energy was
1.44, 2.10 and 2.39 parts per million, respectively. These diagnostics
measure different quantities. The reduced work and gross error do
not establish a converged radiation budget.

Two steps took 70.28 → 64.29 s and four took 126.40 → 121.06 s.
Allocated bytes over those intervals fell from 854 to 708 MB and
1,420 to 1,342 MB. They count repeated allocations. The two
processes reached 3.28 and 6.62 GB resident, respectively, including
compilation. The first measured step included 75.8 s of compilation
in 134.9 s for probe and 393.1 s in 424.5 s for native. These are
single timings with different package image environments and other
runs active. They do not establish a production speedup or lower
resident memory.

## Independent checks and remaining error

The [116 paired material evaluations](../README.md) give 696 slopes.
Reconstruct them with full level populations and the integrated atom
order H I, He II, He I. All match exactly. Enabling slope tracking
leaves the compact atomic powers and other packed quantities unchanged.
The pilot sums H I, He I, He II. It used 44, 87 and 184 GMRES iterations.
The maximum temperature difference between pilot and native was
8.30 × 10⁻¹¹ K across the three endpoints. The experiments also used
different compilation environments, so the difference in iteration
counts cannot be attributed to summation order alone. For each
implementation the complete endpoint of the two-step trial agrees
under h5diff after a fresh-workspace restart halfway through.

For native, the maximum temperature difference drops from 0.01455 K
between one and two steps to 0.00342 K between two and four.
The corresponding maximum density difference falls from
5.50 × 10⁻⁸ to 1.31 × 10⁻⁸ g cm⁻³. In contrast, the largest difference
in the time-averaged comoving IR flux grows from 1.60 × 10⁴ to
2.98 × 10⁴ erg cm⁻² s⁻¹ at face 33. This is 2.54 × 10⁻⁵ and
4.73 × 10⁻⁵ of the peak flux. The same behavior occurs with the
earlier correction. The face is internal, at 4.85 × 10¹² cm.
The [earlier angular study](../../../../angular/README.md) found
that this location is sensitive to the angular distribution near
the transition to transparent gas. The atomic correction does not
resolve that discrepancy. The continuous run remains unchanged.

## Reproduction

Run the following blocks from the verification checkout in one Bash
session. Use Python 3.12 and HDF5 command line tools. The first block
rebuilds the diagnostic tables from the archived experiments and
verifies each restart. The archive includes measured cost data.
The post-correction columns in the stage reports describe an additional
continuum-only proposal on a copy of the accepted state.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/retry/exchange/atomic/solver
w=$(mktemp -d)
for src in "$d" "$d/.." "$d/../.." "$d/../../.."; do
    (cd "$src" && shasum -a 256 -c inputs.sha256)
done
tar -xJf "$d/../../../replay.tar.xz" -C "$w"
tar -xJf "$d/../../replay.tar.xz" -C "$w"
tar -xJf "$d/../atomic.tar.xz" -C "$w"
tar -xJf "$d/schedules.tar.xz" -C "$w"
python3 -B test/check_accepted_exchange.py "$w/span" "$w/slope" "$w/checked" 1 2 4
python3 -B test/check_accepted_exchange.py "$w/span" "$w/native" "$w/integrated" 1 2 4
python3 -B test/check_atomic_work.py "$w" "$w/results" probe slope native
for path in checked integrated results; do
    for file in "$w/$path/"*.csv; do
        cmp "$file" "$d/$path/${file##*/}"
    done
done
```

For fresh integrations, set H and LIT as in the
[original trial](../../../README.md#reproduction). Use Julia 1.12.6,
solver H at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and A at
`3f74452f5b3b64490e2eb09995f4763f9692da43` with the same manifest.
The pilot uses the existing H package image and the integrated
calculation was compiled locally. The solver guide explains why
matching the package image environment matters for bitwise comparison.
All variants start from the same pinned step 1143 and run independently.
Never resume the managed trajectory from the experimental endpoints.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1
jl=(julia --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" --project="$A" test/check_atomic_slope.jl "$w/inputs.csv" "$w/diagonal.csv"
cmp "$w/diagonal.csv" "$d/diagonal.csv"
git show 1be8caa9a34a11dd44d23fdb15086545999ac99d:src/solver/ThermalClosure.jl >"$w/ThermalClosure.jl"
repeat_schedules() {
    local name=$1 solver=$2 file other
    shift 2
    "${jl[@]}" --project="$solver" test/precision_defect.jl "$@" --partition \
        "$LIT" "$w/span" "$w/new-$name" 1143 1146 1 2 4
    for file in "$w/$name/"*/*; do
        other="$w/new-$name/${file#"$w/$name/"}"
        case "$file" in
            *.h5) h5diff -q "$file" "$other" ;;
            */cost.csv) ;;
            *) cmp "$file" "$other" ;;
        esac
    done
}
repeat_schedules slope "$H" --atomic-slope --exchange --closure "$w/ThermalClosure.jl"
repeat_schedules native "$A" --exchange --native
```

## Solver qualification

At the integrated revision `3f74452f` the 71 thermal checks, smoke
and experiment suites, 12,738 solver checks and 518 production checks
passed. The 12-shell Eulerian example advanced two steps and wrote its
final checkpoint at 5,000,000 s. The final step reported a relative
energy imbalance of 3.08 × 10⁻¹³. This example uses analytic H₂ cooling.
The accretion comparison above uses coupled line transfer. The short
example and the regression tests leave the flux refinement question open.

With the same environment and a new output directory, run these checks
in the candidate checkout.

```bash
(
    cd "$A"
    "${jl[@]}" --project=. test/test_thermal_closure.jl
    bin/titan test smoke
    for suite in experiment v2_perf_improvements production_gates; do
        "${jl[@]}" --project=. "test/test_${suite}.jl"
    done
    bin/titan run eulerian --out "$w/eulerian" --nz 12 --steps 2 --existing-cache
    bin/titan status "$w/eulerian"
)
```
