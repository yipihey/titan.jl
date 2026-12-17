# Run 98 at the start of accretion

[Transfer comparisons](operators.csv) · [Whole-step profiles](samples.csv) ·
[Gas tests](recovery.csv) · [Replay data](results.tar.xz) ·
[Matched timestep tests](grid/README.md) · [Timed replay](timing/README.md) ·
[Group 2 and gas closure at step 707](precision/README.md)

## Where the time goes

Replay 649–652 from the [continuous Run 98 slice](../retry/README.md).
All four accepted states, including the two clock words and angular
history, reproduced exactly. A cold start replaces one reuse in 649
with one additional transfer. Exclude that step from timing.

On steps 650–652, 3,120 of 5,902 samples inside the stepper include
the H₂ transfer solve (52.9%). Of those, 1,729 samples were in ray
propagation during population iteration and 1,379 in the final
diagnostic pass. The Newton solver appeared in 2,444 samples (41.4%).
Counts for the Jacobian product and convection response overlap the
Newton work. The sampling timer requested 10 ms intervals. Fractions
refer to the recorded stepper stacks, not the number of requested ticks.

Together these three accepted steps advance 2,850.04 s in 91.15 s of
profiled solver time. They allocated 1.68 GB cumulatively. The measured
state, Newton and line workspaces occupy 0.25, 21.25 and 2.09 MB,
respectively. Peak process memory including compilation was 3.14 GB.
These are single measurements on a shared Apple laptop using Julia
1.12.6 with one worker and one BLAS thread.

## Exact reduction in line work

The [whole-ray support method](../../../z19-ion-secant/ray-support/README.md)
can omit a velocity bin only if both directions miss every shell's
shifted profile on that ray. The entering excess is zero. Pure continuum
transport cannot create excess. A frequency outside the local profile
can still carry excess from another shell and must propagate. The test
independently enumerates both directions of every crossing against the
existing six-width cutoff. The cutoff and velocity resolution still
need separate physical convergence tests.

For each frozen input the driver warms both implementations and then
alternates their order in four pairs. Each measurement includes level
equilibrium, three ALI iterations, and the final luminosity sweep.
Every pair agrees bit for bit on nine arrays including level populations,
collisional power, continuum absorption and all face luminosities.
Every population array matches its saved checkpoint. Allocations match.
The operator test uses the Run 98 gas and opacity implementation on
both sides and changes only the line module.

| Step | Central K | Velocity bins | Samples skipped | Median seconds before | After | Pairs faster |
|---|---:|---:|---:|---:|---:|---:|
| 490 | 2,512 | 91 | 18.6% | 2.174 | 2.150 | 3/4 |
| 596 | 12,625 | 197 | 48.0% | 2.594 | 2.384 | 4/4 |
| 650 | 34,103 | 333 | 61.1% | 3.027 | 2.557 | 4/4 |

The 15.5% saving at 650 is for a transfer alone. The small difference
at 490 could be timing noise. The development solver at
`a586c5563a8cf702f1f69d593960c66a7e139ea6` incorporates the
tested kernel. A separate [whole-step replay](timing/README.md) saved
7.33% of elapsed time over three warmed steps and reproduced all four
saved states exactly. Neither managed calculation changes solver mid-run.

## Why the controller cuts the step again

Step 666 reproduces exactly, including 155 GMRES iterations. After
the first gas solve succeeds the refreshed line field requires another
solve. The remaining 24 Newton solves in the initial trapezoidal stage
all converge internally. Each then fails the separate gas energy test
both with and without the IR correction. The failed stage takes 124
GMRES iterations. Halving the step from 982.3041 to 491.1520 s gives
two successful stages with 31 iterations in total. No time error
rejection occurs.

As in the [Run 97 audit](../retry/README.md), the diagnostic reconstructs
gas energy from the combined temperature equation and all six radiation
equations. At the worst shell of the IR-inclusive trial, group 2
(0.7551–11.2 eV) is the largest radiation term in 21 of 24 failures.
Omitting group 2 in the fixed-field calculation leaves 13 failures,
omitting IR leaves 23 and omitting LW leaves all 24. With the original
fallback, IR dominates all 24 failures. Each pair of rows describes
one Newton return. Count the work only once. No group is removed from
the simulation.

## A test of rounding near thermal equilibrium

[Corrections evaluated](applied.csv) · [Step work](work.csv) ·
[Time error terms](errors.csv) · [Equal-time fields](profiles.csv)

The following change is confined to a diagnostic process. The
production correction solves a diagonal linearization of each
radiation energy row independently. Even if each continuous root
is exact, the nearest stored energies need not give the smallest
sum of exchange errors. The gas test depends on that sum. The
difference is measurable here at a single Float64 spacing.

If an IR-inclusive correction fails, keep the two-word IR proposal
and every passing shell. At a failing combined row consider the
current proposed energy in each unmasked group 2–6 and its immediate
positive floating-point neighbor toward the diagonal root. Admit
the neighbor only if the two values bracket that root, the slope
is positive and the step remains inside the original correction
budget. With coefficients fixed the slopes per energy increment
are V/Δt + θ Δm c κ for the group and −θ Δm c κ for the gas.
The latter has no storage term because the combined energy equation
includes that storage too.

Among at most 32 combinations choose the one minimizing predicted
total absolute group residual subject to the existing gas test.
Only try the correction if every affected shell has a feasible choice.
Recompute all equations and apply the original size, equation type,
gas, radiation, merit and convection checks. No observed solution is
repaired. The bit mask in applied.csv uses bit g−1 for group g.
A set bit means one representable spacing from the first proposal.
The change column compares to the incoming Newton state, so a return
to that state can show zero. In changes.csv, possible=false records
a discarded prediction and the unaltered residual.

At the second Newton return, shells 1, 5 and 9 fail. In shell 1 a
change in group 4 reduces the absolute gas ratio from 1.701 to
0.261. All three shells pass on recomputation. The trapezoidal stage
now takes two gas solves. The endpoint still takes eleven. Three
joint corrections passed the gas test across both stages. The other
nine requests for joint rounding found no choice in at least one
shell. The original IR-inclusive correction already passed on the
first solve.

| Same 982.3040967 s interval from step 665 | Original | Joint rounding |
|---|---:|---:|
| Accepted steps | 2 | 1 |
| Nonlinear rejections | 1 | 0 |
| GMRES iterations including retries | 216 | 104 |
| Full H₂ transfers | 12 | 6 |
| Sum of absolute energy imbalances / gross H₂ escape | 1.126 × 10⁻⁵ | 1.994 × 10⁻⁵ |
| Escaped minus held H₂ energy (erg) | 4.52 × 10²⁹ | 1.81 × 10³⁰ |

The trial reaches both time words of managed step 667. The largest
absolute differences are 0.01951 K and 1.52 × 10⁻⁶ in H₂ fraction.
Peak-normalized IR flux differs by 1.50 × 10⁻⁴. The original
and trial have different time grids and initial cache contents.
The energy discrepancies increase. The trial time estimator peaks
at 0.369 for molecular hydrogen in shell 15, with an LW term of
2.11 × 10⁻⁸. These results support further time refinement before
any solver change. They do not establish convergence or remove the
need for more accurate exchange arithmetic at higher optical depth.

## Verification

The [live explorer check](explorer.json) matched all 689 published
frames (37,021,348 profile bytes) to the Run 98 export through
Tailscale Funnel. For checkpoints 648–668, independently compare
both clock words, central temperature and log number density, radial
profiles of density, temperature, outer radius, enclosed mass and
six species at publication precision. Repeat on a later publication
with `python3 -B scripts/explorer/verify.py "$URL" run98 "$R98" --checkpoints 648 668`.
The fixture archives hold selected intervals only. This command
needs the managed run and the matching service.

Use Bash, Python 3.11, HDF5 tools and the verification checkout.
The original three Run 98 inputs are in adjacent archives. The
new archive holds the raw timing logs, flattened sampling reports,
step 660–668 input slice, exact control replay and trial.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer
w=$(mktemp -d)
for name in infall hot; do
    v="$p/../infall/window"
    if [[ "$name" == hot ]]; then v="$v/hot"; fi
    (cd "$v" && shasum -a 256 -c inputs.sha256)
    mkdir "$w/$name"
    tar -xJf "$v/cases.tar.xz" -C "$w/$name" reference
done
(cd "$p/../retry" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../retry/cases.tar.xz" -C "$w" r98
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/results.tar.xz" -C "$w"
python3 -B test/check_hot_transfer.py "$w" "$w/r98" "$w/results"
python3 -B test/check_hot_recovery.py "$w" "$w/audit"
for name in operators samples; do
    cmp "$w/results/$name.csv" "$p/$name.csv"
done
for name in recovery work errors profiles applied; do
    cmp "$w/audit/$name.csv" "$p/$name.csv"
done
python3 -B -m unittest test_hot_transfer test_hot_proposal test_thermal_retry
```

For regeneration, use the instantiated, precompiled Run 98 solver
`c65077b53d199de2a43b4af495bbd7a31755e6ea` as J and its verified
table root as LIT. Run sequentially. The benchmark imports the
historical kernel in a separate Julia module. The other two replays
add observations or a trial method only inside their own process.
To recapture the later slice independently, use
`python3 -B test/check_hot_proposal.py recovery "$R98" "$u/retry"`
instead of copying that directory. Samples and timings vary.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$J" --startup-file=no --compiled-modules=existing -t1)
u=$(mktemp -d)
mkdir "$u/kernels"
git archive 1515ce5e2fa9dfaeb19d2c46064205e529e501b1 src/kinetics | tar -xf - -C "$u/kernels"
cp -R "$w/infall" "$w/hot" "$w/retry" "$u/"
"${j[@]}" scripts/profile_cloud_steps.jl "$LIT" "$w/r98" "$w/r98/pin/prefix.sha256" \
    "$u/profile" 649 652 3.15576e14
"${j[@]}" scripts/compare_h2_sweeps.jl --candidate "$u/kernels" "$LIT" "$u/paired" 4 \
    "$u/infall/reference" 490 "$u/hot/reference" 596 "$w/r98" 650
"${j[@]}" test/hot_recovery.jl "$LIT" "$u/retry" "$u/control" 665
"${j[@]}" test/thermal_rounding.jl "$LIT" "$u/retry" "$u/rounded"
python3 -B test/check_hot_transfer.py "$u" "$w/r98" "$u/results"
python3 -B test/check_hot_recovery.py "$u" "$u/audit"
for name in recovery work errors profiles applied; do
    cmp "$u/audit/$name.csv" "$p/$name.csv"
done
for name in fields support; do cmp "$w/paired/$name.csv" "$u/paired/$name.csv"; done
```
