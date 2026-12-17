# Does reconstruction change the early collapse?

The [comparison through surface detection](onset/README.md) continues
both calculations through H₂ dissociation and the first surface flag.

The [continuous linear solver trial](window/README.md) follows the
conditional choice below over steps 490–501 and checks a restart.

[Density brackets](brackets.csv) · [Central values](phases.csv) ·
[Radial differences](spatial.csv) · [Work](cost.csv) · [Energy](energy.csv)

Runs 97 and 98 started independently at z = 19 with identical checkpoint
datasets, boundary data, dependencies, H₂ spectrum and tolerances.
Run 97 used solver `829094450a96063e1a686579ca0192a8c74091a2`.
Run 98 used `c65077b53d199de2a43b4af495bbd7a31755e6ea` with the
same physical inputs. Run 98 reconstructs the previous IR intensity
from its angular means and includes the revised thermal correction.
These runs measure the combined change.

## Compare the same central density

Use the first upward crossing of 0.75 ρ_c / M_H at each decade.
Interpolate the diagnostic values against the logarithm of this
quantity. Use both clock words. The linear comparison uses the two
bracketing steps. Two quadratic checks include the preceding or
following step. These are comparisons of fixed-grid solutions.
Interpolation never feeds back into evolution.

| Central marker (cm⁻³) | Accepted step in both runs | Maximum absolute ΔT (K) | Maximum absolute ΔxH₂ | Maximum ΔIR flux / Run 97 peak |
|---:|---:|---:|---:|---:|
| 10¹² | 355 | 1.27 × 10⁻⁹ | 2.21 × 10⁻¹³ | 1.12 × 10⁻⁹ |
| 10¹³ | 385 | 8.06 × 10⁻⁹ | 5.86 × 10⁻¹³ | 1.13 × 10⁻⁹ |
| 10¹⁴ | 413 | 2.70 × 10⁻⁸ | 7.00 × 10⁻¹² | 2.00 × 10⁻⁹ |
| 10¹⁵ | 440 | 1.16 × 10⁻⁶ | 5.92 × 10⁻¹⁰ | 6.84 × 10⁻⁸ |
| 10¹⁶ | 468 | 1.27 × 10⁻⁴ | 6.05 × 10⁻⁸ | 2.11 × 10⁻⁶ |
| 10¹⁷ | 494 | 8.39 × 10⁻⁴ | 4.22 × 10⁻⁷ | 8.87 × 10⁻⁶ |
| 10¹⁸ | 520 | 1.67 × 10⁻³ | 8.80 × 10⁻⁷ | 2.62 × 10⁻⁵ |

At the last crossing the largest temperature and molecular fraction
differences are in shell 32, and the largest IR flux difference is at
face 34. Face 1 is the origin. The quadratic estimates of the
peak-normalized IR difference both round to 2.62 × 10⁻⁵. The central
temperature rises by 0.000151 K relative to 3192.95 K. The interpolated
delay is −117 s, well inside a sampling interval of about 74,000 s.
The raw brackets include zero delay. This comparison cannot establish
absolute accuracy or predict the [hot retry cycle](../../cycle/README.md).

In spatial.csv the difference is Run 98 minus Run 97 at the location
of maximum absolute difference. Temperature, density and velocities
are in K, g cm⁻³ and cm s⁻¹. x_chem_2 is the fraction of H nuclei
in H₂. E and F use erg cm⁻³ and erg cm⁻² s⁻¹ respectively, with
positive flux outward. Suffixes 1 and 3 denote IR and LW. The location
is a face for u, w and fluxes, otherwise a shell. The outer radius
column gives the face radius or shell outer radius in cm.

Through step 520 each run had six error retries, zero Newton retries
and 3,405 H₂ transfers. Run 97 took 7,335 accepted-attempt Newton
iterations and 43,267 total GMRES iterations. Run 98 took 7,339 and
43,178. The cost table counts entire accepted steps through each
crossing including any discarded linear work. The energy summary
sums absolute imbalances per step and compares them to gross H₂
escape over the same prefix. Both ratios are about 4.86 × 10⁻⁸.
Shared discretization errors remain possible.

The [gravity and pressure check](support.csv) uses both bounding
checkpoints at all seven markers in each run. Enclosed mass and
gravity checks found no gravity mismatches. At step 520 the central
density exceeds the adjacent density by 3.68 parts per million and
the temperature by 0.34 parts per million. The pressure plus radiation
support on the first positive face is 0.9825 times gravity. Through
the 17 shells inside the first face reaching 0.1 of the local sound
speed, the pressure moment is +0.9221 and
advection contributes −1.0691 in units of the absolute gravity moment.
The infall still matters even close to pressure balance.

The [public explorer check](remote98.json) compared 530 served
frames with local files and verified steps 517–521 against HDF5,
including both samples bracketing 10¹⁸ cm⁻³. The version identifier
describes the live snapshot at verification time.

## Which equations are slowing down the linear solve?

[Linear work](linear.csv) · [Leading equations](leads.csv) ·
[Changes at equal times](states.csv) · [Group choices](choices.csv)

Restart Run 98 separately from the predecessors of 415, 460 and 490.
Each control reproduced its full saved state and controller exactly.
These replays start with an empty line cache, costing one extra H₂
transfer on each step. Each member of a pair starts with the same
cache state. An experimental comparison changes the right
preconditioner in a separate process. No restart from an experimental
endpoint enters the continuous solution.

The usual band approximation freezes the angular response. An
additional correction accounts for its energy dependence in the
Lyman–Werner group (group 3). The same construction can target group
2, spanning 0.7551 to 11.2 eV. Both groups retain the complete
Jacobian action in GMRES. The linear norm, direct residual check,
fallback to the band solve, nonlinear tolerances and timestep
tests remain unchanged.

To measure what is left after each linear iteration, undo the
Givens rotations on the last residual coordinate and expand it in
the Arnoldi basis. Multiply by the actual GMRES row weights. For each
equation family sum its squared components across the grid and
divide by the total squared norm. The leads column counts how often
a family has the largest share **before** a Krylov iteration,
including the original residual and excluding each final residual.
Each iteration counts once. A large share alone cannot predict
how much work a different preconditioner saves.

| Step | Central T (K) | Group 1 flux leads | Group 2 flux leads | LW energy or flux leads | Linear solves | GMRES iterations |
|---:|---:|---:|---:|---:|---:|---:|
| 415 | 1,785 | 114 | 50 | 0 | 18 | 200 |
| 460 | 2,158 | 49 | 28 | 0 | 12 | 90 |
| 490 | 2,512 | 11 | 143 | 0 | 15 | 169 |

Steps 460 and 490 both needed 12 accepted-attempt Newton iterations.
The later step built a fresh preconditioner for all 15 linear solves,
versus six of 12 at 460. The additional solves are included in the
cost. GMRES required 11.27 iterations per solve instead of 7.5.
All 45 control solves passed their direct checks. Their largest
absolute difference between the estimated and directly evaluated
relative residual was 1.48 × 10⁻¹⁵ or less.

Always targeting group 2 cut the linear count at 490 from 169 to 63.
At 415 the cost rose from 200 to 713. LW energy and flux together
then led 245 times. The absence of LW among the leading residuals
in the controls reflects the effectiveness of its correction in
some regimes. It gives no basis for relaxing LW accuracy.

## Select a group using the first linear solve

The offline experiment begins every step with the LW correction.
Take the directly evaluated residual of the first corrected solve.
If it passes and group 2 flux carries the largest sum of squared
weighted residuals across the grid, target group 2 for subsequent
fresh preconditioners during this step. Otherwise keep LW. Reuse an
existing factor until the solver rebuilds it. No selection persists
across steps. This heuristic uses the same norm the solver checks
and adds no physical threshold. The first residual can still be a
poor predictor of later solves.

| Step | First dominant family | Squared share | Original GMRES | Always group 2 | Conditional GMRES |
|---:|---|---:|---:|---:|---:|
| 415 | IR flux | 94.0% | 200 | 713 | 200 |
| 460 | IR flux | 65.8% | 90 | 126 | 90 |
| 490 | Group 2 flux | 95.8% | 169 | 63 | 68 |
| 475 | IR flux | 69.8% | 93 | — | 93 |
| 500 | Group 2 flux | 91.2% | 126 | — | 76 |

The first three checkpoints motivated the choice. Steps 475 and
500 tested it afterwards. At 415, 460 and 475 all saved datasets
match the controls exactly. At 490 and 500 the steps reached the
same two-word clock. Maximum temperature differences were below
6.37 × 10⁻¹¹ K, absolute H₂ fraction differences below 9.78 × 10⁻¹⁵
and peak-normalized IR flux differences below 1.15 × 10⁻¹³.
The next proposals differ slightly. Neither switched step had a retry.
Both retained the same number of H₂ sweeps.

The conditional test reduced total linear iterations from 678 to
527 across the five isolated steps. At 490 elapsed time fell from
24.63 to 20.86 s and allocated bytes from 604 to 400 MB. At 500 the
solver needed one extra Newton iteration and four more fresh linear
solves. Time fell from 23.09 to 22.30 s, with allocations falling
from 501 to 447 MB. Each step is a single measurement on a shared
machine. These timings include residual tracing and exclude the
checkpoint export. Peak process memory reached 3.24 GB including
compilation. Keep the choice experimental pending continuous timing
and accuracy tests in the cold cloud and hotter accretion flow.

Run 97 temporarily yielded a CPU during these investigations.
Exclude steps 647, 649, 650 and 652 from its timing comparisons.
These pauses are later than the continuous prefix analyzed here.

In linear.csv, trace and reference are exact control replays,
second targets group 2 throughout and choose selects a group as
described above. The calls table in each archive directory counts
every linear solve, including extra calls inside a Newton iteration.
In residuals.csv k = 0 is the initial residual. The columns after
share are fractions of the squared weighted norm. Field locations
are one-based. Angular flux uses face indices starting at the origin.
The energy check is in erg, times are seconds and memory is in bytes.

## Reproduce

Use the verification checkout, Bash, Python 3.11 or newer, HDF5
command line tools and XZ. The [earlier comparison](../../../z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/spectrum/README.md)
already preserves the necessary Run 97 inputs. Extract its racppk
directory alongside the [Run 98 data and trace](cases.tar.xz).
The archived performance measurements include process startup in
the first step of each command and the cost of collecting traces.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/infall
s=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/spectrum
w=$(mktemp -d)
(cd "$s" && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$s/cases.tar.xz" -C "$w" racppk
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_ir_infall.py "$w/racppk" "$w/reconstructed" "$w/report" 18
python3 -B test/check_cloud_krylov.py "$w" "$w/report"
for f in brackets phases spatial energy support cost choices leads states linear; do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
python3 -B -m unittest test_ir_infall test_cloud_spectrum test_cloud_states
```

For a new comparison use a prepared Julia 1.12.6 project J at
`c65077b5` with the same environment and floating point settings
as [Run 98](../README.md). LIT is the verified H₂ and CIA table
directory. The script checks the solver source against archived
files and instruments only the current process. Use a fresh process
for each command. The directions at fixed inputs should reproduce.
Elapsed time, allocations and process memory can differ.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
u=$(mktemp -d)
cp -R "$w/reconstructed" "$u/"
j=(julia --project="$J" --startup-file=no --compiled-modules=existing -t1 test/cloud_krylov_trace.jl)
"${j[@]}" "$LIT" "$u/reconstructed" "$u/trace" 460 490 415
"${j[@]}" --group2 "$LIT" "$u/reconstructed" "$u/second" 460 490 415
"${j[@]}" --choose "$LIT" "$u/reconstructed" "$u/choose" 460 490 415 control-475 475 control-500 500
mkdir "$u/report"
python3 -B test/check_cloud_krylov.py "$u" "$u/report"
for f in choices leads states; do cmp "$p/$f.csv" "$u/report/$f.csv"; done
diff <(cut -d, -f1-21 "$p/linear.csv") <(cut -d, -f1-21 "$u/report/linear.csv")
# Optional fresh capture from the managed Run 98 directory
# python3 -B test/check_ir_infall.py --capture "$R98" "$u/capture" 522 18
# For a live check, set URL to the mounted explorer root
# python3 -B scripts/explorer/verify.py "$URL" run98 "$R98" --checkpoints 517 521
```
