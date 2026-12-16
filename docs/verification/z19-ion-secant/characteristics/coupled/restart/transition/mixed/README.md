# Time-dependent mixed IR transport experiment

This branch starts at one intact Run 66 checkpoint. It leaves the
reference trajectory and its pure streaming guard unchanged. The new
checkpoint contract identifies the original bundle, solver, driver
and numerical methods. It stores the extra angular energy change
alongside the usual extinction and source history. A native Titan
restart alone cannot reproduce this trial.

The [continuation to 240](through240/README.md) follows the first
faces past unit optical depth. It includes a clean restart from
234 and a check of the LW sensitivity in all 100 shells.
The [later experimental restart](through246/README.md) repeats
238–240 independently and follows another 21.2 days of collapse.
The [energy replay through 254](through254/README.md) follows
the rapid rise of the LW field and measures the separate gas and
radiation residuals in the opaque core.
The [combined solver test](lw-trial/README.md) measures the cost
of the LW predictor at the first mixed faces.
The [adaptive Run 67 replay](early260/README.md) includes
source sensitivities and three local timestep resolutions.
The [controller test](early264/README.md) separates LW timestep
cost from absorption stiffness and flags shielding extrapolation
in a later experimental continuation.

## Four steps from the original 230

The [recorded steps](leg/steps.csv) span 8,057,662 s to the nearest
second, about 93.26 days. The [restart records](leg/restart.csv)
show zero timestep rejections. This is an experimental branch
that retains a discrepancy introduced by earlier two-pass solves.
The [central states](checked/states.csv) and [interval
ledgers](checked/intervals.csv) give the following endpoints.

| Step | T (K) | Density (g cm⁻³) | H nuclei in H₂ | Largest pair depth | Mixed faces | New fractional difference |
|---|---:|---:|---:|---:|---:|---:|
| 231 | 2211.66 | 3.0641 × 10⁻⁸ | 0.93646 | 0.1042 | 2 | 7.87 × 10⁻⁷ |
| 232 | 2258.40 | 4.4748 × 10⁻⁸ | 0.93290 | 0.1782 | 8 | 6.80 × 10⁻⁷ |
| 233 | 2325.72 | 6.6260 × 10⁻⁸ | 0.92321 | 0.3170 | 11 | 6.15 × 10⁻⁷ |
| 234 | 2404.01 | 9.8541 × 10⁻⁸ | 0.90975 | 0.5783 | 14 | 6.00 × 10⁻⁷ |

The last column subtracts each shell's incoming scalar–angular
difference before normalizing by the local terminal angular energy
including the bath. It reports the maximum absolute change over
shells in the **second** interval. The total discrepancy still
reaches 1.074% at 234. The peak difference between the implicit
and explicitly integrated [mean corrections](checked/mixed.csv)
is below 6.78 × 10⁻¹³ relative to the local unprojected mean
including the bath, across all eight intervals. This checks the
algebra at these particular states. It does not bound gas error.

Replaying from the original history reproduces every raw interval
endpoint, mean, pressure and ray power and the [angular digests](checked/history.csv)
of the four retained fields. At 234 there are 451,460 linear
pieces and 282 source intervals. The checkpoint stores the source
intervals and shifts. The [cost records](leg/cost.csv) give
40.7–47.5 seconds per step after the first step, with peak process
RSS of 6.97 GB including compilation. The [IR work counts](leg/work.csv)
include all requests during the nonlinear solves. These timings
come from a shared host and a 100-shell verification calculation.

## Restart across mixed faces

A [fresh Julia process](replay/steps.csv) read the complete mixed
checkpoint at 231. At [232](equality/232.csv), [233](equality/233.csv)
and [234](equality/234.csv), all profile arrays, source histories,
shifts, angular digests, material datasets and controller values
were identical. The counts of Newton iterations, linear iterations,
IR sweeps and H₂ transfer requests also matched. The first restarted
step computed ten H₂ transfers. The uninterrupted process computed
nine and reused one from its previous step. The comparison checks
the data inside the native HDF5 bytes as well as the outer arrays.
Container hashes identify each stored copy.

## Earlier comparison from 200

The [first two adaptive steps](from200/steps.csv) use the same
starting checkpoint, accepted durations and both clock words as
the [six-pass calculation](../window/series/steps.csv). Neither
interval reached a mixed face. The [profile comparison](early-check/compared/profiles.csv)
reports six passes minus adaptive, divided by the adaptive value
for positive quantities. Velocity and turbulent speed use absolute
units. Radiation fields include the incident bath. The maximum
relative angular energy difference across both steps was
7.45 × 10⁻¹¹ or less. For scalar radiation energy it was
8.74 × 10⁻⁷ or less. The [interval comparison](early-check/compared/budgets.csv)
integrates powers at each face before differencing the trials.

Of the first two steps only 202 was warm in both processes.
Its [adaptive cost](from200/cost.csv)
was 252.76 s with 7,391 [full sweeps](from200/work.csv), compared with
[412.89 s](../window/series/cost.csv) for 18,030 sweeps at six passes.
This is a 38.8% time reduction in one observation. The older
[two-pass calculation](../../through210/leg/cost.csv) took 232.31 s
at this step. It used a different accuracy criterion. The adaptive
step still cost 8.8% more than that observation. Peak process RSS
was 7.10 GB including compilation. These timings do not establish
a speedup over the full collapse.

## Local balance and angular shape

The [isolated absorption test](../acceleration/README.md) evaluated
how quickly the material absorbs a change of radiation energy flux.
Here the same local balance determines the mean used for pressure
and material exchange, and the angular field retained for the next
interval. The calculation uses Titan's original mixed face momentum
equation. Let P be the characteristic power, L the power in the mixed
energy equation, V the shell volume and h = c Δt for this interval.
Define F as the inward excess of L − P, multiplied by Δt/V. The
code stores those powers divided by c.

For fixed coefficients, a constant difference in the divergence
produces a change w F at the endpoint and v F in the interval mean,
where w and v are the [absorption weights](../acceleration/README.md#local-response-at-a-mixed-face).
The absorption depth uses the light travel distance h. The momentum
closure continues to use spatial optical depth across adjacent shells.

During Newton iteration the face powers depend on the pressure.
Let ds be the scalar energy increment, dr the unprojected angular
increment and e = h σ (S − J) the signed defect in the scattering
source. Both increments are relative to their own incoming fields.
For the first interval the scalar endpoint is the extrapolated
BDF history. On a mixed shell solve for the mean correction m using

    m = (v / w) (ds − dr + e)
    ds − dr + e = F − τ m

The second equation follows from subtracting the characteristic
energy balance from the scalar row at a root. Since w + τ v = 1,
the mean correction is v F. Its evaluation uses the existing scalar
unknown. This keeps the pressure term in the Jacobian. In a fully
streaming shell the correction is exactly zero. The criterion is
the existing flux weight at either neighboring face.

The angular closure retains the normalized distribution I/J as
in Titan's `TimeRays.split_streaming!`. For an accepted interval
the extra endpoint energy is calculated from actual face powers.
Each total intensity in a shell is multiplied by the same positive
factor. Invalid projected intensities reject the candidate. The
operation preserves the pressure factor K/J and changes neither the
raw angular powers nor the earlier checkpoint. The full projection
is replayed during restart. It is an approximation to angular
redistribution. The tests below check discrete consistency. They
do not establish physical validity in the diffusion limit.

## Reproduction

Use the [parent setup](../README.md#commands), one Julia thread
and one thread per numerical library. The examples use the original
step 230 checkpoint and `LAST` is the final completed trial step.
Each output directory must be fresh.

```bash
export PYTHONPATH=test:scripts
LAST=234
trial="$OUT/mixed"
"${j[@]}" test/test_ir_mixed_increment.jl
"${j[@]}" scripts/ir_mixed_trial.jl "${inputs[@]}" "$LEG/checkpoint-230" "$LAST" "$trial"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$trial" 230 "$LAST" "$OUT/mixed-check"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$trial" 230 "$LAST" "$OUT/mixed-check/history.csv"
cmp "$d/mixed/leg/steps.csv" "$trial/steps.csv"
cmp "$d/mixed/leg/work.csv" "$trial/work.csv"
for name in intervals mixed history; do
    cmp "$d/mixed/checked/$name.csv" "$OUT/mixed-check/$name.csv"
done
```

File digests in `states.csv` identify the saved containers. HDF5
metadata can differ across processes. To recheck these exact hashes
use the archived `$d/mixed/leg` as `trial` with a new output folder.

To repeat the restart and earlier comparison, use the following
commands in the same environment. Set `p` to the archived mixed
directory for the saved-data checks.

```bash
p="$d/mixed"
"${j[@]}" scripts/ir_mixed_trial.jl "${inputs[@]}" "$p/leg/checkpoint-231" 234 "$OUT/replay"
for n in 232 233 234; do
    python3 -B test/check_ir_restart.py "$p/leg" "$OUT/replay" "$n" "$OUT/cold-$n.csv"
    python3 -B test/check_ir_restart.py "$p/leg" "$p/replay" "$n" "$OUT/saved-$n.csv"
    cmp "$p/equality/$n.csv" "$OUT/saved-$n.csv"
done
"${j[@]}" scripts/ir_mixed_trial.jl "${inputs[@]}" "$r/through200/checkpoint-200" 202 "$OUT/from200"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$p/from200" 200 202 "$OUT/early"
python3 -B test/compare_ir_trials.py "$d/window/series" "$p/from200" 1 2 "$OUT/early/compared"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$p/from200" 200 202 "$OUT/early/history.csv"
diff -r "$p/early-check" "$OUT/early"
head -3 "$p/from200/steps.csv" | cmp - "$OUT/from200/steps.csv"
head -3 "$p/from200/work.csv" | cmp - "$OUT/from200/work.csv"
```

## Starting adaptive scattering earlier

The [uninterrupted trial from 200](from200/steps.csv) reaches
234 with three time error retries, at 226, 229 and 232. Its
[angular history](early234/history.csv) replays from the original
checkpoint. This experiment changes the scattering iteration from
201 onward and retains the original weak-band solver.

At the shared clock of 217 the original [scalar and angular
energies](../../through230/coherence.csv) differ by up to 2.153%
of the local angular energy. The corresponding [maximum mismatch
with adaptive scattering](early234/intervals.csv) is 0.00238%.
Both use a common denominator definition and include the bath.
The original two-pass solution and the adaptive trial take
different steps at 218. At 217 the [matched profiles](matched217/compared/profiles.csv)
show a 2.153% difference in scalar energy and only 9.16 × 10⁻⁷
in relative angular energy. The temperature, density and H₂
fraction differ by less than 1.61 × 10⁻¹¹ in relative terms.
By the adaptive trial's own step 234,
the mismatch is 2.57 × 10⁻⁶. The [central state](early234/states.csv)
reaches 2381 K, 8.84 × 10⁻⁸ g cm⁻³ and 0.9139 of hydrogen
nuclei in H₂. The 34 [step timers](from200/cost.csv) sum to
3953 s including compilation. Peak process RSS was 7.10 GB.
At that point the [largest direct LW exposure](matched217/lw.csv)
is 1.65 × 10⁻¹⁶ in shell 97.

This test identifies a source of the inherited discrepancy in
the later-starting branch. It does not resolve the separate
[time discretization error](retarded/README.md). Starting earlier
also avoids any need to reset the radiation variables by hand.

```bash
"${j[@]}" scripts/ir_mixed_trial.jl "${inputs[@]}" "$r/through200/checkpoint-200" 234 "$OUT/full"
cmp "$p/from200/steps.csv" "$OUT/full/steps.csv"
cmp "$p/from200/work.csv" "$OUT/full/work.csv"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$p/from200" 200 234 "$OUT/early234"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$p/from200" 200 234 "$OUT/early234/history.csv"
diff -r "$p/early234" "$OUT/early234"
mkdir "$OUT/ref"
awk -F, 'NR==1 || ($1>=201 && $1<=217)' "$LEG/steps.csv" > "$OUT/ref/steps.csv"
for i in {201..217}
do
    cp "$LEG/step-$i.h5" "$OUT/ref/"
done
python3 -B test/compare_ir_trials.py "$OUT/ref" "$p/from200" 1 17 "$OUT/compared"
python3 -B test/check_mixed_lw.py "$p/from200" "$OUT/from200-lw.csv"
diff -r "$p/matched217/compared" "$OUT/compared"
cmp "$p/matched217/lw.csv" "$OUT/from200-lw.csv"
```

The [continuation through 254](early254/README.md) reaches
4779 K with the original LW solve and all adaptive scattering
intervals retained since 200. The [restart through 260](early260/README.md)
reaches 7652 K. The timestep limit shifts to molecular abundance.
LW energy now affects local gas exchange appreciably even while
its direct shielded chemical response remains small.

## Nine warm steps at identical physical clocks

The [timing comparison](timing210.csv) uses 202–210 inclusive.
All three drivers reached each of the same clocks with identical
accepted durations and no retries. These are single measurements
on a shared machine. All have 164 new H₂ transfers and 9 reuses.

| Method | Time (s) | Full angular sweeps | GMRES iterations | Peak RSS (GB) |
|---|---:|---:|---:|---:|
| Original two passes | 1482.03 | 40,484 | 16,461 | 6.68 |
| Six passes | 2551.26 | 118,104 | 15,988 | 6.67 |
| Adaptive | 1677.47 | 53,460 | 15,959 | 7.10 |

Adaptive scattering took 34.2% less time than six passes and
13.2% more time than two. The adaptive path performed an additional
18,215 inner iterations. The [six-pass comparison to the original](../window/check210/matched.csv)
shows a 0.434% difference in scalar IR energy by 210. Across
201–210 the [adaptive and six-pass profiles](early210/compared/profiles.csv)
differ by at most 2.25 × 10⁻⁶ in relative scalar energy,
1.42 × 10⁻¹⁰ in relative angular energy and 4.25 × 10⁻¹³
in relative temperature. At 211 the six-pass path retried with
half the duration and lost the clock match. The comparison ends
before this split. None of these three runs uses the accelerated
LW predictor.

To check the stored copies, use the same setup as above. The
reference timing directory combines the unpacked step table and
the original archived cost and restart tables through 210.

```bash
mkdir "$OUT/timing-reference"
cp "$LEG/steps.csv" "$r/through210/history/"{cost,restart}.csv "$OUT/timing-reference/"
python3 -B test/check_scatter_window.py "$LEG" "$d/window/series" 6 210 "$OUT/six"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$p/from200" 200 210 "$OUT/adaptive"
python3 -B test/compare_ir_trials.py "$d/window/series" "$p/from200" 1 10 "$OUT/adaptive/compared"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$p/from200" 200 210 "$OUT/adaptive/history.csv"
python3 -B test/compare_ir_trials.py --work "$OUT/timing-reference" "$d/window/series" "$p/from200" 210 "$OUT/timing.csv"
diff -r "$d/window/check210" "$OUT/six"
diff -r "$p/early210" "$OUT/adaptive"
cmp "$p/timing210.csv" "$OUT/timing.csv"
```

## Timestep sensitivity across the first mixed faces

Starting from 230, [eight half steps](half/steps.csv) reproduce both
words of all four original clocks. The driver caps the proposals at
the exact divisions and verifies every duration. The controller still
checks each proposal. At the last clock its local estimate fell from
1.19932 to 0.29922. These estimates concern a single step.

At that clock the [largest relative gas differences](half-check/compared/profiles.csv)
were central. The coarse solution has 1.053% higher density,
0.139% higher temperature and 0.0935% lower H₂ fraction than the
half-step solution. The velocity difference reaches −666.91 cm/s
at index 31. Total angular IR energy differs by 0.446% in shell 60.
The [integrated powers](half-check/compared/budgets.csv) compare each
full step with the sum of its subdivisions. The final interval's
largest IR transfer difference is 7.44 × 10³⁹ erg at face 72.
A matched difference measures sensitivity to step size. It does
not give an absolute error or resolve the inherited angular bias.

```bash
"${j[@]}" -L scripts/ir_mixed_refine.jl scripts/ir_mixed_trial.jl "$p/leg/steps.csv" 2 \
    "${inputs[@]}" "$LEG/checkpoint-230" 238 "$OUT/half"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$OUT/half" 230 238 "$OUT/half-check" "$p/leg" 2
python3 -B test/compare_ir_trials.py "$p/leg" "$OUT/half" 2 4 "$OUT/half-check/compared"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$OUT/half" 230 238 "$OUT/half-check/history.csv"
diff -r "$p/half-check/compared" "$OUT/half-check/compared"
```

### Is the LW energy change important to H₂?

The [matched LW comparison](half-lw.csv) reconstructs the outward
H₂ column and the forward rate in all 100 shells from the native
checkpoints. The implementation first reproduces all 1,000 [Julia
control products](../../lw-exposure/230/shells.csv) at 221–230 with
peak relative difference 3.94 × 10⁻¹⁶. At each matched endpoint it
uses the refined gas, shielding and full coarse duration h. For an
energy perturbation δE the local magnitude of the direct change in
fractional destruction is h C f_sh |δE|. The reverse rate cancels.

At the step 234 clock the largest energy difference, in shell 6,
is 0.5304% of the fine solution's peak. The largest direct chemical
change from that field difference is 6.33 × 10⁻²⁵ in shell 28.
Replacing the refined field with its previous coarse-clock value
gives a maximum change of 3.87 × 10⁻²³ in shell 26. The largest
exposure itself is 1.88 × 10⁻¹⁶ in shell 97. These maxima occur
in different places. The values estimate endpoint sensitivities
only. They exclude evolution within the step, changes to shielding,
gas heating and propagation to other shells. They cannot justify
acceptance of a frozen field.

```bash
python3 -B test/check_mixed_lw.py "$p/leg" "$p/half" 2 "$OUT/half-lw.csv"
cmp "$p/half-lw.csv" "$OUT/half-lw.csv"
```

### Four subdivisions at each of the four original clocks

All [16 quarter steps](quarter/steps.csv) passed the normal controller.
The [independent angular replay](quarter-check/history.csv) matched
each checkpoint. These timings include brief pauses for other checks
on the same host and should not be used for benchmarking.

The [observed order](quarter-check/compared/order.csv) is the base-two
logarithm of the ratio of successive maximum differences on the fixed
mesh. Both norms divide by the same local quarter-step values, except
velocity and convection which use cm/s. A zero difference in both
comparisons leaves the order undefined. At the clock of 234 we find

| Field | Full vs half | Half vs quarter | Observed order |
|---|---:|---:|---:|
| Density | 1.056% | 0.250% | 2.08 |
| Temperature | 0.139% | 0.0328% | 2.09 |
| H₂ fraction | 0.0935% | 0.0218% | 2.10 |
| Velocity | 666.91 cm/s | 162.09 cm/s | 2.04 |
| Angular IR energy | 0.445% | 0.415% | 0.10 |

The gas results are consistent with second order over these four
steps. Angular energy has **no demonstrated convergence**. The
largest difference increases upon refinement at the first three
clocks. The [ray energy balance](quarter-check/compared/radiation.csv)
uses the actual shell of each maximum and integrates over the same
coarse interval for both solutions. At the first clock the difference
is almost entirely from radiation crossing shell faces. At the last
clock in shell 58, the incoming difference of +0.5940% and the
transport difference of −0.1792% account for +0.4149%. The local
mixed projection contributes zero there. The largest remainder
is below 1.2 × 10⁻¹⁴ of the local energy. This decomposition does
not isolate whether the incident flux reflects source evolution,
time stepping or angular history compression.

The [direct ray test](retarded/README.md) isolates the duration
assigned to the final emission and opacity. It also tests linear
time reconstruction on the recorded material in all 100 shells at
the final clock.

The [LW field at the last clock](quarter-lw.csv) differs between
full and quarter steps by 0.660% of the quarter-step peak. The
largest direct chemical sensitivity to this difference remains
below 8.07 × 10⁻²⁵ over the original step.

```bash
"${j[@]}" -L scripts/ir_mixed_refine.jl scripts/ir_mixed_trial.jl "$p/leg/steps.csv" 4 \
    "${inputs[@]}" "$LEG/checkpoint-230" 246 "$OUT/quarter"
q="$OUT/quarter-check"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$OUT/quarter" 230 246 "$q" "$p/leg" 4
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$OUT/quarter" 230 246 "$q/history.csv"
python3 -B test/compare_ir_trials.py "$p/leg" "$p/half" 2 4 "$q/compared" "$OUT/quarter"
diff -r "$p/quarter-check/compared" "$q/compared"
python3 -B test/check_mixed_lw.py "$p/leg" "$OUT/quarter" 4 "$OUT/quarter-lw.csv"
cmp "$p/quarter-lw.csv" "$OUT/quarter-lw.csv"
```
