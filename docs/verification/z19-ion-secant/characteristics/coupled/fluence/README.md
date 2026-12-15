# Reusing infrared transport work in Run 66

The reference calculation uses a [time-dependent characteristic
sweep](../README.md). Two shortcuts preserve the physical equations
and angular grid. One changes the order of summation. The second
reuses a calculation with the same floating-point inputs. Both are
experimental. The [published continuation](../restart/continuation/README.md)
uses the original sweep.

## Integrating early arrivals

For an interval of length h = c Δt longer than a diameter, every
ray crosses the surface before the interval ends. With constant
coefficients and steady incident illumination on that interval, the
signal reaching a face has two parts. The early signal comes from
the old radiation field. The steady tail starts when the boundary
signal arrives. Every early arrival still has time to traverse the
next segment of length L. For this part the transfer map is

    I_out = exp(−χL) I_in + q L w(χL)
    w(x) = (1 − exp(−x)) / x

where χ is extinction per cm and q is signed excess emission per cm
in radiation energy density units. The integrated storage and gain
also depend linearly on incident intensity plus a fixed source term.
One duration and one mean intensity suffice for that part. Keep the
steady tail separate. Its last L determines the spatial profile at
the end of the interval. The [implementation](../../../../../../scripts/ir_fluence.jl)
reduces the intermediate face timeline to two pieces. It preserves
all terminal spatial pieces. If the interval is shorter, equals a
diameter, or uses subdivided input illumination, use the original
sweep. Only 129 of the 1,518 prescribed intervals from Run 63
satisfied the long-interval condition.

On the first [80 actual intervals](integrated/intervals.csv), 30
qualify. End energies, pressures and every terminal piece match
exactly. Max changes in the mean energy, mean pressure and power
divided by their respective peak magnitudes within the interval
are 7.88 × 10⁻¹⁶, 7.38 × 10⁻¹⁶ and 2.12 × 10⁻¹⁶. The largest
normalized shell conservation defect is 5.04 × 10⁻¹⁶.
Use [repeated measurements](integrated/cost.csv) rather than the
[initial timing](integrated/first.csv) alone. The latter suggested
a 19-fold gain for scalar arithmetic. The repeat gave about eight
for both scalar and one-direction derivative calculations on the
three eligible samples. Timing is sensitive to the shared machine.

## Reusing individual flight coefficients

For multiple strips crossing between opposite sides of a space-time
rectangle, the travel length is min(h,L). Compute transmission,
attenuated path, emission and stored source once. The [second
implementation](../../../../../../scripts/ir_flight.jl) checks that
at least two strips enter that part of the rectangle. It also checks
the fixed travel time on every use. Variable flights retain their
existing slope projection. There is no temporal merging.

The [same 80 intervals](fixed/intervals.csv) match exactly. For later
times the [prescribed screen](fixed/sample.csv) uses the material
endpoints from the [bounded-history experiment](../../bounded/README.md)
and the compressed old profiles actually used inside Newton. Both
the output values and the one-direction derivatives agree bit for bit
on all 28 sampled intervals. This checks one perturbation per sample.
The small-grid test also checks the full Jacobian against the original
and compares a directional derivative with a central difference.

| Sampled steps | Scalar median speed ratio | Derivative median speed ratio |
|---|---:|---:|
| 40, 75, 84, 90 | 1.42 | 2.14 |
| 95, 98, 105, 150, 202 | 1.34 | 1.75 |
| 266, 332, 595, 741, 759 | 1.06 | 1.10 |

These ratios are medians over both intervals of the listed steps.
Within a sample, use the median of six timed sweeps per method with
alternating order after warming both. Very short steps have little
repeated work. In some cases the branch slows the scalar sweep down.
The [early-arrival method](integrated/sample.csv) falls back to the
original sweep at those times. These later samples do not represent
a coupled solution or establish an end-to-end speedup.

## Coupled comparison

Two independent Julia processes resumed the same step 40 checkpoint.
The [candidate](../../../../../../scripts/cloud_fluence_trial.jl)
uses integrated early arrivals only for trial residuals, including
derivatives. Every recorded stage uses the reference transport and
positivity checks. The candidate checkpoints include both additional
method hashes. The comparison reader reconstructs every accepted
angular field in both runs from the reference algorithm, checks
the controller clocks, and requires matching hashes and stage fields
against each respective solution.

Only [step 41](matched.csv) shares an exact clock after the restart.
The largest temperature and relative density changes then were
5.26 × 10⁻¹¹ K and 3.34 × 10⁻¹³. The next proposal differs by
1.681 s in 1.134 × 10¹² s. Floating-point reordering subsequently
changes solver work. At step 73 the candidate is 469.49 s ahead
after advancing 1.1522 × 10¹⁴ s since 41. Rates below divide each
run's physical advance by its own measured solve time. Exclude the
first step in each process, which includes compilation. The two
adaptive histories have different endpoints. No state interpolation
or alignment of the clocks was applied.

The [first 32 warm steps](early.csv) used 241.94 s for the original
and 203.30 s for the candidate, a throughput ratio of 1.190. The
number of GMRES iterations rose from 931 to 1,033. H₂ transfer counts
remained at 98. The peak RSS including compilation was 6.87 and
7.09 GB. This is one pair of timings on a busy host, with different
solver paths. The per-sweep gain cannot be applied to chemistry,
H₂ transfer or other parts of the residual.

Over [steps 42–77](work.csv), each process retried once per step at
74–77 on time error. The candidate finished 211 s ahead in physical
time after 1.193 × 10¹⁴ s of evolution. The [clock differences](comparison.csv)
include the low word. The two measurements include all rejected work.

| Quantity | Reference | Integrated early arrivals |
|---|---:|---:|
| Solve time after step 41 (s) | 413.89 | 310.37 |
| IR calls | 4,377 | 3,945 |
| GMRES iterations | 2,150 | 1,859 |
| Accepted Newton iterations | 331 | 322 |
| H₂ transfers | 137 | 137 |
| Allocations in measured steps (GB) | 9.90 | 9.15 |

The observed throughput ratio rises to 1.334. Part of that gain
is due to different linear iteration counts. Keep the accelerated
method separate until independently refined material profiles and
energy balance have been compared at equal physical time. The
fixed-flight method merits a separate coupled test because it
keeps the arithmetic order and also works in shorter steps.

## When the controller separates the histories

The first substantial divergence follows step 78. Both solutions
take about 6.416 × 10¹¹ s on that step after one time-error retry.
The accepted Newton totals are 14 and 24. The next proposed growth
factors are 1.20 and 1.05. The [original](reference/leg/restart.csv)
proposal fails the error test at 79 and shrinks to 5.390 × 10¹¹ s.
The [candidate](integrated/leg/restart.csv) takes 6.737 × 10¹¹ s
without a retry. This example shows why an apparently faster solve
can cost more on the next step. A total iteration count alone does
not identify the branch of the controller.

Across [steps 42–85](through85.csv) both runs incurred seven retries
and 195 H₂ transfers. The original used 5,740 GMRES iterations in
782.72 s and the candidate 5,730 in 581.91 s. They advanced
1.22484 × 10¹⁴ and 1.22461 × 10¹⁴ s respectively. The throughput
ratio was 1.345. In this comparison the accelerated endpoint lags by
2.374 × 10¹⁰ s, about 0.0194% of the interval and 14% of the last
candidate step. The reference passes that time between steps 84
and 85. This is a performance comparison only.

## Replaying the fixed-flight calculation

The [retry audit](retries/README.md) reproduces every state through
step 82 and locates the temperature and density limits that caused
seven discarded attempts.

The following diagnostic measures which error term limited the
earlier steps, including rejected attempts. It uses the unmodified
step 73 reference bundle. It requires the full accepted state and
each stage dataset to match the corresponding reference step.
The cold transfer cache and compilation costs differ. The test
has a separate output directory and cannot change the reference.
Run it after the coupled commands below.

```bash
"${j[@]}" scripts/cloud_flight_retry.jl "${inputs[@]}" "$OUT/fixed-retry" "$r/continuation/checkpoint-73" 82
"${j[@]}" test/check_fluence_trial.jl --fixed "$Y" "$pin" "$OUT/schedule.csv" "$r/continuation" \
    "$OUT/control" "$OUT/fixed-retry" "$OUT/fixed-compare" 82
cmp <(sed -n '35,43p' "$OUT/control/steps.csv") <(tail -n +2 "$OUT/fixed-retry/steps.csv")
```

## Reproduction

Use the [parent environment](../README.md#reproduction) with the same
solver, thread settings, j, doc, dest and a fresh OUT. The first
block uses only versioned data. The cost files include seconds and
can vary. The sample tests advance all 1,518 prescribed intervals
to build the histories. Only the selected intervals are timed and
compared. The toy Jacobian and the shell checks use roundoff budgets
for reductions over the small grid and 100 shells respectively.
The finite difference check uses the centered difference error scale
ε^(2/3) with a factor of 32 for differencing and accumulated roundoff.

```bash
set -eo pipefail
f="$doc/fluence"
r="$doc/restart"
for method in integrated fixed; do
    opt=()
    if [[ "$method" == fixed ]]; then opt=(--fixed); fi
    "${j[@]}" test/check_ir_fluence.jl "${opt[@]}" "$r/cloud.h5" "$OUT/$method"
    cmp "$OUT/$method/intervals.csv" "$f/$method/intervals.csv"
    "${j[@]}" test/check_ir_fluence.jl "${opt[@]}" --prescribed "$dest/bounded/endpoints.h5" "$OUT/$method-long"
done
for last in 73 77 85; do
    destwork="$OUT/work-$last"
    mkdir "$destwork"
    head -n "$((last-39))" "$f/comparison.csv" > "$destwork/comparison.csv"
    python3 -B test/check_fluence_work.py "$f/reference/leg" "$f/integrated/leg" "$destwork"
done
cmp "$f/early.csv" "$OUT/work-73/work.csv"
cmp "$f/work.csv" "$OUT/work-77/work.csv"
cmp "$f/through85.csv" "$OUT/work-85/work.csv"
```

For the coupled runs set inputs, Y and pin as in the [restart
instructions](../restart/README.md#reproduce-the-solve). Both
commands use the original step 40 archive. These log files stop at
85 even if the processes continue. The source guard is specific to
the reference driver of this experiment.

```bash
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=85 --resume="$r/checkpoint-40" \
    "${inputs[@]}" "$OUT/control" 128
"${j[@]}" scripts/cloud_fluence_trial.jl "${inputs[@]}" "$OUT/candidate" "$r/checkpoint-40" 85
"${j[@]}" test/check_fluence_trial.jl "$Y" "$pin" "$OUT/schedule.csv" "$r" \
    "$OUT/control" "$OUT/candidate" "$OUT/paired" 85
cmp "$OUT/paired/comparison.csv" "$f/comparison.csv"
cmp "$OUT/paired/matched.csv" "$f/matched.csv"
python3 -B test/check_fluence_work.py "$OUT/control" "$OUT/candidate" "$OUT/paired"
```
