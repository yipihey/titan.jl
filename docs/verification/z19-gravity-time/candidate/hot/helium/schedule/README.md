# When a comparison clock creates a timestep cliff

These experiments start from the [verified native restart](../release/README.md)
at the time of Run 60 step 335. The reference trajectory supplies
only the subsequent times. Every accepted trial state retains its
own composition, gas, radiation and controller history. The goal
indices in the logs count required output times. Step indices count
all accepted steps. The two trajectories can have different step
indices at the same time.

## Pilot through the time of 339

The [single interval schedule](pilot/single.csv) requests every
archived time. On the way to 338 the proposed 11,499.579658 s
leaves only 0.089223 s. That last step resets the next proposal
to 0.107068 s. Rebuilding it consumes much of the next interval.
Near 339, the difference between two compensated clocks cannot
be taken in a single Float64 step. The exact landing algorithm
halves the remainder several times before landing exactly. The
interval after 338 takes 42 accepted steps.

The [half interval schedule](pilot/half.csv) also requests the
midpoint of every archived interval. At the identical final clock
after 52,339.062811 s, [total work](pilot/work.csv) changes as follows.

| Requested intervals per archived step | Steps | Newton in accepted attempts | GMRES | Line transfers | Rejections | Absolute energy imbalance / H₂ escape |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 46 | 310 | 959 | 185 | 0 | 12.03 ppm |
| 2 | 8 | 107 | 420 | 41 | 0 | 2.76 ppm |

The [central temperatures](pilot/intervals.csv) differ by 1.92 K
at 339. See the [profile differences](pilot/profiles.csv) at all
four shared clocks. The unintended short steps break the nominal
refinement ratio. This experiment establishes a scheduling cost.
It does not give a convergence order or explain a drop in a free
calculation with no intermediate targets.

The single interval pilot was intentionally stopped after landing
on 339. The comparison uses the complete prefix to that point from
both jobs. No subsequent trial step is needed for these results.

## Optional balanced scheduling

In offline comparisons only, `--balanced` divides the remaining
duration equally if one proposed step would leave a shorter final
step. For two steps of fixed total duration this maximizes the
shorter step. Both halves must fit the minimum and the current
proposal and together must produce exactly the requested pair of
clock values. The controller may still reduce or reject either step.
Every cap is recomputed from the current state. The managed solver
and default schedule are unchanged.

The [balanced trial](pilot/balanced.csv) reaches the same 339
clock in six steps with 330 GMRES iterations and 31 line transfers.
Central temperature differs from the half interval trial by 0.38 K.
Its absolute energy imbalance per H₂ escape is 3.25 ppm.

## Through the time of step 357

Both trajectories advanced 180,501.996976 s from the same native
335 checkpoint with no rejected attempts. The comparison verifies
each accepted clock, proposal, checkpoint counter, central state,
helium fractions and energy budget. [Work](through357/work.csv)
includes the initial transfer. Each timing excludes the first step
to remove most compilation. Both ran single threaded with other
jobs sharing the host.

| Schedule | Steps | Newton | GMRES | Transfers | Time after first step | Central He⁺ | Central T (K) |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Balanced](through357/balanced.csv) | 34 | 466 | 1,769 | 171 | [606 s](through357/balanced-cost.csv) | 0.125810 | 43,628.8 |
| [Half intervals](through357/2.csv) | 49 | 623 | 2,435 | 246 | [897 s](through357/2-cost.csv) | 0.125957 | 43,641.9 |

Across the 100 shells at the final time the maximum [absolute
differences](through357/profiles.csv) are 23.84 K in shell 9,
0.000967 in H₂ fraction in shell 14 and 0.000262 in He⁺ fraction
in shell 8. Maximum relative density difference is 0.247%.
Absolute step energy imbalances summed over the interval and
normalized to H₂ escape are 2.86 and 4.12 ppm respectively.
These measurements are sensitive to time sampling. The balanced
trajectory [subdivides 12 of the 22 intervals](through357/intervals.csv).
The second requests 44 intervals and needs five further steps.
The samples overlap in step size and provide no uniform factor
of two. The results establish the recovery of helium production in
both trials, with remaining uncertainty in the thermal trajectory.

### Quarter intervals

The [quarter schedule](through357/4.csv) took 127 steps, 1,346
accepted Newton iterations, 5,150 GMRES iterations and 636 transfers,
with no rejections. The [time after step one](through357/4-cost.csv)
was 2,294 s. At the final clock central He⁺ was 0.126123 and
temperature was 43,656.6 K. Absolute energy imbalance per H₂ escape
rose to 10.82 ppm. Escaped energy itself changed by about five parts
in ten billion relative to the half interval trial.

The half to quarter differences at 357 reach 31.28 K in shell 9,
0.00161 in H₂ fraction in shell 14, 0.000342 in He⁺ fraction in
shell 9 and 0.283% in relative density. All four differences grew
compared to the previous pair. An order estimate would be misleading.
In particular, the balanced and half schedules used the *same*
durations from the end of 337 through 346. Their differences in
that range measure the propagation of earlier differences. At 342
the half to quarter temperature difference already exceeds the
balanced to half difference.

The quarter schedule took exactly four steps per interval through
355. All 39 additional steps occur during the last two intervals.
For example step 421 took 353.23 s, leaving only 29.34 s at 422.
The next proposal fell to 35.21 s. This is a consequence of the
requested cadence. It cannot account for the earlier discrepancy.

### Eighth intervals and measured temporal order

The [eighth schedule](through357/8.csv) requests balanced landings.
All three finer trajectories took exactly 2, 4 and 8 equal steps
respectively in each interval from 336 through 355, without retries.
At each shared time the [order check](through357/orders.csv) takes
the base-two logarithm of the ratio of successive maximum absolute
shell differences, using the same field at all three resolutions.
It stops permanently at the first deviation from this nested schedule.

| Field | Observed range through 355 | Half to quarter gap at 355 | Quarter to eighth gap at 355 |
|---|---:|---:|---:|
| Temperature (K) | 1.94–2.09 | 25.99 | 6.78 |
| Density (g cm⁻³) | 1.91–2.00 | 1.454 × 10⁻⁴ | 3.747 × 10⁻⁵ |
| H₂ fraction | 1.95–2.05 | 0.001580 | 0.000410 |
| He⁺ fraction | 1.93–2.07 | 0.000237 | 0.0000619 |

These four fields show close to second-order convergence over this
time range on one spatial grid. He²⁺ is an exception at 336. Its
successive gaps are around 10⁻²⁹ and the peak shifts from shell 1
to 99, giving 0.13. The remaining values range from 1.87 to 2.09.
This test cannot validate a shared error in the chemistry or resolve
the shock spatially.

The last two intervals each needed 16 steps on the finest path.
At 357 the quarter to eighth differences reach 8.07 K in shell 9,
0.0719% in density, 0.000417 in H₂ and 0.0000881 in He⁺. The final
central temperature is 43,660.55 K and central He⁺ is 0.126167.
The [192 steps](through357/work.csv) used 1,849 Newton iterations,
6,954 GMRES iterations and 961 transfers with no retries. The
[cost after the first step](through357/8-cost.csv) was 3,279 s.
Peak process RSS including compilation was 6.31 GB. The absolute
line mismatch decreased again while summed absolute step energy
imbalance per H₂ escape rose to 16.33 ppm. This accumulation merits
separate study even as the profiles converge.

## Reproduction

Continue with the [restart environment](../release/README.md).
Use S at `7dafa1ed` and a fresh output directory per trial.

```bash
solver=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${solver[@]}" test/test_cloud_refinement_cap.jl
for parts in 1 2
do
  "${solver[@]}" scripts/cloud_ion_window.jl "$TABLES" "$Z" "$pin" "$OUT/pilot-$parts" \
    "$n" "$OUT/all-318" 335 339 "$parts"
done
python3 -B test/check_ion_window.py "$Z" "$d" "$n" 335 339 "$OUT/pilot" "$OUT/pilot-1" "$OUT/pilot-2"
for key in work intervals profiles
do
  cmp "$OUT/pilot/$key.csv" "$p/schedule/pilot/$key.csv"
done

window=(scripts/cloud_ion_window.jl "$TABLES" "$Z" "$pin")
inputs=("$n" "$OUT/all-318" 335)
"${solver[@]}" "${window[@]}" "$OUT/balanced" "${inputs[@]}" 357 1 --balanced
"${solver[@]}" "${window[@]}" "$OUT/half" "${inputs[@]}" 357 2
"${solver[@]}" "${window[@]}" "$OUT/quarter" "${inputs[@]}" 357 4
"${solver[@]}" "${window[@]}" "$OUT/eighth" "${inputs[@]}" 357 8 --balanced
python3 -B test/check_ion_window.py "$Z" "$d" "$n" 335 357 "$OUT/through357" "$OUT/balanced" "$OUT/half" "$OUT/quarter" "$OUT/eighth"
for key in work intervals profiles orders
do
  cmp "$OUT/through357/$key.csv" "$p/schedule/through357/$key.csv"
done
```

For a separate controller test, use `458 1 --final-only`.
This last experiment imposes just the final clock. It does not
provide all intermediate samples required by the interval check.
Use the separate endpoint and work check after a complete landing.

```bash
"${solver[@]}" "${window[@]}" "$OUT/ion-free458" "${inputs[@]}" 458 1 --final-only
python3 -B test/check_ion_free.py "$Z" "$d" "$n" 335 458 "$OUT/ion-free458" "$OUT/audit-free458"
```
