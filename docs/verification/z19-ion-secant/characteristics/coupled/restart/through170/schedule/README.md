# LW partitioning with every accepted duration fixed

This diagnostic starts at [Run 66 checkpoint 160](../../through160/checkpoint-160/sha256).
It takes only the durations and two-word clocks from the reference
step table. The same advancement routine applies each duration
as an upper limit. The driver stops before publishing a mismatched
clock. No reference state is read by the solver after step 160.
The [adaptive trial](../interval/README.md) separately tests whether
the controller can choose its own durations.

## Work at identical times

Both paths cover [the same ten steps](leg/steps.csv) in 309.37
years. Each has 87 material solves in the retained stages.
The original three retries are excluded from the retained counts.

| Measurement | Run 66 | Scheduled LW trial |
|---|---:|---:|
| Newton iterations in accepted attempts | 600 | 274 |
| GMRES in accepted attempts | 19,507 | 3,452 |
| GMRES including retries | 26,660 | 3,452 |
| IR calls including retries | 32,414 | 7,998 |
| Step timer including retries (s) | 2,468.55 | 1,112.97 |
| Compilation inside step timer (s) | 0.20 | 404.20 |
| Peak process RSS (GB) | 6.71 | 7.00 |

The [retained stage counts](../leg/stages.csv) and [trial work](work.csv)
show an 82.3% reduction in GMRES iterations even after excluding
the rejected attempts. The [trial timer](leg/cost.csv) includes
separate group solves outside GMRES. It also includes cold compilation.
The reference process warmed up by reproducing step 160 before this leg. The measured ratio of step timers is 2.22.
Neither ratio is a production throughput estimate. The prescribed
grid omits the cost of discovering that three original proposals
would fail. For a paired comparison of the predictor alone, see
[the step 168 experiment](../partition/README.md).

## Accuracy at all ten endpoints

The [native states](audit/profiles.csv) agree within 1.30 × 10⁻⁸ K
in temperature and 4.77 × 10⁻¹³ in the fraction of hydrogen nuclei
in H₂ across all shells and times. The largest LW energy change
was 0.906% of the simultaneous Run 66 peak at 163.
The [time refinement study](../refinement/README.md) finds much
larger changes in material quantities when altering the step size.

The [relative change in integrated H₂ escape](audit/matched.csv) is
7.96 × 10⁻¹³. The sum of absolute step defects after correcting
the IR boundary flux divided by H₂ escape is
[3.29 × 10⁻⁹ versus 3.28 × 10⁻⁹](audit/checked.csv).
The maximum change in [unshielded direct exposure](held.csv) from
holding the band temporarily was 5.41 × 10⁻¹⁰ at frozen conditions.
All 87 incoming checks passed. The fresh full-system checks
accounted for 2,902 GMRES iterations and the predictor for 550.

## LW transport

The [face checks](audit/band.csv) compare the stored flux with the
angular closure evaluated on each solution's own state. At every
fully tied thin interior face, the test also reproduces the original
flux residual. Both solutions satisfy the necessary flux bound on
all 667 such samples. The maximum absolute flux defect divided by
the local scale falls from 1.75 × 10⁻⁷ to 7.27 × 10⁻¹¹. The scale
is the largest of the two neighboring energies, absolute flux over
the speed of light, and the corresponding bath contribution.

At the first nonzero face, the original measured and required
luminosities have opposite signs at 162, 164 and 166. The trial
has no such disagreements. The worst absolute discrepancy at this
face falls from 10.60 to 3.01 × 10⁻⁶ erg s⁻¹. At 170 the two
values are 2.8836251 and 2.8836244 erg s⁻¹ in the trial. This
establishes closer agreement with the discrete angular equation.
It does not establish the physical accuracy of that closure or
the behavior after strong stellar emission begins.

## Reproduction

Follow the [parent setup](../README.md#reproduction) through the
unpack and history copy. Start with an empty output directory.

```bash
series="$OUT/read170"
cp -R "$prior/checkpoint-160" "$v"/checkpoint-{161..170} "$series/"
d="$v/schedule"
PYTHONPATH=test:scripts python3 -B test/check_lw_exposure.py --held \
    "$Y/config.toml" "$OUT/schedule-held.csv" "$d/leg"
cmp "$d/held.csv" "$OUT/schedule-held.csv"
PYTHONPATH=test:scripts python3 -B test/check_lw_partition.py --work "$d/leg" "$OUT/schedule-work.csv"
cmp "$d/work.csv" "$OUT/schedule-work.csv"
"${j[@]}" test/check_lw_schedule.jl "${inputs[@]}" "$series" "$d/leg" \
    "$OUT/check-schedule" 161 170
diff -r "$d/audit" "$OUT/check-schedule"
```

To repeat the calculation, run the following command, then repeat
the checks with the new leg. Preserve the original time table.

```bash
"${j[@]}" -L scripts/partition_schedule.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$series" "$OUT/schedule170" 161 170 "$series/steps.csv"
cmp "$d/leg/steps.csv" "$OUT/schedule170/steps.csv"
```
