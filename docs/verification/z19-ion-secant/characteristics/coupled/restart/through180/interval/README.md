# LW predictor over the next 237.70 years

This independent calculation started from the [Run 66 state at 170](../../through170/checkpoint-170/sha256)
and reached the [step 180 clock](../checkpoint-180/sha256) in nine
adaptive steps. Both clock words match. The solver advances the
other groups and material while holding the LW moments, updates
those moments with the new gas state and requires the joint
equations to converge at the original tolerances. No LW
abundance threshold or extra chemical source is used.

The trial and Run 66 have separate histories. Their step labels
agree only through 171. No trial state was used to advance Run 66.

## Cost

| Measurement | Run 66 | Partitioned LW |
|---|---:|---:|
| Accepted steps | 10 | 9 |
| Newton retries | 1 | 0 |
| Accepted Newton iterations | 638 | 321 |
| GMRES iterations including retries | 22,520 | 4,129 |
| IR calls | 27,035 | 9,521 |
| H₂ transfers | 121 | 108 |
| Step timers (s) | 2,016.27 | 1,217.96 |
| Compilation in those timers (s) | 0.00 | 402.14 |
| Peak process RSS (GB) | 7.07 | 6.83 |

The [reference timers](../leg/cost.csv) start after reproducing
step 170. The [trial timers](leg/cost.csv) include cold compilation
at step 171. Both used one thread on a shared machine. The measured
ratio is 1.66. Subtracting reported compilation suggests 2.47,
an estimate. Neither includes offline checks or checkpoint writes.
The [work breakdown](work.csv) assigns 644 iterations to
prediction and 3,485 to the joint checks.

The [timestep audit](audit/timing.csv) shows six unconstrained
steps. The last three fit the remaining time because a single
Float64 increment could not hit the exact requested clock.
These last splits do not indicate failed solves. The trial
took the proposal that Run 66 halved at 172, reaching the same
clock as reference 173 in one step.

## Physical differences

At each [coincident endpoint](coincidences.csv) the two states
have identical radii and both words of the same time. The table
gives the largest absolute temperature and H₂ fraction differences
and the largest density difference relative to Run 66 across
the 100 shells. The fraction counts hydrogen nuclei bound in H₂.

| Reference step | Trial step | Temperature (K) | H₂ fraction | Relative density |
|---|---:|---:|---:|---:|
| 171 | 171 | 6.26 × 10⁻¹¹ | 8.88 × 10⁻¹⁶ | 5.64 × 10⁻¹⁴ |
| 173 | 172 | 0.01315 | 1.47 × 10⁻⁵ | 3.28 × 10⁻⁵ |
| 180 | 179 | 0.16043 | 9.40 × 10⁻⁵ | 1.54 × 10⁻⁴ |

Only the first row isolates the solver change. Later differences
include the choice of timestep. The final temperature maximum
occurs in shell 12 and the H₂ maximum in shell 7. Integrated H₂
escape increases by [0.00945%](audit/matched.csv). The sum of
absolute step energy defects after correcting for the IR boundary
flux divided by integrated H₂ escape was [1.73 × 10⁻⁸](audit/checked.csv)
in the trial and 1.64 × 10⁻⁸ in Run 66.

## Why a temporary LW error is affordable here

The [held group energy](held.csv) differed from its correction
by up to 11.17% of the corrected peak. Multiplying the largest
absolute correction by the unshielded LW dissociation coefficient
and full step duration gives at most 1.22 × 10⁻⁹ in direct H₂
loss exposure. This is a frozen-state diagnostic. Repeated
predictors within one step must never be added as elapsed time.
The exposure alone cannot bound indirect changes to the gas.

All [98 joint checks](leg/incoming.csv) passed on the initial
candidate. The largest scaled residual or update was 1.58 × 10⁻⁸
or less against 10⁻⁶. All [574 tested thin faces](audit/band.csv)
satisfied the necessary flux bound. At the last clock the
first nonzero face carried 10.024842 erg s⁻¹ versus 10.024840
from its angular closure. Run 66 gave 10.020 versus 10.325.
This is an internal consistency test. Significant late irradiation
still requires [testing the response](../response/README.md)
in a coupled solve.

## Reproduction

Follow the [parent setup](../README.md#reproduction) for the pinned
environment and original input files. In a fresh output directory
unpack the reference and add its native checkpoints. The
[standalone trial](../response/README.md) serves as the first-step
control. Only the target clock and its table digest enter the
trial from the later reference steps.

```bash
d="$v/interval"
series="$OUT/read180"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$series"
cp "$v/history/"*.csv "$series/"
cp -R "$prior/checkpoint-170" "$v"/checkpoint-{171..180} "$series/"
full="$v/response/control"
export PYTHONPATH=test:scripts
python3 -B test/check_lw_endpoint.py - "$d/leg" "$OUT/updates.csv"
python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held.csv" "$d/leg"
python3 -B test/check_lw_partition.py --work "$d/leg" "$OUT/work.csv"
for name in updates held work; do cmp "$d/$name.csv" "$OUT/$name.csv"; done
"${j[@]}" test/check_lw_endpoint_series.jl --partition "${inputs[@]}" \
    "$series" "$OUT/interval-check" 171 180 "$full" "$d/leg"
diff -r "$d/audit" "$OUT/interval-check"
python3 -B test/check_lw_convergence.py --adaptive "$OUT/interval-check" "$d/leg" \
    "$v" "$OUT/coincidences.csv"
cmp "$d/coincidences.csv" "$OUT/coincidences.csv"
```

To repeat the solve, run the command below and repeat the checks
on the new directory. Timings and file metadata can vary.

```bash
"${j[@]}" -L scripts/partition_interval.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$series" "$OUT/interval" 171 180 "$series/steps.csv" reference
cmp "$d/leg/steps.csv" "$OUT/interval/steps.csv"
```
