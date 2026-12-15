# Response to a brighter Lyman–Werner field

## What was tested

Two independent processes began at the [unmodified checkpoint 170](../../through170/checkpoint-170/sha256).
One used the [partitioned LW predictor](../../through170/interval/README.md).
The other added an observer at each fresh joint Newton check. Both
advanced step 171 by 6.103544188626426 × 10⁸ seconds. The observer
evaluated five trial fields on private copies at each of nine
material solves. No perturbed value entered the integrator.

This is a sensitivity and rejection test. The added energy is
uniform in space, with gas state and flux unchanged. These trial
vectors deliberately violate the coupled equations. They are
neither a radiation boundary condition nor a model of a star.
Transport of a physical pulse and nonlinear recovery through
sustained strong irradiation remain untested.

## Direct exposure and the coupled residual

Let h denote the implicit stage duration and θ its centering weight.
For target unshielded dissociation exposure p, add p/(θ h C) to each
endpoint LW energy density on a copy. This raises the stage energy
by p/(h C), where C is Titan's [forward LW rate coefficient](../../through160/retry/weak/README.md).
The measured direct response is h times the reduction in the signed
LW production rate per H₂ molecule at fixed material state. It
equals p times the shielding factor. This is an instantaneous
exposure estimate. Integrating the abundance requires evolving the gas.

The observer recomputes the nonlinear residual including the angular
sweep. It uses the original check's row scales and weights, even
for perturbed states. The table counts solves with a residual above
the configured 10⁻⁶ Newton tolerance. The column excluding LW
omits only group 3 energy and flux rows. Other radiation groups
are retained. A residual below tolerance is only one requirement
for convergence.

| Added exposure | Largest direct response | H₂ row | Excluding LW rows | All rows |
|---|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 |
| 10⁻⁹ | 7.63 × 10⁻¹⁰ | 0 | 0 | 9 |
| 10⁻⁶ | 7.63 × 10⁻⁷ | 0 | 0 | 9 |
| 10⁻³ | 7.63 × 10⁻⁴ | 9 | 9 | 9 |
| 1 | 0.763 | 9 | 9 | 9 |

The [largest response](summary.csv) was always in shell 100 for
nonzero exposure. The central response never exceeded 3.61 × 10⁻¹¹
even at unit exposure. A central screen alone would have missed
all 18 material failures. The [individual checks](observed/response.csv)
also report thermal and momentum residuals. The gas change column
uses the change of the temperature row multiplied by h and divided
by shell mass times sound speed squared.

Use a fresh, all-shell joint check after updating LW. These results
support holding the band temporarily during prediction in this cloud.
They do not justify dropping its transport equation or changing
the final tolerances. A late-time calculation must still demonstrate
that a significant correction can be solved or retried safely.
The [coupled pulse test](../pulse/README.md) exercises this
case for a single synthetic initial field.

## Observer and solver controls

The [control](control/steps.csv) and [observed run](observed/steps.csv)
have identical decoded native checkpoints, both stage datasets,
radiation source histories, angular digests and solver decisions.
The observer added 63 IR evaluations, one baseline and one
restoration around five probes per solve. Every other step record
field matched exactly.

At the same duration [Run 66 used 2,175 GMRES iterations](audit/checked.csv).
The control used [340](work.csv) including 291 for the joint checks.
Its [maximum H₂ fraction difference](audit/matched.csv) from Run 66
was 8.89 × 10⁻¹⁶. The actual held-field corrections are reported
[separately](held.csv). No experimental state is part of Run 66.

## Reproduction

Use the [parent setup](../README.md#reproduction) and original
step 170 checkpoint. Check both archived trials with the commands
below. Add the step 171 checkpoint to the unpacked step profiles
for comparison to Run 66 itself.

```bash
d="$v/response"
export PYTHONPATH=test:scripts
python3 -B test/check_lw_material_response.py "$Y/config.toml" "$d/control" "$d/observed" "$OUT/summary171.csv"
cmp "$d/summary.csv" "$OUT/summary171.csv"
python3 -B test/check_lw_partition.py --work "$d/control" "$OUT/work171.csv"
python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held171.csv" "$d/control"
cmp "$d/work.csv" "$OUT/work171.csv"
cmp "$d/held.csv" "$OUT/held171.csv"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$OUT/read180"
cp "$v/history/"*.csv "$OUT/read180/"
cp -R "$prior/checkpoint-170" "$v/checkpoint-171" "$OUT/read180/"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$OUT/read180" "$d/control" \
    "$OUT/verified171" partition 171
diff -r "$d/audit" "$OUT/verified171"
```

To regenerate both trials in separate processes, run these commands
and repeat the checks on their output directories.

```bash
"${j[@]}" scripts/cloud_lw_partition.jl "${inputs[@]}" "$prior" "$OUT/control171" 171
"${j[@]}" -L scripts/lw_material_response.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$prior" "$OUT/observed171" 171
```
