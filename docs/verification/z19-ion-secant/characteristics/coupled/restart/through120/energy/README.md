# What does a faster Newton solve preserve?

The [step 114 search failure](../README.md) occurs before the second
stage. The endpoint reuse guard cannot rescue it. A change to the
search direction can. The same change at step 86 let the solver exit
with a larger gas residual, so these experiments separate the direction
from the stopping criterion. They restart from the unchanged native
state and angular history. None contributes to the Run 66 trajectory.

## Two independent tests

* The [projected correction](../../through96/projection/README.md)
  uses the existing Krylov directions to fit the linear residual
  including the constrained equations. It runs after ordinary
  searches fail. The actual nonlinear merit must decrease.
* The [gas check](../../../../../../../../scripts/cloud_held_gas.jl)
  reevaluates the gas energy equation on the proposed Newton exit
  with exactly the same held H₂ field. For each shell divide the
  absolute residual power times stage duration by shell mass times
  sound speed squared. Compare its maximum to the configured thermal
  line tolerance of 10⁻⁶. Using this tolerance for the gas solve is
  a hypothesis because the two errors have the same units and scale.
  It is not an independently established accuracy requirement.
  A failed correction check continues iterating. A stalled solve
  that fails the check returns failure.

The [exit log](exits.csv) counts the extra residual checks, including
unsuccessful exits. After fresh line transfer, add the signed change
in H₂ losses in the same units to the signed held gas residual before
taking the maximum. The [stage table](energy.csv) records both norms
and which stages the solver retained. This decomposition uses separate
gas and radiation equations and explicitly rejects thermalized rows.
The new test applies to the held residual only. All existing accuracy
and line coupling tests remain in force.

## Work at matched durations

Cap the initial proposal at the original accepted duration. Each
control reproduces the reference stage data and measured fields.
[GMRES counts](work.csv) exclude retries avoided by this initial cap.
The [imbalance](checked.csv) is the sum of absolute step energy defects
after the existing infrared surface correction, divided by integrated
H₂ escape. A local gas error can be hidden in this global sum.

| Step | Change | GMRES | Maximum held gas error | Imbalance / escape |
|---:|---|---:|---:|---:|
| 86 | Control or gas check | 592 | 1.18 × 10⁻¹³ | 7.24 × 10⁻¹¹ |
| 86 | Projection | 470 | 2.06 × 10⁻⁶ | 1.56 × 10⁻⁶ |
| 86 | Both | 685 | 1.18 × 10⁻¹³ | 9.93 × 10⁻¹¹ |
| 92 | Control or projection | 519 | 1.29 × 10⁻⁵ | 1.47 × 10⁻⁵ |
| 92 | Gas check | 1,402 | 9.87 × 10⁻¹⁴ | 7.45 × 10⁻¹⁰ |
| 92 | Both | 616 | 8.95 × 10⁻¹⁰ | 7.22 × 10⁻¹⁰ |

At 92 projection reduced the extra corrections requested by the gas
check from nine to two. With both changes the peak after refreshing
the lines was 1.28 × 10⁻⁹. The maximum temperature difference from the
control was 0.0103 K. The maximum relative density difference was
9.70 × 10⁻⁶. Integrated escape increased by 1.92 parts per million.

On the original **uncapped** proposals both changes together turned
the stage failures at 86 and 92 into time-error retries. All attempts
cost 1,710 and 2,643 GMRES iterations respectively, compared with
2,108 and 1,957 originally. At 86 one of six projected searches
needed the secondary fit for negative energy corrections. Both
accepted clocks differ from the originals. No pointwise differences
are reported across those clocks.

## Refinement over steps 114 and 115

The full proposal at 114 spans exactly the next two accepted steps.
One projected search suffices. The gas check requests no further
correction. From checkpoint 113 also advance the ordinary solver
to four equally spaced times, retaining its ability to reduce each
step. It takes four steps. Both words of the clock agree at the end.

| Path | GMRES including retries | Transfers | Maximum ΔT (K) | Maximum relative Δρ | Maximum absolute ΔxH₂ | Relative escape difference |
|---|---:|---:|---:|---:|---:|---:|
| Four subdivisions | 4,384 | 21 | — | — | — | — |
| Original two steps | 4,110 | 12 | 0.00840 | 9.96 × 10⁻⁶ | 1.14 × 10⁻⁶ | +14.1 ppm |
| One projected step | 2,251 | 6 | 0.00994 | 4.51 × 10⁻⁵ | 5.65 × 10⁻⁶ | +76.8 ppm |

[Differences](matched.csv) use the four subdivisions as a reference.
The 45.2% reduction in linear work comes with a larger time
discretization difference in density, H₂ and integrated loss.
The imbalance relative to escape drops from 1.30 × 10⁻⁵ to
6.35 × 10⁻⁸, so that metric alone would miss the tradeoff.
The refined solution is itself subject to solver and transport errors.

## Does the proposed weak-group constraint improve fluxes?

The [Wien guard](../../through96/wien/README.md) isolates one
condition in `5c940226`. Test the measured flux against the
[fully thin flux equation](../lw/README.md) at identical physical
clocks. The scaled gap is the maximum of the local normalized errors.
Power is the maximum absolute luminosity discrepancy over eligible
faces. The two maxima need not occur on the same face.

| Step | Method | GMRES | Scaled gap | Power (erg/s) |
|---:|---|---:|---:|---:|
| 86 | Control | 592 | 8.53 × 10⁻⁵ | 8.99 × 10¹⁵ |
| 86 | Wien guard | 141 | 3.02 × 10⁻⁴ | 6.47 × 10¹⁹ |
| 86 | Projection and gas check | 685 | 4.29 × 10⁻⁶ | 5.08 × 10¹³ |
| 92 | Control | 519 | 8.75 × 10⁻⁵ | 4.40 × 10¹¹ |
| 92 | Wien guard | 279 | 4.42 × 10⁻⁴ | 1.09 × 10¹⁵ |
| 92 | Projection and gas check | 616 | 3.91 × 10⁻³ | 1.23 × 10¹⁷ |

The guard saves work while worsening both [flux metrics](band.csv)
in both cases. At 92 the combined trial achieves a small material
error while the flux at face 36 is 2.09 × 10⁻¹⁸ erg cm⁻² s⁻¹
against a target of 3.65 × 10⁻¹⁵. The gas check alone has a
scaled gap of 2.55 × 10⁻⁷ at its worst face. A better gas solve
does not guarantee a consistent band solution.

At 67 neither correction activates and all 13 violations of
the necessary flux bound persist. At 93 combining the changes
costs 638 linear iterations versus 541. The global imbalance
falls from 8.13 × 10⁻⁶ to 1.52 × 10⁻⁹ of escape. The number of
bound violations drops from three to one, still a factor of 3.91
above the bound. Keep these variants separate from production.

Time refinement can expose the same failure. At the end of the
first three quarters of the interval from 113 through 115, no
eligible face exceeds the bound. At the final quarter five do.
At face 34, τ = 0.00663, the larger adjacent energy density is
8.21 × 10⁻³¹ erg cm⁻³. The measured flux is +4.61 × 10⁻¹⁶
erg cm⁻² s⁻¹. The equation requires −2.05 × 10⁻²². The ratio
to the bound is 18,717. The [individual faces](quarter-lw.csv)
are from a separate evaluation of each native checkpoint.
The index 117 here counts four subdivisions from 113. Its physical
time equals reference step 115. Improving the band solution requires
checking energy and flux together. Clipping this flux would change
the energy balance of its adjacent shells.

## Reproduction

Use the [parent environment](../README.md#reproduction), pinned
solver and input tables, schedule and a fresh OUT. For an audit from
saved data unpack the recorded stages and add the native restart
bundles needed for these intervals. The checker rebuilds the angular
state from the retained source history. It verifies the digest,
the original step data, both clock words and the exact methods for
each branch. HDF5 files may differ in metadata when regenerated.

```bash
set -eo pipefail
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
n="$r/through96"
v="$r/through120"
e="$v/energy"
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
series="$OUT/read-energy"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$series"
cp "$v/restart.csv" "$series/"
for k in 66 67 93 113 114 115; do
    cp -R "$v/checkpoint-$k" "$series/"
done
for k in 85 86 91 92; do
    cp -R "$n/checkpoint-$k" "$series/"
done
audit_energy() {
    local trials="$1" result="$2"
    "${j[@]}" test/check_stream_energy.jl "${inputs[@]}" "$series" "$result" \
        "$trials/gas-match" "$trials/gas-free" "$trials/gas-late" "$trials/gas-band" \
        --quarters="$n/projection/quarter" --quarters="$trials/quarters114" \
        --wien="$n/wien/matched"
    for table in checked matched energy work band exits; do
        cmp "$e/$table.csv" "$result/$table.csv"
    done
}
audit_energy "$e" "$OUT/check-energy"
```

To repeat the solves, continue in the same shell. The duration for
the last subdivision comes from the full proposal. Only the clock
and duration are read from that row. The initial state is always
the reference checkpoint at 113. Each command uses one Julia thread
and one BLAS thread.

```bash
run_projection() {
    local modes="$1" dest="$2"
    shift 2
    "${j[@]}" scripts/cloud_stream_projection.jl --modes="$modes" \
        "${inputs[@]}" "$series" "$OUT/$dest" "$@"
}
run_projection control,held,fixed,combined gas-match 86 92
run_projection free_combined gas-free 86 92
run_projection free,free_combined gas-late 114
run_projection control,combined gas-band 67 93
mkdir "$OUT/interval114"
cp -R "$series/checkpoint-113" "$OUT/interval114/"
cp "$OUT/gas-late/114/free/steps.csv" "$OUT/interval114/"
"${j[@]}" scripts/cloud_stream_subdivide.jl "${inputs[@]}" \
    "$OUT/interval114" "$OUT/quarters114" 4 114
audit_energy "$OUT" "$OUT/recheck-energy"
```

Cross-check the reference metrics against the explorer. For the
four-substep interval, extract only the native state using HDF5
tools and evaluate the flux equation through the standalone audit.

```bash
python3 -B - "$v/lw/summary.csv" "$e/band.csv" <<'PY'
import csv, sys
with open(sys.argv[1]) as f:
    history = {int(r['step']): r for r in csv.DictReader(f)}
with open(sys.argv[2]) as f:
    seen = set()
    for trial in csv.DictReader(f):
        mode = trial['mode']
        if mode not in ('original', 'through115', 'control'):
            continue
        k = 115 if mode == 'through115' else int(trial['step'])
        for a, b in [('thin', 'faces'), ('violations', 'above_one'),
                     ('power', 'peak_gap'), ('bound', 'peak_ratio')]:
            assert float(trial[a]) == float(history[k][b]), (k, mode, a)
        seen.add(k)
    assert seen == {67, 86, 92, 93, 114, 115}
PY
q="$OUT/native-quarter";mkdir "$q"
for k in 114 115 116 117;do
    h5dump -b NATIVE -d /native -o "$q/$k.h5" "$e/quarters114/114/checkpoint-$k/stream.h5" >/dev/null
done
"${j[@]}" scripts/thin_flux.jl --tables="$TABLES" "$Y" "$q/results" "$q/"*.h5
awk -F, 'NR == 1 || $5 == 3' "$q/results/faces.csv" >"$q/quarter-lw.csv"
cmp "$q/quarter-lw.csv" "$e/quarter-lw.csv"
python3 -B - "$q/results/faces.csv" "$e/band.csv" <<'PY'
import sys, csv
with open(sys.argv[1]) as f:
    rows = [r for r in csv.DictReader(f) if r['group'] == '3']
with open(sys.argv[2]) as f:
    last, = [r for r in csv.DictReader(f) if (r['step'], r['mode']) == ('114', 'quarter')]
for k in range(114, 118):
    ratios = {}
    for r in rows:
        if int(r['step']) != k:
            continue
        bound = 2.99792458e10 * max(float(r['left']), float(r['right']))
        if bound:
            ratios[int(r['face'])] = abs(float(r['flux']) + float(r['bath'])) / bound
    peak = max(ratios, key=ratios.get)
    failures = sum(x > 1 for x in ratios.values())
    print(k, peak, ratios[peak], failures)
assert ratios[peak] == float(last['bound']) and failures == int(last['violations'])
PY
```
