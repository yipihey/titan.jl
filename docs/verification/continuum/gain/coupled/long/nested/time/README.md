# Pressure reversal under time refinement

The two 100-shell [spectral calculations](../../README.md) end this
comparison at exactly 16516135376983.941 seconds. Their initial states
and boundary data agreed. Only the time controller tolerance changed
in the solver configuration. The earlier target also shortens the
last step of the tighter calculation. The extended run continues
independently past the reference step.

| Quantity | 0.005 | 0.0025 |
|---|---:|---:|
| Accepted steps | 93 | 128 |
| Central temperature (K) | 112.090 | 110.276 |
| Central density (g cm⁻³) | 2.36349e−21 | 2.39862e−21 |
| Peak density zone | 81 | 80 |
| Escaped H₂ energy (erg) | 9.309908e45 | 9.309873e45 |
| Recomputed energy imbalance / escaped | 5.439e−7 | 2.442e−7 |
| Solver seconds excluding first call | 1,026 | 1,442 |

The [integrated line energy](intervals.csv) changed by −3.67 parts per
million. The [central values](centre.csv) were more sensitive. Central
temperature fell by 1.62% and central density rose by 1.49%. Both
changes are relative to the original run. The maximum absolute
temperature difference anywhere on the mesh was 1.8132 K. The
[relative mass-weighted temperature difference](differences.csv) of
3.62e−6 understates the change in the centre because most of the
mass is farther out. The tighter run used 40.5% more solver time
after the first call. Its peak resident memory was 6.37 GB including
compilation.

Use the pressure moment divided by the magnitude of the gravity
moment over the inner 80 shells, with positive outward. Its maximum
sampled value was +4.4267 at 353,176 yr on the [original grid of
times](../../fixed.csv) and +4.4260 at 350,758 yr with [tighter
control](fixed.csv). The last reversal from outward to inward lies
between 455,779 and 468,365 yr in the first history and between
459,396 and 462,595 yr in the second. The brackets overlap. The
final ratios were −3.2522 and −3.2581. At the same time the ratios
in the larger 85-shell region were +0.8780 and +0.8812.

Agreement of integrated moments does not extend to all [individual
faces](forces.csv). At the outer face of shell 74 the pressure
acceleration changed from −1.701e−9 to −4.037e−10 cm s⁻². The net
acceleration stayed inward at −4.767e−9 and −3.234e−9 cm s⁻².
Two time tolerances cannot establish convergence order or remove
the [initial spatial uncertainty](../README.md).

## Reproduction

Use the run commands in the spectral report. BASE is the original
100-shell run. TIME is the independent run with tolerance 0.0025.
Use analysis revision 3866981 and a new output directory. The
[checksums](checksums.sha256) identify the tighter run. The parent
report covers the reference through the required step.

```sh
julia --project=. scripts/compare_clouds.jl --reference-step=93 --refine-time "$OUT" "$BASE" "$TIME"
python3 -B scripts/compare_cloud_forces.py "$BASE" 93 "$TIME" 128 > "$OUT/forces.csv"
python3 -B scripts/force_window.py "$TIME" 1 128 --shells 80 85 88 > "$OUT/fixed.csv"
python3 -B scripts/cloud_centre.py "$TIME" 1 128 > "$OUT/centre.csv"
```

For the next halving use the same run settings and tables.

```sh
bin/titan run z19 --nz 100 --rtol 0.00125 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 16516135376983.941 --wall 10800 --out "$D/z19-spectral-r93-t00125"
```

The [second halving](quarter/README.md) reached this exact time in
173 steps. The pressure reversal persists, but the shell 74 pressure
gradient and the peak density location still depend on the time control.
