# Optical depth across all rays of an H₂ line

Every individual H₂ line has |τ| below 0.552 on every ray through
[Run 60](../README.md) at the 168 saved times through step 167.
The largest [systemic depth](chords.csv) is 0.536841 at step 167,
for the 9.665 μm transition from (v, J) = (0, 5) to (0, 3). At the
same time the central fraction of hydrogen nuclei in H₂ is
[0.10230](central.csv), up from 0.09856 one step earlier. The
[central binding power](binding.csv) reaches 82.87% of the central
line loss. A depth below unity does not imply negligible reabsorption.
The calculation still uses full line transfer.

## Bound and independent check

At each shell, take the absolute peak absorption coefficient of the
line, including stimulated emission. A Doppler shift cannot increase
its local magnitude above this peak. Calculate two upper bounds.

1. Sum each shell's peak times its longest possible path, tangent to
   its inner face. These chords generally require different rays.
2. Replace every shell's peak by the largest absolute peak at that
   radius or farther out. The resulting profile is nonincreasing.
   It is a sum of concentric uniform spheres with nonnegative weights,
   each with its largest column through the centre. Use the diameter
   column of this [envelope](../../../../scripts/cloud_columns.py).

Use the smaller bound for each transition before maximizing over
transitions. The first bound alone reaches unity at step 160 and is
1.538 at step 167. The combined bound is 0.55126 at step 167.
It applies to piecewise uniform shells and the thermal Gaussian used
by the solver. It excludes the continuum and contributions from other
lines. It gives no bound between saved times. These values are
floating-point estimates of analytical bounds.

The [independent reconstruction](../../../../scripts/check_line_depths.py)
uses ExoMol transition rates, statistical weights, the 63 saved level
populations and the molecular density. Across 38,808 transition records,
the maximum absolute error relative to the peak absolute value per
spectrum stays below 1.75e−15 for the static and moving diameters,
tangent bound and spontaneous power compared with the Julia calculation.
Only copies of face velocities use the exact regular origin in this
diagnostic. The [inner mass coordinate](molecular.csv) retains its
small departures from zero.

In [Run 57](chords57.csv) the combined bound is 0.97508 at step 154.
At step 155 it reaches 1.31695 and two transitions have systemic
depth at least one. The strongest reaches 1.27487. This brackets
the first occurrence among saved states. The original [systemic
spectrum checks](../../z19-density/molecular/README.md) reproduce
exactly. Step numbers across runs refer to distinct physical ages.

## Reproduce

Use the original Z and RUN directories for 60 and 57, their matching
solver checkouts SOLVER (`f9eb08e3`) and SOLVER57 (`900a318f`), the
same TABLES and a fresh OUT. Run from the verification checkout in Bash.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/line-depth"
mkdir "$OUT"
dir="$OUT/through167"
python3 -B scripts/cloud_prefix.py "$Z" 167 "$dir" --extend
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth}/prefix.sha256 | cmp - "$dir/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 158 167 > "$dir/molecular.csv"
python3 -B scripts/cloud_cost.py "$dir" 157 167 > "$dir/total.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 158 167 > "$dir/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 158 167 --zone binding > "$dir/binding.csv"
for k in solver diagnostics conservation h2_stages lines radiation_budget radiation_midpoints
do
  awk -F, 'NR==1 || $1+0>157' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
for k in molecular binding central total
do
  cmp "$dir/$k.csv" "$p/$k.csv"
done
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_CPU_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
"${j[@]}" --project="$SOLVER" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$Z" 0 167
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth" --chords | cmp - "$p/chords.csv"
pin="$OUT/ref57"
python3 -B scripts/cloud_prefix.py "$RUN" 164 "$pin" --extend
cat docs/verification/z19-density/{startup,continuation,crossing,origin,fallback,thermo,molecular}/prefix.sha256 | cmp - "$pin/prefix.sha256"
"${j[@]}" --project="$SOLVER57" scripts/line_depths.jl "$TABLES" "$OUT/depth57" "$RUN" 0 164
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$pin" "$OUT/depth57" --chords | cmp - "$p/chords57.csv"
cut -d, -f1-9,16 "$p/chords57.csv" | cmp - docs/verification/z19-density/molecular/check.csv
python3 -B test/test_check_line_depths.py
```
