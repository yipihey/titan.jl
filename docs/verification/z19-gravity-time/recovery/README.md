# Energy errors and cost from step 173 through step 193

Over [69.548 simulated years](interval.csv) the live solver took
1,194.22 seconds. Six steps with retries account for 729.08 s
including their successful attempts. Steps 174–177 used backward
Euler. [Steps 178–193](solver.csv) used TR-BDF2. The [central gas](central.csv)
reached 740.38 K and 1.9610e−14 g/cm³ at step 193. A fraction 0.13720
of hydrogen nuclei were in H₂. The [neutral three-body binding power](binding.csv)
was 86.45% of the line loss at the centre and 25.95% across the grid.

The signed energy error was −3.29725e39 erg. All 20 step errors
were negative. The absolute sum was 11.0745 parts per million of
the 2.97734e44 erg escaping in H₂ lines. [Step 175](../fallback/README.md)
and [step 179](lines.csv) account for 97.93% of the absolute sum.
The largest error, −1.94930e39 erg at step 179, occurred after the
return to TR-BDF2. The comparison scale does not attribute the
imbalance to the H₂ physics.

[Exact replays](exits/README.md) trace both outliers to the final
material solve after a line field update.
The [projected rescue experiment](projection/README.md) compares the
same interval with larger steps and checks endpoint profiles and rays.

## Mobile comparison

The [browser test](../../../../test/explorer_interval_energy.cjs)
pinned step 193 and selected 173 in Run 60 through Funnel. It checked
all 20 step ratios in History CSV and the signed and absolute sums,
peak and H₂ normalization in Interval CSV against conservation.csv.
The [numeric values](mobile.json) exclude the text identifiers.
The time sum and clock difference differ by one Float64 spacing.
The wall time of 1,194.24 s comes from the lower precision perf.csv.
Missing energy records leave the affected totals unavailable.

## Reproduce

Use the [Run 60 environment](../README.md) with a fresh OUT in Bash.
The mobile test needs the managed run at the indicated URL with
at least 194 saved frames.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/recovery"
dir="$OUT/through193"
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py "$Z" 193 "$dir" --extend
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback,recovery}/prefix.sha256 | cmp - "$dir/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
for k in solver diagnostics h2_stages conservation radiation_budget radiation_midpoints lines
do
  awk -F, 'NR==1 || $1+0>177' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
python3 -B scripts/cloud_cost.py "$dir" 173 193 | cmp - "$p/interval.csv"
python3 -B scripts/cloud_cost.py "$dir" 173 177 193 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 178 193 | cmp - "$p/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 178 193 --zone binding | cmp - "$p/binding.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 178 193 | cmp - "$p/molecular.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 178 193 | cmp - "$p/acoustics.csv"
node test/explorer_interval_energy.cjs "${URL}?run=run60" "$Z/conservation.csv" | cmp - "$p/mobile.json"
```
