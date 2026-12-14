# A change in the deepest H₂ line

Between steps 162 and 163 the maximum optical depth at systemic
velocity along the central diameter shifts between two rotational
transitions in the ground vibrational state. The [two line records](two-lines.csv)
give the depths below. The [independent calculation](check.csv) uses
the saved populations and raw transition data for all 231 lines.

| Step | J = 5 → 3, 9.665 μm | J = 7 → 5, 6.910 μm | Number with τ ≥ 1 |
|---:|---:|---:|---:|
| 162 | 65.692 | 64.147 | 37 |
| 163 | 74.502 | 74.611 | 38 |
| 170 | 173.196 | 205.631 | 62 |

The difference at step 163 is only 0.15%. The crossing step depends
on the trajectory. These are depths at a single frequency per line.
The [central gas](central.csv) at step 170 has T = 1,416.07 K,
5.163e12 H nuclei per cm³ and 98.38% of those nuclei in H₂. The
[neutral binding power](binding.csv) is 44.25% of the line loss at the
centre and 78.27% integrated over the cloud.

## Accuracy and work

The [fixed-state refinement](refinement.csv) again recovered the
archived level populations exactly at the production settings. At
steps 164 and 170, 400 rays with eight samples per minimum velocity
width give 0.3270% and 0.3329% less escaping power than 100 rays with
two samples per width. Against 200 rays with four samples per width,
the changes are −0.0890% and −0.0939%. Doubling frequency sampling
alone on either coarser ray grid changes escaping power by less than
4.5e−11 relative. The largest [fractional shell changes](profile.csv)
relative to production are 0.5604% in zone 51 and 0.5300% in zone
49. These checks leave the spatial resolution unchanged.

[Steps 162–170](solver.csv) required 1,639 s, 33,148 GMRES iterations
and 298 transfers with no retries. The [energy imbalance](lines.csv)
sums to +1.219e41 erg or 0.00607% of the escaped H₂ energy.
[Convection diagnostics](../parcels/README.md) use a separate
fixed-state calculation. No change to either the radiation or
the convection solver enters this trajectory.

## Reproduce

Use the [step 161 depth records](../thick/README.md#reproduce)
and the [164-step prefix](../parcels/README.md#reproduce).

```sh
b=docs/verification/z19-wide/three-body/trapping
d="$check/through-170"
s="$check/depth170"
python3 -B scripts/cloud_prefix.py "$RUN" 170 "$d" --extend
cat "$check/through-164/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/line_depths.jl "$TABLES" "$s" "$RUN" 162 170
mkdir "$s/combined"
(cat "$check/depth161/combined/lines.csv"; tail -n +2 "$s/lines.csv") > "$s/combined/lines.csv"
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$d" "$s/combined" > "$s/check.csv"
awk -F, 'NR==1||$1>=162' "$s/check.csv" | cmp - "$b/check.csv"
awk -F, 'NR==1||$2==23||$2==34' "$s/lines.csv" | cmp - "$b/two-lines.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 165 170 | cmp - "$b/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 162 170 --zone binding | cmp - "$b/binding.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
for file in lines solver
do
  awk -F, 'NR==1||$1>=162' "$d/$file.csv" | cmp - "$b/$file.csv"
done
q="$check/quadrature170"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/line_refinement.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$q" 164 170
cmp "$q/refinement.csv" "$b/refinement.csv"
cmp "$q/profile.csv" "$b/profile.csv"
```
