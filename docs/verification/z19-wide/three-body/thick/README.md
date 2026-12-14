# H₂ transport at increasing optical depth

Run 56 reaches 5.85e11 hydrogen nuclei per cm³ and 1,184 K at
the [centre](central.csv) of step 161. At this point 88.70% of the
hydrogen nuclei are bound in H₂. The [neutral three-body binding
power](binding.csv) is 84.01% of the local H₂ line losses and 77.60%
of line losses integrated over the cloud. These are instantaneous
diagnostics. The explorer history matched the offline calculation
through step 161 with a maximum relative power difference of 2.20e−6
or less over 300 shell comparisons.

The [independent opacity check](check.csv) extends the [previous
series](../molecular/README.md) from 154 through step 161. Line 23
remains the deepest across the diameter. At step 161 the escaping
luminosity is 38.55% of spontaneous power evaluated at the stored
populations. This ratio does not describe the escape of a particular
line or shell.

| Step | Peak τ | Lines with τ ≥ 1 | Escape (erg/s) | Change from 100 rays | Change from 200 rays | Largest shell change from 100 rays |
|---:|---:|---:|---:|---:|---:|---:|
| 156 | 25.10 | 24 | 7.7873e35 | −0.2514% | −0.0641% | 0.5111% in zone 53 |
| 160 | 49.17 | 34 | 1.0620e36 | −0.3047% | −0.0805% | 0.5620% in zone 52 |
| 161 | 56.44 | 36 | 1.1221e36 | −0.3121% | −0.0830% | 0.5639% in zone 52 |

The [production quadrature](refinement.csv) uses 100 rays and 63
velocity bins and reproduces the saved populations exactly. Changes
compare the 400-ray, 243-bin calculation with the production result
or with 200 rays and 123 bins, holding gas profiles fixed. At fixed
100 or 200 rays changing from 63 to 123 bins alters escaping power
by less than 1.8e−11 relative. The [shell changes](profile.csv) are
absolute changes in net shell power divided by the absolute power
in the same production shell. The angular sampling effect has grown
since step 154. These comparisons leave spatial and evolutionary
errors open.

The seven [accepted steps](solver.csv) used 1,255 s, 26,881 GMRES
iterations and 220 transfers without retries. The signed [total
energy imbalance](lines.csv) sums to +2.27e41 erg, 0.00771% of
the 2.945e45 erg escaped in H₂.

## Reproduce

Use the [previous setup](../molecular/README.md#reproduce), including
the step 154 depth table and the step 156 [prefix](../cost156/README.md).

```sh
b=docs/verification/z19-wide/three-body/thick
d="$check/through-161"
s="$check/depth161"
python3 -B scripts/cloud_prefix.py "$RUN" 161 "$d" --extend
cat "$check/through-156/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/line_depths.jl "$TABLES" "$s" "$RUN" 155 161
mkdir "$s/combined"
(cat "$check/depth154/combined/lines.csv"; tail -n +2 "$s/lines.csv") > "$s/combined/lines.csv"
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$d" "$s/combined" > "$s/check.csv"
awk -F, 'NR==1||$1>=155' "$s/check.csv" | cmp - "$b/check.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 155 161 | cmp - "$b/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 1 161 --zone binding > "$d/all-binding.csv"
awk -F, 'NR==1||$1>=155' "$d/all-binding.csv" | cmp - "$b/binding.csv"
node test/explorer_binding.cjs "${URL}?run=run56&view=binding" "$d/all-binding.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
for file in lines solver
do
  awk -F, 'NR==1||$1>=155' "$d/$file.csv" | cmp - "$b/$file.csv"
done
q="$check/quadrature161"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/line_refinement.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$q" 156 160 161
cmp "$q/refinement.csv" "$b/refinement.csv"
cmp "$q/profile.csv" "$b/profile.csv"
```
