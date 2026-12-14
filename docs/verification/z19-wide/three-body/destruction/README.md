# Central H₂ formation turns to net destruction

The central molecular fraction in Run 56 has a sampled maximum at
step 173. Between 173 and 174 the net neutral three-body rate changes
sign. Most hydrogen remains molecular. This transition alone does
not identify a hydrostatic core or a second collapse.

| Step | T (K) | H nuclei in H₂ | Net neutral rate | Net rate, all channels | Central shells losing H₂ | Enclosed gas (M☉) |
|---:|---:|---:|---:|---:|---:|---:|
| 173 | 1,503.1 | 99.0844% | +41.15 | +41.29 | 0 | 0 |
| 174 | 1,524.3 | 99.0772% | −76.03 | −75.84 | 40 | 0.00712 |
| 175 | 1,535.3 | 99.0359% | −160.48 | −160.24 | 41 | 0.01613 |

[Central rates](central.csv) count molecules per cm³ per second.
The [independent dilute-gas estimate](reverse.csv) uses the same
forward rates with detailed balance from the 258-level EOS partition
sum. At step 174 it gives 619.96 forward and 695.99 reverse. Replacing
the molecular partition sum with the full line list gives 697.27
reverse. Both place the sign change in the same interval. The
[method and assumptions](../../../continuum/gain/coupled/long/chemistry/dissociation/README.md)
include the chosen spin weights and binding energy.

The [gas replay](sources.csv) gives −2.083e−11 s⁻¹ for the chemical
contribution to the central fraction at 175. Advection adds
7.56e−21 s⁻¹ after removing the change in cell mass. Mixing is zero.
The [profile estimate](transport.csv) agrees within its export error.
These are instantaneous values at a fixed location. Different
timestepping can move the apparent peak. In particular the
[step 175 solver](solver.csv) had a Newton rejection.

Across the [whole cloud](integrated.csv), chemistry still forms
1.826e47 molecules/s net at 175. The connected central region
destroys 7.225e43 molecules/s. The [edge](edge.csv) lies between
zones 41 and 42 at 6.4265e13 cm. The [neutral binding contribution](binding.csv)
changes from +12.06 to −33.53 erg g⁻¹ s⁻¹ at the centre from 173
to 175. Resolved H₂ lines still cool there at 153.76 erg g⁻¹ s⁻¹.
The dissociation energy is included in the equation of state.

## Reproduce

Use the [step 170 environment](../trapping/README.md#reproduce) and
an empty destination. For the browser check use the Run 56 explorer
with data through at least step 175.

```sh
b=docs/verification/z19-wide/three-body/destruction
d="$check/through-175"
x="$check/parcel175"
python3 -B scripts/cloud_prefix.py "$RUN" 175 "$d" --extend
cat "$check/through-170/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
awk -F, 'NR==1||$1>=171' "$d/solver.csv" | cmp - "$b/solver.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 170 175 > "$d/central.csv"
cmp "$d/central.csv" "$b/central.csv"
for kind in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$RUN" 170 175 --zone "$kind" | cmp - "$b/$kind.csv"
done
part=docs/verification/continuum/gain/coupled/long/chemistry/dissociation
python3 -B scripts/cloud_dissociation.py "$TABLES" "$part/dunham.csv" "$d/central.csv" | cmp - "$b/reverse.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_convection.jl "$TABLES" "$x" "$RUN" 170 171 172 173 174 175
awk -F, 'NR==1||($2>=39&&$2<=43)' "$x/convection.csv" | cmp - "$b/edge.csv"
python3 -B scripts/cloud_central_h2.py "$RUN" "$x/convection.csv" | cmp - "$b/sources.csv"
python3 -B scripts/cloud_central_h2.py "$RUN" --profiles 170 175 | cmp - "$b/transport.csv"
node test/explorer_destruction.cjs "${URL}?run=run56" "$x/convection.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 175 "$d"
```
