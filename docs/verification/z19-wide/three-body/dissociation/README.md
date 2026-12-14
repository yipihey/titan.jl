# Dissociation and line cooling

At the Run 56 [centre](central.csv) the magnitude of the negative
neutral three-body [binding term](binding.csv) first exceeds the
net line loss in this interval at step 180. At 186 the respective
rates are −528.1 and −122.0 erg g⁻¹ s⁻¹ in the gas heating convention.
The central molecular fraction has fallen to 95.47% at 1,826 K.
These terms alone do not predict the temperature change.

The [connected destruction region](integrated.csv) reaches 44 shells
at 186, enclosing 0.2492 M☉ within 1.3951e14 cm. The
[full-precision endpoint calculation](sources.csv) gives a central
chemical change of −3.405e−10 s⁻¹. Transport contributes less than
6e−19 s⁻¹ there. The whole cloud still gains 1.768e47 molecules/s
from chemistry. The mobile history check covers 17 endpoints from
170 to 186. See the [first reversal](../destruction/README.md).
The separate [reaction cycle audit](../hd-cycle/README.md) limits
the interpretation of these high-density results.

The [largest diameter optical depth](check.csv) reaches 1,240 at
186, with 114 lines at or above unity. Replaying [line transfer](refinement.csv)
with 400 rays and eight frequency samples per minimum velocity
width reduces escape relative to the 100-ray production sampling
by 0.330% at 180 and 0.327% at 186. Relative to the intermediate
200-ray result both differences are under 0.10%. Doubling frequency
sampling alone at 100 and 200 rays gives relative changes under
1.9e−11. At 186 the largest relative [shell loss change](profile.csv)
is 0.6035% in zone 41. The production transfer returns 4.53e31 erg/s
by continuum absorption against 1.865e36 erg/s escaping in H₂.
The net gas loss already credits this return.

[Steps 176–186](solver.csv) cost 744 s with 13,312 GMRES iterations
and 150 transfers without retries. The signed [energy imbalance](lines.csv)
sums to +3.92e40 erg or 0.00745% of escaped H₂ energy.

## Reproduce

Follow the [line protocol](../trapping/README.md#reproduce) and
[central chemistry setup](../destruction/README.md#reproduce).

```sh
b=docs/verification/z19-wide/three-body/dissociation
p="$check/through-186"
s="$check/depth186"
x="$check/parcel186"
python3 -B scripts/cloud_prefix.py "$RUN" 186 "$p" --extend
cat "$check/through-175/prefix.sha256" "$b/prefix.sha256" | cmp - "$p/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/line_depths.jl "$TABLES" "$s" "$RUN" 171 186
mkdir "$s/combined"
(cat "$check/depth170/combined/lines.csv"; tail -n +2 "$s/lines.csv") > "$s/combined/lines.csv"
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$p" "$s/combined" > "$s/check.csv"
awk -F, 'NR==1||$1>=171' "$s/check.csv" | cmp - "$b/check.csv"
q="$check/quadrature186"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/line_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$q" 180 186
cmp "$q/refinement.csv" "$b/refinement.csv"
cmp "$q/profile.csv" "$b/profile.csv"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
for f in lines solver
do
  awk -F, 'NR==1||$1>=176' "$p/$f.csv" | cmp - "$b/$f.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 176 186 | cmp - "$b/central.csv"
for kind in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$RUN" 176 186 --zone "$kind" | cmp - "$b/$kind.csv"
done
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_convection.jl "$TABLES" "$x" "$RUN" 176 177 178 179 180 181 182 183 184 185 186
python3 -B scripts/cloud_central_h2.py "$RUN" "$x/convection.csv" | cmp - "$b/sources.csv"
(cat "$check/parcel175/convection.csv"; tail -n +2 "$x/convection.csv") > "$x/combined.csv"
node test/explorer_destruction.cjs "${URL}?run=run56" "$x/combined.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 186 "$p"
```
