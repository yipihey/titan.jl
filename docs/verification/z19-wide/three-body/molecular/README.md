# A predominantly molecular centre in Run 56

The [central fraction](central.csv) 2 n(H₂)/n(H nuclei) rises
from 47.84% to 53.82% between steps 151 and 152. These are the
first saved endpoints bracketing one half. The crossing lies between
4,354,247.6 and 4,354,286.6 yr of simulated time. At step 154,
the centre has T = 1,001.21 K, 1.0464e11 hydrogen nuclei per cm³
and 64.37% of these nuclei in H₂. This remains cloud collapse.
No hydrostatic protostar has been demonstrated.

| Step | Central H₂ fraction | Maximum diameter τ | Lines with τ ≥ 1 | H₂ luminosity (erg/s) |
|---|---:|---:|---:|---:|
| 147 | 0.2888 | 3.11 | 8 | 2.536e35 |
| 151 | 0.4784 | 8.32 | 15 | 4.288e35 |
| 152 | 0.5382 | 10.82 | 19 | 4.958e35 |
| 154 | 0.6437 | 16.89 | 23 | 6.331e35 |

[Depths and luminosities](check.csv) use the same definitions as
the [earlier check](../opacity/README.md). Line 23 remains deepest.
At step 154 the total instantaneous escaping power is 61.13% of
spontaneous power at the stored populations. The [neutral binding
power](binding.csv) reaches 92.96% of net line losses at the centre
and 69.56% across the cloud. The [explorer check](../../../explorer/README.md#neutral-three-body-binding-power)
passed against the extended central history through step 154.

## Angular and frequency sampling

The [same frozen-gas test](../opacity/README.md#does-the-line-quadrature-resolve-this-transition)
reproduced the archived populations exactly at the production settings.
The relative changes below compare 400 rays and 243 velocity bins
with the production grid of 100 rays and 63 bins. For the last
column, start with 200 rays and 123 bins instead.

| Step | Escaping power | Largest fractional change in shell loss | Zone | Escaping power from intermediate grid |
|---|---:|---:|---:|---:|
| 152 | −0.1628% | 0.3814% | 54 | −0.0399% |
| 154 | −0.2107% | 0.4595% | 53 | −0.0527% |

At step 154, the [sum of absolute changes in shell powers](profile.csv)
is 0.2170% of the sum of absolute production losses. Varying
only frequency sampling from two to four samples per minimum width
changes total escaping power by less than 5e−13 relative in both
[comparisons](refinement.csv). The sensitivity to angle increases
with optical depth over these samples. The finest result still
depends on the spatial grid and assumed shell profiles. The table
does not bound the accumulated error in the evolving cloud.

## Energy accounting and cost

For this run the [residual assembly](../../../../../src/hydro/ResidualAssembly.jl)
sets `analytic_h2` to false when the line field is present. The
[molecular IR source](../../../../../src/hydro/ZoneResponse.jl)
then includes HD and omits analytic H₂. The gas energy residual
receives the line loss times the shell volume once. The
[material loss](../../../../../src/kinetics/H2Material.jl)
has already credited continuum absorption. The separate binding
comparison never enters the solver.

[Steps 147–154](solver.csv) took 1,214 s, 27,841 GMRES iterations
and 147 line transfers with no step rejections. The [stage ledger](lines.csv)
reports +4.93e41 erg of total imbalance, 0.0123% of the 4.00e45 erg
escaped in H₂ lines. Stage-integrated energies and endpoint powers
have distinct time weights.

## Reproduce

Follow the [step 146 instructions](../opacity/README.md) with
the same environment, solver, inputs and earlier records.

```sh
b=docs/verification/z19-wide/three-body/molecular
d="$check/through-154"
s="$check/depth154"
python3 -B scripts/cloud_prefix.py "$RUN" 154 "$d" --extend
cat "$check/through-146/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/line_depths.jl "$TABLES" "$s" "$RUN" 147 154
mkdir "$s/combined"
(cat "$check/depth146/lines.csv"; tail -n +2 "$s/lines.csv") > "$s/combined/lines.csv"
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$d" "$s/combined" > "$s/check.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 147 154 --zone binding | cmp - "$b/binding.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 147 154 | cmp - "$b/central.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
for file in lines solver
do
  awk -F, 'NR==1||$1>=147' "$d/$file.csv" | cmp - "$b/$file.csv"
done
awk -F, 'NR==1||$1>=147' "$s/check.csv" | cmp - "$b/check.csv"
q="$check/quadrature154"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/line_refinement.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$q" 152 154
cmp "$q/refinement.csv" "$b/refinement.csv"
cmp "$q/profile.csv" "$b/profile.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 1 154 --zone binding > "$d/all-binding.csv"
node test/explorer_binding.cjs "${URL}?run=run56&view=binding" "$d/all-binding.csv"
```
