# A neutral H₂–HD cycle fails detailed balance

The [Run 95 branch comparison](join/README.md) isolates the separate
effect of the 2,000 K jump in neutral HD formation on the cost of a
coupled step.

**Keep Run 56 as a diagnostic.** The kinetic model assigns two
different equilibrium ratios to the same combination of species.
The difference matters when interpreting a small net H₂ source
that results from cancellation. Its effect on the trajectory is
unknown. No rate, state or solver tolerance changed in this test.
The [coupled follow-up](coupled/README.md) compares three individual
intervals, checks the free energy derivative and tests the thermal
limit using independent molecular partition functions.

## Test of consistency

At a common temperature let H, D, H₂ and HD denote number densities.
In [PrimordialNet](../../../../../src/kinetics/PrimordialNet.jl)
the two neutral three-body pairs use the dissociation constants

- K₂ = H² / H₂ at balance
- K_HD = H D / HD at balance

The exchange pair H₂ + D ⇌ HD + H balances when
k₅₄ / k₅₅ = HD H / (D H₂). Thus simultaneous detailed balance
requires k₅₄ / k₅₅ = K₂ / K_HD. In this code both dissociation
constants share their temperature and density prefactor. Their
ratio is exp[(4.51383 − 4.478007) eV / (k_B T)]. This relation
follows from the implemented constants and does not establish
that either constant is physically correct. The [audit](../../../../../scripts/cloud_hd_cycle.jl)
checks that the molecular availability guards are inactive.

At step 195 the exchange fits give 3.9887 and the two association
pairs require 1.2217, a factor of 3.2649 apart. The discrepancy
already exists below 2,000 K. Separately, evaluating the two
branches of k₅₄ at 2,000 K gives 2.49619e−11 and 2.34625e−11 cm³/s,
a downward jump of 6.01%. No causal link to the [retries](solver.csv)
is established.

## Size in Run 56

[Central rates](cycle.csv) are signed molecules cm⁻³ s⁻¹. Exchange
is positive toward HD and includes the ionic exchange as well.
The net columns include all channels. Three-body rates include
the reverse reaction. These are instantaneous saved states.

| Step | T (K) | H₂ three-body | Exchange toward HD | HD three-body | Net H₂ | Net HD |
|---:|---:|---:|---:|---:|---:|---:|
| 190 | 1,953 | −62,525 | +78,060 | −78,061 | −139,892 | −1.33 |
| 191 | 1,992 | +75,234 | +276,695 | −276,699 | −200,125 | −3.55 |
| 195 | 2,076 | +4.29635e6 | +4.45889e6 | −4.45889e6 | −156,629 | −2.70 |
| 200 | 2,182 | +3.66289e8 | +3.60306e8 | −3.60306e8 | +6.04728e6 | +130 |
| 210 | 2,835 | +1.227573e14 | +1.227625e14 | −1.227625e14 | −5.26814e9 | −138,108 |

At 195 the exchange is 28.5 times the magnitude of net H₂ loss
and 2.99e−5 of the gross forward H₂ three-body rate. Nearly all
the HD made by exchange dissociates again. At 200, 93.44% of the
H nuclei at the centre are molecular, up from 92.03% at 195.
The [history](central.csv) includes both signed and gross rates.
The size of a circulation alone cannot predict a temperature or
abundance error. A closed cycle has no net stoichiometric change.

By step 210 the exchange is about 23,300 times the absolute net
H₂ rate and the fitted equilibrium ratio is 3.879 times the required
value. Use the stored net rate for quantitative work. Summing the
six separately rounded profile channels loses 0.0610% of the net
in this shell even though every channel passes its individual check.
The chemistry and its feedback on the energy equation remain
unverified in this regime.

## Fixed-background sensitivity

Hold H, H₂ and the ionic reservoirs fixed. Consider only the two
neutral pairs connecting D and HD. Their forward and reverse
coefficients per particle in s⁻¹ are e and f for exchange, a and
b for three-body association. With N = D + HD, stationarity gives
HD = N (e + a)/(e + f + a + b). The signed exchange current is
N (e b − f a)/(e + f + a + b). The relaxation time is the
reciprocal of this denominator. This calculation excludes H⁻,
photons, ionic exchange and transport.

At 195 this gives 4.45889e6 molecules cm⁻³ s⁻¹ and a 4.43e−5 s
relaxation time. With R = (k₅₄ / k₅₅)/(K₂ / K_HD), three separate
diagnostics replace f with f R, e with e / R, or b with b / R.
The first two give −169.2 molecules cm⁻³ s⁻¹ and reduce the
stationary HD density from 4.407e10 to 4.028e10 cm⁻³.
The last gives −56.7 and leaves HD near 4.407e10 cm⁻³. Residual
currents are allowed because the hydrogen reservoir is fixed away
from equilibrium. None of these choices is a recommended rate.
A correction needs a common thermodynamic convention for H₂ and HD,
an audit of the ionic and radiative channels, and a coupled replay
starting before the discrepancy becomes important.

## Reproduce

Use the [Run 56 environment](../../README.md) and
[step 186 prefix](../dissociation/README.md#reproduce). The
[check](../../../../../test/check_hd_cycle.py) matches the reconstructed
neutral, exchange and total H₂ terms to the Float32 export, recovers
the required ratio from the two binding energies and independently
eliminates D for all 164 stationary comparisons.

```sh
b=docs/verification/z19-wide/three-body/hd-cycle
p="$check/through-210"
a="$check/hd-cycle210"
python3 -B scripts/cloud_prefix.py "$RUN" 210 "$p" --extend
cat "$check/through-186/prefix.sha256" "$b/prefix.sha256" | cmp - "$p/prefix.sha256"
awk -F, 'NR==1||$1>=187' "$p/solver.csv" | cmp - "$b/solver.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 170 210 > "$p/central.csv"
cmp "$p/central.csv" "$b/central.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_hd_cycle.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$a" 170 210
cmp "$a/cycle.csv" "$b/cycle.csv"
python3 -B test/check_hd_cycle.py "$a/cycle.csv" "$p/central.csv"
```
