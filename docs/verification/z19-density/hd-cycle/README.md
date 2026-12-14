# Neutral H₂ and HD rate consistency during Run 57

The [rate reconstruction](cycle.csv) reproduces the 32 [central
samples](central.csv) from 170 through 201 at profile precision.
The independent elimination of atomic D also passes for 128
stationary comparisons. The reaction coefficients themselves still
fail a necessary equilibrium consistency test, as in [Run 56](../../z19-wide/three-body/hd-cycle/README.md).

For neutral three-body formation and dissociation define K₂ = H²/H₂
and K_HD = H D/HD using number densities at equilibrium. Simultaneous
balance with H₂ + D ⇌ HD + H requires k₅₄/k₅₅ = K₂/K_HD. At step 201
and 2014 K the exchange fit gives 3.9332 while the association pairs
require 1.2292, a factor of 3.20 apart. This is a comparison of rate
coefficients at the same temperature. It does not assume the evolving
cloud is in equilibrium.

| Step | T (K) | Net H₂ three-body | Exchange toward HD | Net HD three-body | All H₂ channels |
|---:|---:|---:|---:|---:|---:|
| 199 | 1934 | −73,270 | +41,739 | −41,742 | −114,509 |
| 200 | 1975 | −15,957 | +157,834 | −157,838 | −172,795 |
| 201 | 2014 | +320,872 | +553,796 | −553,818 | −230,975 |

Rates are molecules cm⁻³ s⁻¹. Exchange includes ionic exchange in
this table. At step 201 net three-body production of H₂ is positive
while the total chemical change is negative. Almost all HD made by
exchange dissociates again. A large circulation alone cannot determine
the error in net formation or temperature. The [equilibrium comparison
and isolated sensitivity trials](../../z19-wide/three-body/hd-cycle/coupled/README.md)
explain why changing just one reverse rate during an evolved run is
inadequate. Run 57 retains the original rates and remains diagnostic.

The [accepted steps](solver.csv) continue the [previous 192-step
record](../destruction/README.md). At 201 the [signed energy
imbalance](lines.csv) is 3.66e−4 times the escaping H₂ energy.
This ratio measures the entire energy ledger and does not assign
the imbalance to the HD cycle.

## Reproduction

Use the [Run 57 environment](../README.md) with solver 900a318f, the
original data and a fresh OUT. Use Julia 1.12.6 and the verification
checkout.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
d=docs/verification/z19-density
f="$d/hd-cycle"
p="$OUT/through201"
python3 -B scripts/cloud_prefix.py "$RUN" 201 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
for k in solver conservation diagnostics radiation_budget h2_stages lines
do
  awk -F, 'NR==1||$1+0>192' "$p/$k.csv" | cmp - "$f/$k.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 170 201 > "$p/central.csv"
cmp "$p/central.csv" "$f/central.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_hd_cycle.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/chem" 170 201
cmp "$OUT/chem/cycle.csv" "$f/cycle.csv"
python3 -B test/check_hd_cycle.py "$OUT/chem/cycle.csv" "$p/central.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 201 "$p"
```
