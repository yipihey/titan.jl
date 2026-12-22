# Neutral deuterium exchange during collapse

The archived network in Run 106 has incompatible equilibrium ratios
for neutral exchange and the two three-body reactions. The same
formulas are present in the audit checkout at 68d4b9e4. This finding
concerns a closed subset of the reactions. The collapsing gas need
not be in equilibrium.

## Independent check

Write Q = n(HD)n(H) / [n(D)n(H₂)]. In PrimordialNet.jl, setting
the individual neutral reaction rates to zero gives

* D + H₂ ⇌ HD + H requires Q = k54/k55, called qex.
* The two three-body balances require H_eff²/n(H₂) = K₂ and
  H_eff D_eff/n(HD) = K_HD. Eliminating the collider gives Q =
  (K₂/K_HD) (D_eff/n(D)) (n(H)/H_eff), recorded as q3 × guard.
  The effective densities include Titan's molecular density guards.

Titan uses the same non-exponential factor in both dissociation
constants. Thus ln(q3) = (4.51383 − 4.478007) eV / (k_B T).
The cycle residual ln(qex/(q3 × guard)) should vanish for simultaneous
balance at positive densities. The archived k54 fit extrapolates above
2112 K. Even at 1974 K in step 438, qex = 3.895 and q3 = 1.234.
The discrepancy is independent of Float32 compression.

The [sampled shells](cycle.csv) maximize absolute neutral exchange
times shell volume separately at each step. Step 599, shell 15 has
T = 11,602 K, Q = 2.418, qex = 5.640 and q3 = 1.036 with unit guard.
Three-body production of H₂, its conversion to HD, and three-body
dissociation of HD all run in the same cycle direction. Each has
magnitude above 10²⁵ molecules cm⁻³ s⁻¹. They can circulate without
comparable net chemical evolution. Converting individual channels
to independent heat sources would double count binding energy.

The independently saved net H₂ production in this shell is
1.60e15 molecules cm⁻³ s⁻¹, just 5.20e−11 of the sum of absolute
channel values. Summing the exported channels cannot recover this
small difference. Whether the imbalance affects the thermal history
or nonlinear convergence requires a matched replay. A correction
must reconcile the adopted HD partition function and reaction fits,
including the charged reactions. No production rate was changed.

The [partition benchmark and rate-switch experiment](exchange/README.md)
test the consequences of imposing the existing three-body ratio on
neutral exchange alone.

## Tables and checks

In cycle.csv, v is shell volume in cm³, rho is in g/cm³ and T in K.
h2_3b and hd3 are net three-body formation of H₂ and HD. nx and fr
are net HD formation by neutral and ion exchange. The archived H₂
exchange contribution is −nx−fr. Both this and h2_3b matched the
encoded rates exactly for all 808 shells after rounding binary
fractions to Float32. The separate hd3 reconstruction uses the
archived formula and has no direct exported counterpart. net and
gross use the net H₂ field and sum of absolute channel rates.

In chemistry.csv each signed channel is integrated over shells grouped
by the independently stored net rate in molecules/s. A shell with
zero net rate belongs to neither group. Blank radii and fractions
denote an empty group. gas_loss_erg_s is net H₂ line cooling in those
same shells. Individual reaction turnover within a channel is not
measured. Column conventions for the radial quantiles follow the
[overlap check](README.md).

## Reproduce

Use the archived 471c4992 solver, verified line tables and Run 106 as
in the [ledger check](../collapse-clock/ledger/README.md). Use a fresh OUT.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_exchange.jl "$TABLES" "$F" "$OUT" 258 438 488 530 545 570 574 599
python3 -B scripts/graded_exchange.py "$F" "$OUT" > "$OUT/cycle.csv"
cmp "$OUT/cycle.csv" docs/verification/graded-start/cycle.csv
python3 -B test/test_graded_overlap.py
```
