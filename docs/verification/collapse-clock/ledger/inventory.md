# Hydrogen inventory before changing the energy reference

The [saved samples](inventory.csv) cover the centre and the last
shell of Run 106 at seven times. Their composition is still primordial
to the quoted accuracy. These samples cannot test the limit of
hydrogen exhaustion.

The nuclear network stores molar abundances Yp and Yd. Initialization
partitions the hydrogen mass fraction X so Yp + 2Yd = X. The chemistry
conversion uses that entire X for ordinary H, then adds D at a number
ratio r = 2.527e−5. Consequently, if the two number densities are
converted back to masses with Titan's neutral atomic masses, the
assigned H and D mass exceeds X by 3.78753e−5 of the total gas mass.
Helium closes on this test because the primordial helium is almost
entirely helium-4. This is a conversion inconsistency even with
perfect conservation of the evolved nuclear abundances.

Two distinct comparisons matter.

* Holding the atomic masses and r fixed, partition X once by taking
  n(H nuclei) = ρ X / (M_H + r M_D), excluding D. The current nH is
  larger by a factor 1.00005050043. This is h_ratio.
* With the molar normalization used for reaction rates, each number
  density is ρ N_A times its corresponding molar abundance. The
  current H and D counts divided by these counts are both 0.992271249.
  The corresponding helium ratio is 0.999349922. These comparisons
  also reflect the difference between atomic masses and integer mass
  numbers in g/mol. Changing only the D term would leave that difference.

The final energy columns use the hydrogen ground-state energy times
the number of H and D nuclei per gram, for the current, partitioned
and molar conventions respectively. The current and partitioned
references differ by about 4.93e8 erg/g. A constant offset carried
with conserved mass is not a heating rate. Any change must propagate
to the EOS, chemistry, columns, inflow, transport and nuclear energy
accounting, including changing composition. These measurements do
not explain the sign of a particular timestep residual.

The audit branch consolidates the common mass fraction and Lyman
column calculations and preserves the existing conventions. In the
banded preconditioner the Lyman integral retains its own shell's
derivatives. The H₂ shielding integral remains fully frozen. The full
residual differentiates both integrals through all overlying shells.

Use the [ledger environment](README.md) with a fresh directory OUT.
The Julia tests run in the audit checkout.

```sh
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_inventory.jl "$TABLES" "$F" "$OUT" 310 488 574 701 835 900 939
julia --startup-file=no --project=. test/test_column_derivatives.jl
julia --startup-file=no --project=. test/test_ifront_closure.jl
```
