# Where the energy residual arises

The [tolerance experiment](../tolerance/README.md) left most of the
absolute energy residual unexplained. We repeated the full step at
488 and 530 and the four quarter steps at 488, retaining the accepted
gas and radiation equations at both TR-BDF2 evaluations. Both full
endpoints matched the original checkpoints exactly. The refined endpoint
also matched the earlier four-bin replay (h5diff).

## Findings

[Shell contributions](shells.csv) and their [summary](summary.csv)
show that the outer ten shells, 92–101, carry 81.4–91.3% of the sum of
absolute gas residuals over both evaluations. The largest contributions
come from shells 97–101. The central H₂ tracer and global energy error
therefore require separate diagnostics.

At step 530 the gas term is +4.59e34 erg against a total imbalance
of +4.51e34 erg. Radiation equation residuals sum to +1.79e27 erg.
The escaping minus held H₂ contribution is −7.20e32 erg and the gravity
difference is −9.65e30 erg. The unassigned remainder is −1.73e32 erg.
At step 488 the signed gas and line contributions of −1.41e34 and
+1.51e34 erg nearly cancel. The net ledger alone understates the
component errors. Three of its four quarter steps have a gas residual
above +2e34 erg. See the [energy decomposition](terms.csv) and original
[488](488.csv) and [530](530.csv) replay ledgers.

### Temperature and specific energy precision

The gas energy reference uses H⁺ at zero and neutral H at minus the
ionization energy (`src/eos/FreeEnergyEOS.jl`). Specific internal energy
in the outer ten shells is about −9.65e12 erg/g. At the peak shell of
step 530 one Float64 spacing in specific energy multiplied by shell
mass is 1.15e34 erg. Its endpoint gas residual is 1.09e34 erg. Extended
precision when summing stored energies cannot recover information lost
before multiplying by mass.

We reevaluated the same scalar equation of state at temperature offsets
of 1, 2, 4, … representable values in each direction. Density, composition,
geometry, columns and radiation were fixed. In 58 of 60 outer shell
samples both immediate neighbors gave the original energy. A change
appeared by 256 increments in all 60. Columns nd and nu give the first
tested counts with a change and down and up give the signed change times
shell mass in erg. The search gives upper bounds on the first change.
All six intervals sample the same run and are correlated.

This is evidence for rounding in the absolute energy as a limiting
scale. A causality test still requires a matched calculation retaining
the low part of the energy before it is rounded, including consistent
advection, boundary enthalpy and stage storage. Simply subtracting a
reference after evaluating the energy cannot recover those bits.
No change to physical energy or solver tolerance was made.

### Removing the neutral hydrogen reference before summation

The [fixed-state comparison](reference.csv) evaluates the existing
neutral reference with the same atomic excitation, nuclear composition,
metal ions and H₂ levels. Pressure was identical at every probe. Adding
back `(nH_tot + nD_tot) * E0_H / rho` in BigFloat recovered the ordinary
specific energy to within 2.22 Float64 increments over all 606 samples.
This checks the reference transformation using the EOS number densities.
It does not independently validate the conversion of isotope abundances
to number densities.

In shells 92–101 the energy spacing decreased 128-fold. Of 120 adjacent
temperature probes, 104 changed the energy, up from two. Only one of
60 samples stayed flat in both directions, down from 58. All outer
baseline energies matched shells.csv. In the interior 27 baseline
energies differed by one or two increments between the standalone
and ledger evaluations for reasons still unresolved. Three shifted
probes had a jump opposite to the perturbation in shells 14, 15 and
29. These finite differences at rounding scale cannot measure heat
capacity reliably.

Columns u and v give original and shifted specific energies in erg/g.
error_ulps is reconstructed minus original, in increments of u.
shift_spacing, snd, snu, down and up use the shifted energy, with the
same units as the corresponding shell probes. No speedup is inferred.
Nuclear reactions can change the reference inventory, so dropping it
from the evolution would change energy accounting.
The [isotope inventory](inventory.md) checks the mass and number
conventions behind this reference.

## Definitions and limits

All terms are in erg unless specified. The signed component sum includes
the following quantities.

* Gas and continuum residuals use the accepted equation arrays times
  the physical quadrature weights. Remove the continuum once where
  the temperature equation already includes it. The gross gas measure
  sums absolute contributions before combining evaluations or shells.
* Momentum uses the interior momentum residual times stage velocity.
  Gravity differences the potential change against mass flux work,
  exterior inflow and both discrete quadratic corrections, including
  the BDF history correction. This diagnostic uses fixed radii,
  Newtonian self-gravity and the static halo.
* The two storage differences compare endpoint changes with integrated
  stage storage. The line term compares energy escaping with energy
  removed from the gas. The remainder is the measured imbalance minus
  these attributed terms. It retains unresolved work and arithmetic
  differences. It is not an independent closure check.

The final five columns of terms.csv are separate endpoint energy
increments. Their sum is checked independently against the total
change. The verifier also compares the sum of gas and radiation rows
against the per-shell records.

## Reproduce

Use solver 471c4992 as SOURCE, the managed Run 106 as F and the original
tables as TABLES with the [same runtime](../README.md). Use new CAPTURE
and OUT directories on the original architecture. Raw stage arrays are
native Float64 scratch files. TR-only states are never valid restarts.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/ledger_capture.jl "$TABLES" "$F" "$CAPTURE"
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_ledger.jl "$TABLES" "$F" "$CAPTURE" "$OUT"
for k in 488 530; do
  python3 scripts/refinement_cost.py "$F" "$CAPTURE/$k"
  h5diff -q "$F/ck/ck_000000$k.h5" "$CAPTURE/$k/bins-1.h5"
done
python3 scripts/graded_ledger.py "$OUT" > "$OUT/summary.csv"
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_reference.jl "$TABLES" "$F" "$CAPTURE" "$OUT/reference"
cp "$OUT/reference/reference.csv" "$OUT/"
python3 test/test_graded_ledger.py
```
