# Why step 240 stops improving with smaller timesteps

These are independent Run 56 intervals on the compensated IR solver
at `1f9b0a95`. Each level starts from the original checkpoint and
ends at the target two-part clock. No solver code, physical settings,
tolerances or saved states were changed for this audit.

## Findings

All eight endpoints reproduced exactly. All 30 accepted steps
matched the archived durations and gravitational budgets. The
[original replay files](partition.sha256) occupy 17 MiB under
`increments/partition-rows` beside the earlier trial outputs.
Their digests identify that replay only. Timings and HDF5 metadata
can change on a repeat run.

| Step | Parts | Imbalance (erg) | Gravity (erg) | Gas rows (erg) | Gas storage gap (erg) |
|---|---:|---:|---:|---:|---:|
| 229 | 4 | +6.507e37 | +6.477e37 | +3.139e35 | −1.101e34 |
| 229 | 8 | +1.653e37 | +1.607e37 | +4.398e35 | +2.851e34 |
| 240 | 4 | +6.607e35 | +5.608e35 | +1.440e35 | −2.466e34 |
| 240 | 8 | +6.979e35 | +1.573e35 | +4.869e35 | +4.689e34 |

At 240 the increase in the gas terms from four to eight parts
offsets the improvement in the gravity term. With eight parts the
gas terms together account for 98.7% of the +5.406e35 erg left
after gravity. The continuum residual is +6.818e33 erg. The
escaping minus held H₂ loss is −2.738e29 erg. The unassigned
remainder is +6.101e32 erg. At 229 gravity still dominates.

For eight parts, the outer ten shells supply 86.4% of the signed
gas residual at 240 and 92.3% at 229. In each experiment shell 100
contributes the most. At the end of 240 that shell has T = 873.24 K
and specific internal energy −9.6755e12 erg/g. One spacing of the
rounded energy product is 1.0385e34 erg. The
[energy reference](../../../../../../../src/eos/FreeEnergyEOS.jl)
includes the ground state binding of neutral hydrogen.

* All 80 outer samples at each interval changed temperature and density
  across the step. In 79 of 80 samples in each interval the two adjacent
  temperatures gave identical stored energy to the accepted endpoint.
* At 240, 78 of 160 outer stage residuals exceed half a product spacing.
  Even an idealized nearest product at fixed rates gives 2.688e35 erg
  in absolute residuals compared with 7.650e35 erg measured. Product
  quantization alone does not explain the distribution or signed bias.
* At 240 the mass gap is −3.034e22 g. Moving the energy reference would
  change the imbalance by −2.962e35 erg. This is substantial and
  leaves +4.017e35 erg. A change of reference in the report cannot
  recover information already lost during the solve.

The next numerical comparison should evaluate mass and internal
energy increments together, including advected binding energy,
the BDF history and the outer inflow. Retain the original energy
zero in the ledger for comparison. These results give no basis
for loosening a tolerance, damping the flow or reducing H₂ losses.

## Measurements

The [integrated results](summary.csv) sum all accepted substeps at
each resolution. Positive imbalance means the change of stored energy
plus outward work exceeds net sources. Terms are in erg unless labeled.
The [ledger definitions](../../../ledger/README.md) apply. The gas
column now uses the actual converged thermal residuals, recorded at
both stages before the next step overwrites them. In thermalized cells
we subtract the radiation contribution to recover the gas equation.

* [Substep records](terms.csv) include the held H₂ loss reconstructed
  by differencing the actual gas row and a replay without the explicit
  line source. Compare each stage to the solver's held power times its
  quadrature weight and duration. The line column is escaping minus
  held energy. It enters once. This tests the energy accounting and
  does not establish the accuracy of line or continuum opacities.
* [Shell records](shells.csv) distinguish the gas equation residual
  from the mismatch between endpoint change and stage storage.
  Products in the ledger use two-part arithmetic. Product gap measures
  the effect of rounding each endpoint mass and internal energy
  product in the stage equations. The remaining storage gap includes
  BDF history formation. The mass row is integrated in grams. The
  independent mass gap uses two-part density differences times volume
  plus net mass transport. Summed shell gaps must reproduce the global
  result using boundary transport alone.
* A constant energy reference per gram cancels for exact mass balance.
  For this sensitivity test choose −X₀ χ_H / m_H using the configured
  primordial H mass fraction. The reference work is this constant
  times the mass gap. Subtracting it from the total gives the effect
  of shifting the energy zero at fixed states and fluxes. It is neither
  a correction to the solution nor an additional term in the ledger.

## Resolution probes

Use shells 91–100, the outer tenth by index, to examine the region
with the largest gas residuals. This is a descriptive choice made
after looking at the first replay. It has no effect on the calculation.
All shells are retained. The peak shell maximizes the magnitude of the
signed gas contribution integrated over both stages and all substeps.

1. For each substep endpoint evaluate the same equation of state at the
   adjacent lower and upper Float64 temperatures on private copies.
   Density, composition, radiation and Lyman columns are fixed. Lower
   and upper delta measure the change in the rounded mass times specific
   internal energy. Outer flat counts cases with both deltas zero.
   Compare with actual temperatures and densities unchanged from the
   start of each substep.
2. Hold other terms and history fixed. Treat each rounded product as
   locally equally spaced. Multiply the TR product spacing by 1+B for
   its quadrature weight. For each gas residual R and weighted spacing q
   measure the distance to the nearest integer multiple of q. Sum these
   distances before cancellation as outer_nearest_abs. Compare with the
   actual sum of magnitudes outer_abs. Outer_over_half counts individual
   stage residuals exceeding half a spacing. This calculation allows
   independent shifts at both stages. It is a conditioning probe only.
   A coupled solve changes fluxes, sources, composition and history.

## Repeat

Follow the [parent instructions](../../README.md#repeat) through the
trial and refinement runs. Use fresh output directories. From the
verification checkout run the following with the same tables and
single-thread environment.

```sh
d="$i/refinement/balance"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$TRIAL" \
  scripts/cloud_gravity_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" \
  "$tmp/partition-rows" 240 229 --save-substeps --trial="$tmp/trial"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL" \
  scripts/cloud_refined_balance.jl "$TABLES" "$RUN" "$p/prefix.sha256" \
  "$tmp/refinement" "$tmp/partition-rows" "$tmp/partition-totals" 229 240
for f in terms.csv shells.csv
do
  cmp "$tmp/partition-totals/$f" "$d/$f"
done
python3 -B test/check_refined_balance.py "$d" "$i/refinement" | cmp - "$d/summary.csv"
```

Files named `*-tr-only.h5` contain intermediate scratch states without
an accepted clock. Never restart from one. The replay checks complete
deserialized endpoints at every refinement level. The Python check
compares substep durations, flux work, imbalance and both gravitational
terms to the separate archive. It checks signed and absolute gas sums,
both held line integrals, the mass and internal energy changes and the
signed partition. Floating summation comparisons allow one spacing at
the scale of the absolute sum per term or arithmetic operation.
