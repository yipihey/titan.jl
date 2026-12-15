# How reliable are the hot-core source terms?

**Do not infer a net chemical change from a raw reaction sum in the
hot core.** Two complete steps reproduced the Run 63 checkpoints with
no HDF5 tolerance. Their individual equations show large physical-unit
residuals even with small scaled Newton errors and accurate global
energy accounting. The following diagnostics preserve every state.
They assess numerical conditioning at fixed inputs. The coupled
trajectory has yet to pass refinement in this regime.

## Central chemistry

The calculation uses two TR-BDF2 stages. Each measured chemical
impulse is in units of the species fraction, weighted by the stage
mass and time coefficient and divided by final mass. Δx also includes
transport and mass changes. H₂ here means the fraction of hydrogen
nuclei in H₂. Compare the [integrated results](report.csv) with the
[raw stage terms](rows.csv).

| Step | Species | Δx | Raw solver chemistry | Required by conservation | Local kinetic solve |
|---:|---|---:|---:|---:|---:|
| 441 | H₂ | −5.581e−5 | −1250.66 | −5.35835e−5 | −5.35835e−5 |
| 441 | HD | −3.737e−5 | +724.53 | −3.57390e−5 | −3.57390e−5 |
| 460 | H₂ | −2.303e−5 | +1009.02 | −2.18902e−5 | −2.18902e−5 |
| 460 | HD | −1.489e−5 | +446.84 | −1.40434e−5 | −1.40434e−5 |

The raw numbers come directly from the solver rates. Large opposing
reactions almost cancel. The large tracer residual in each case
prevents interpreting the raw rate as the actual change of abundance.
There is no corresponding jump of a thousand in the evolved fraction.
This problem exists before rounding the explorer profiles to Float32.

The [earlier derivation](../../z19-gravity-time/candidate/hot/helium/sources/README.md)
gives the two independent checks. Conservation reconstructs the required
source from changes in species mass, advection and mixing. The local
kinetic check solves all six species at each stage with the archived
thermodynamic environment and transport held fixed. It carries the
corrected TR history into the second stage. The maximum absolute
integrated difference between these estimates is 6.13 × 10⁻¹⁶ or less.
The largest local abundance correction is below 6.32 × 10⁻¹⁶.
This measures absolute agreement, which can mask large relative
errors for trace species. These inputs cannot independently test
the reaction coefficients or changes in the surrounding flow.

The initial 128 versus 256 bit check failed. Fourteen of the 24
species-stage impulses differed after rounding to Float64, by up to
99 representable increments. The repeat retained 128 bits and
compared 256 against 512. All 24 now round identically at the two
higher precisions. The independent verifier also reconstructs the
conserved products and transport with decimal arithmetic.
The [single Float64 linear update](cost.csv) took 0.38–0.42 ms per
central cell over both stages in one warm measurement. Its largest
absolute stage difference from the high-precision kinetic result was
below 9.76 × 10⁻¹⁶. It remains a diagnostic. Replacing the coupled
residual with an identity from storage would remove a physical check.

## Continuum radiation

The [raw budget](radiation_budget.csv) sums absolute energy residuals
over all stages, groups and shells before cancellation. A thermally
coupled shell uses a combined material and radiation energy equation
that eliminates local exchange analytically. Thus the [global energy
imbalance](conservation.csv) can remain tiny while the separate group
equations lose precision. All 2,400 [group rows](groups.csv) in these
two steps agree between the final Newton residual and the subsequent
snapshot. More than 99.9999% of the absolute sum in both steps is in
thermally coupled shells. The floor mask contributes less than 10⁻⁶⁰
of either sum.

| Step | Absolute sum (erg) | Group 2 | Group 4 | Peak TR residual / shell acoustic energy | Peak BDF residual / shell acoustic energy |
|---:|---:|---:|---:|---:|---:|
| 441 | 4.607e42 | 50.25% | 37.14% | 15.97% | 3.51% |
| 460 | 3.941e42 | 42.28% | 40.34% | 5.62% | 5.25% |

The last two columns divide the sum of absolute energy residuals in
one shell at one stage by its mass times sound speed squared, then
take the maximum over shells. This differs from the [midpoint
test](radiation_midpoints.csv) of the excess remaining at zero group
energy. These diagnostics do not measure an error in the escaping H₂
luminosity.

### Sensitivity to representation

At 441 the [spacing check](spacing.csv) for shell 4, group 2 estimates
that one upward energy spacing times the absorption coefficient, stage
weight and shell mass corresponds to 33,129 times all the radiation
energy in the shell. The **actual** upward rounded product increment
is 1.52 × 10³⁹ erg versus a linear estimate of 2.08 × 10³⁹ erg.
The latter is 2.71% of the shell's gross residual over both stages
and all six groups. This is only one contribution.

The [rounding experiment](product.csv) separates two effects.

* Hold all state variables and coefficients fixed. Evaluate the
  product of the stored coefficient and radiation energy minus
  emissivity as an exact rational, then round once. Propagate just
  this difference through the original mass and time weights.
  The estimated gross residual falls by 1.19% at 441 and 1.03% at
  460. The summed absolute changes bound the size of this effect
  at 4.61% and 6.50%. Coefficient errors and subsequent rounding
  remain outside this estimate.
* On copies of each stage, vary non-IR group energies in combined
  thermal cells using the diagonal storage and absorption derivative.
  Keep nonnegative roots and reevaluate the full operator. The
  gross residual falls by 89.80% and 86.43%, respectively. In
  each shell the summed magnitudes of energy-density changes
  divided by the original total radiation energy density stay
  below 3.40 × 10⁻¹⁴. The TR and BDF probes hold history fixed
  separately. They cannot establish coupled accuracy. The
  [earlier coupled experiment](../../z19-gravity-time/candidate/hot/paired/README.md)
  shows why a smaller group residual alone is insufficient.

## Reproduction

Follow the [step 460 setup](../shock/README.md) to create the verified
prefix and Julia command array. Use the original solver checkout.
The trace checks the source digest before inserting read-only
observation calls in a separate Julia process. All outputs below
belong in fresh directories. Times and allocations can vary.

```bash
p=docs/verification/z19-ion-secant/conditioning
d="$OUT/through460"
t="$OUT/trace460"
o="$OUT/response460"
c="$OUT/chemistry460"
"${j[@]}" scripts/cloud_absorption_spacing.jl "$TABLES" "$Y" "$d/prefix.sha256" "$OUT/spacing.csv" 400 460
python3 -B test/check_absorption_spacing.py "$OUT/spacing.csv" "$d" | cmp - "$p/spacing.csv"
"${j[@]}" scripts/cloud_radiation_trace.jl "$TABLES" "$Y" "$d/prefix.sha256" "$t" 1 441 460
for k in 441 460
do
  h5diff -q "$Y/ck/ck_000000$k.h5" "$t/$k/bins-1.h5"
done
"${j[@]}" scripts/cloud_group_response.jl "$TABLES" "$Y" "$d/prefix.sha256" "$t" "$o" 441 460
python3 -B test/check_hot_radiation.py "$t" "$d" "$o" 441 460 | cmp - "$p/groups.csv"
python3 -B test/check_radiation_product.py "$t" "$d" "$o" 441 460 | cmp - "$p/product.csv"
"${j[@]}" scripts/cloud_local_chemistry.jl --archive-sources "$TABLES" "$Y" "$d/prefix.sha256" "$t" "$c" 441 460
python3 -B test/check_stage_sources.py --archive "$Y" "$d" "$t" "$c" "$c/report.csv" 441 460
cmp "$c/rows.csv" "$p/rows.csv"
cmp "$c/report.csv" "$p/report.csv"
for f in radiation_budget conservation radiation_midpoints solver
do
  awk -F, 'NR==1 || $1>=400' "$d/$f.csv" | cmp - "$p/$f.csv"
done
```
