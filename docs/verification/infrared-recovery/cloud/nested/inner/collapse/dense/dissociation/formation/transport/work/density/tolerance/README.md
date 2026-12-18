# Why does the energy imbalance change with the density flux?

The ordering reverses when the Newton tolerance is tightened tenfold.
The largest net errors are in the cold exterior gas, far outside the
central radiation peaks. The imbalance on this single step is a poor
way to rank the two density reconstructions. Keep the current solver
and tolerance while testing longer intervals.

## Same state, two fluxes, two tolerances

All four replays start from Run 100 step 623, use the same 101 shells,
advance 2194.7275740988916 seconds in one TR-BDF2 step and reach the
same two-part clock. The unmodified control reproduces the archived
state exactly. The two original-tolerance cases reproduce both
the sequence and radiation records of the [density trial](../README.md).
Each accepted step required six H₂ transfers and no rejected attempts.
The transfer tolerance stayed at 10⁻⁶. The Newton setting also controls
the held-field gas closure test.

| Density coordinate | Newton tolerance | Newton / GMRES | Imbalance (10³⁴ erg) | Relative (ppm) | Shells 90–101 (10³⁴ erg) | Peak shell |
|---|---:|---:|---:|---:|---:|---:|
| Radius | 10⁻⁶ | 12 / 51 | 3.00 | 2.97 | 2.89 | 97 |
| Inverse area | 10⁻⁶ | 13 / 62 | 8.37 | 8.29 | 8.33 | 101 |
| Radius | 10⁻⁷ | 13 / 61 | 8.19 | 8.11 | 8.09 | 101 |
| Inverse area | 10⁻⁷ | 15 / 74 | 5.69 | 5.63 | 5.62 | 98 |

Relative imbalance divides the absolute signed ledger error by
|ΔE| + |boundary work| + |net sources|. The peak is the largest
absolute thermal contribution from any single stage and shell. All
four occur in the first stage. At fixed reconstruction the largest
endpoint temperature change on tightening is 7.87 × 10⁻¹¹ K for radius
and 3.96 × 10⁻¹¹ K for inverse area. Changing reconstruction at the
original tolerance moved the temperature by up to 7.94 K.

## Where the errors enter

Capture the accepted temperature residual and the held H₂ power
for each stage and shell. Replay the saved stages, inserting that
power immediately before the gravitational work correction, in the
original arithmetic order. Require exact agreement with every recorded
temperature row. Independently reassemble the radiation rows and
check both their signed and absolute sums against the live step audit.

For each stage use the time weight (1 + B_BDF) γ Δt or C2 Δt.
In 58 of the 202 rows per replay the temperature equation includes
radiation transport and cancels matter–radiation exchange analytically.
Add the group residuals only for the other rows. The resulting signed
sum agrees with the global imbalance to within 0.05% in each case.
In the original inverse-area trial the gas-only residual sums to
+4.61 × 10³⁵ erg and the radiation in combined rows to −3.77 × 10³⁵ erg.
Counting that radiation twice would even reverse the sign of the error.
The local group 2 residual remains important for the spectrum.

The [summary](summary.csv) separates the temperature rows (`actual`),
the extra radiation rows (`separate`), escaping minus held H₂ energy,
gas and radiation storage differences, momentum work and gravity
after the quadratic binding correction. The unassigned remainder
includes terms outside this decomposition and numerical roundoff.
Its magnitude is below 6.2 × 10³¹ erg here. The held and escaping H₂
difference stays below 7.7 × 10³⁰ erg.

## Exterior precision

Shells 90–101 account for 91–96% of the sum of absolute thermal
contributions. This window was selected after inspecting the residuals.
The archive includes all shells. Holding density, composition and
radiation fixed, evaluate the EOS one representable temperature
above and below the accepted value. In 93 of 96 exterior stage rows
neither change moves the binary64 specific energy. The largest net
thermal residual in this window is 1.31 or fewer spacings in stored
energy, using the smaller of the two adjacent specific-energy gaps
multiplied by shell mass and the stage weight. Only 49 of 96 rows
fall below half a spacing.

This is a conditioning diagnostic. It does not establish a hard lower
bound on the coupled residual. Temperature, composition and density
also affect the source terms and transport. A useful next comparison
would retain extra precision in the EOS energy difference for these
shells and test the accumulated signed error over many steps without
changing the physical energy reference.

## Reproduce

From the verification checkout, use Python 3.11 or later with the
repository tests and scripts on the module path. The compressed
ledger contains 219,809 bytes of CSV in 51,116 bytes. The two input
checkpoints are already archived with the parent comparison.

```bash
export PYTHONPATH=test:scripts
report=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/transport/work/density/tolerance
data=$(mktemp -d)
tar -xJf "$report/ledger.tar.xz" -C "$data"
python3 -B -m unittest test_formation_tolerance test_formation_density test_formation_work test_formation_transport test_cloud_slice
python3 -B test/check_formation_tolerance.py "$data/evolved" "$data/finalstage" "$data/summary.csv"
cmp "$report/summary.csv" "$data/summary.csv"
```

To regenerate the records, follow the [parent setup](../README.md#reproduce)
through the manifest comparison. Keep its `u`, `H`, `LIT` and thread
settings. Run the following commands in the same shell as the compact
check. The density substitution and diagnostic instrumentation are
confined to the Julia processes. Trial checkpoints are for analysis only.

```bash
work=$(mktemp -d)
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1 test/formation_tolerance.jl "$LIT" "$u/cloud101" "$work/evolved"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/measure_formation_tolerance.jl "$LIT" "$u/cloud101" "$work/evolved" "$work/finalstage"
for f in evolved/{control,area,tight_control,tight_area}/{held,sequence,radiation}.csv finalstage/{cells,parts}.csv; do
  cmp "$work/$f" "$data/$f"
done
```
