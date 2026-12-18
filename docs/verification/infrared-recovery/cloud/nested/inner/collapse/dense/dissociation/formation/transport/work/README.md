# How much mechanical work reaches the gas during core formation?

Refinement cuts the magnitude of Titan's compatible gravity correction
from **13.7% to 3.6% of gas compression work** in the later density
interval. Re-evaluating the correction on those same fine snapshots
after grouping shells in pairs multiplies its magnitude by 3.94.
That comparison keeps the collapse history and the time quadrature
fixed. It shows that much of the change comes from representing the
same cloud on a different mesh. A [coupled reconstruction trial](density/README.md)
tests whether changing just the density in the mass flux helps.

[Integrated work](work.csv) · [Work by shell](shells.csv.xz) ·
[Native digests](native.sha256) · [Moving sonic surface](../README.md)

## Matching the collapse

Run 100 has 101 shells. Run 101 splits each of the innermost 36
in two. Compare the same volume from the origin to 116.914 R☉
on each grid. This covers 34 original shells or 68 children, leaving
the two neighbours needed to reconstruct inward flux at the last
coarse face. The comparison uses the volume mean density over the
original central sphere, just as in the moving surface analysis.
Mean hydrogen density is Xρ/m_H with X = 0.75.

The first interval spans 10²⁰ to 10²¹ H nuclei cm⁻³. The second starts
there and ends at ρ = 10⁻² g cm⁻³. They cover different physical times
on the two trajectories. In particular the fine calculation crosses
the second interval about 25% faster. That is a resolution sensitivity,
with no attribution of the time difference to any single term.

All work below is in 10⁴¹ erg. Positive terms heat the gas. The last
column sums the gravity correction, viscosity and kinetic advection,
excluding compression.

| Interval | Run | Duration (s) | Compression | Gravity correction | Viscosity | Kinetic advection | Sum excluding compression |
|---|---|---:|---:|---:|---:|---:|---:|
| First | 100 | 176,255 | 46.45 | −6.025 | 0.0659 | 0.219 | −5.740 |
| First | 101 | 150,598 | 44.05 | −1.411 | 0.0190 | 0.0484 | −1.343 |
| Second | 100 | 76,946 | 73.56 | −10.10 | 2.133 | 0.869 | −7.096 |
| Second | 101 | 57,592 | 63.26 | −2.271 | 1.053 | 0.217 | −1.001 |

In the shared shell at 0.863–1.117 R☉, the sum excluding compression
changes sign in the second interval, from −4.18 × 10⁴⁰ to
+2.17 × 10⁴⁰ erg. Compression remains positive at about 1.30 × 10⁴²
and 1.18 × 10⁴² erg. The sign change applies only to the indicated
subtotal. These integrals omit internal energy advection, reactions,
radiation, convection, conduction and time discretization terms.
They cannot determine the entropy jump or net energy error.

## Interpreting the correction

For outward mass rate F and velocity u, inward gravity magnitude g
and nodal mass weight M, the gravity correction is the difference
between binding release B = −F ΔΦ and kinetic power K = −M u g.
The [accretion analysis](../../../../../../../../../../accretion-cost/ionization/correction/managed/extended/phase/turbulence/after/retry/gravity/README.md) defines the nodal potential
jump ΔΦ and the mass-weighted split between adjacent cells.

Insert R = −F g h, with h the distance between the adjacent arithmetic
shell centres. The column `transport` measures R − K and `potential`
measures B − R. These sum to `gravity`. They must not be counted again.
This decomposition works even at zero velocity. The transport term
accounts for 86.8% and 85.4% of the signed correction in the second
interval. Its size points to the mismatch between the reconstructed
mass flux and the momentum mass per unit distance. The split depends
on the definition of h. The sum is independent of that choice.

For the column `projected`, add the two fine masses, divide by their
combined volume, retain the enclosed mass and velocity at the shared
faces and re-evaluate the original van Leer flux and gravity terms.
This diagnostic uses only the refined trajectory. No projected state
is advanced. In the first interval the projected correction is
−5.822 × 10⁴¹ erg, 4.13 times the native fine result. In the second
it is −8.947 × 10⁴¹ erg. Neither comparison is a convergence order
measurement. Deleting the correction would break the exchange between
binding, kinetic and internal energies. A proposed discretization
must also preserve support in static or nearly static gas.

For the kinetic terms use dual mass flux f, reconstructed transport
velocity U and bounding face speeds a and b. The column `kinetic`
measures f (b − a) [(a + b)/2 − U]. The column `redistribution`
adds the inner minus outer flux F (Δu)²/8 with Δu measured across
the donor shell. This telescopes internally. The table above combines
both contributions. The `pressure` column integrates gas pressure
times inner minus outer volume flux. Turbulent pressure is separate
in the momentum balance.

## Independent checks

The offline Julia probe reads all 137 HDF5 states and evaluates the
zero-increment energy row with the original angular history. It
checks the assembled gravity contribution in its original order and
records it separately on an initially empty row to avoid cancellation.
The kinetic change in time and the inherited history term must both
vanish. The probe instruments a separate Julia process using the
source digest from the [stage energy check](../../../../../../../../../../late/deuterium/transport/solver/arithmetic/energy/README.md).
The earlier cloud, infrared and burning tables reproduced byte for
byte after sharing this observer.

Python reconstructs all four powers independently of those Julia
tables, using stored face data and the stress heating checked in
the parent analysis. The uniform halo contribution to ΔΦ is
π G ρ_h (r_outer² − r_inner²)/3. This expression cancels the
additive constant analytically. The native check includes the
absolute halo offset in its roundoff scale because Titan subtracts
two absolute potentials. The 64-epsilon operation allowance is the
same one used for the parent momentum sums. All 6,936 native
shell comparisons pass, including exact equality of the viscous term.

Integrate consecutive endpoint powers by trapezoids using both
parts of the saved time. Clip the first and last segments by linear
interpolation in density. The two delta columns are changes in erg
on replacing each linear segment by a quadratic with the preceding
or following third sample. Keep the interval limits fixed. Across
the four integrals the largest fractional changes are 0.044% for
gravity and 0.71% for viscous work. This tests sensitivity to the
sampled power curve. It does not bound timestep errors or replace
the actual TR-BDF2 stage quadrature.

## Reproduction

Run the [compact replay](../README.md#reproduce-the-measurements)
first and retain `d` and `w` in the same shell. No additional
checkpoint copies are required for the two comparison tables.

```bash
wd="$d/transport/work"
(cd "$wd" && shasum -a 256 -c inputs.sha256)
python3 -B -m unittest test_formation_work test_formation_transport test_inner_formation test_accretion_gravity
python3 -B test/check_formation_work.py "$w" "$w/mechanical"
cmp "$wd/work.csv" "$w/mechanical/work.csv"
xz -dc "$wd/shells.csv.xz" | cmp - "$w/mechanical/shells.csv"
```

For a full check against the Julia energy rows, run the parent's
second block as well. Keep its original projects H and Z, table
directory LIT and complete slices under `u`. Use the repository root
as the working directory throughout.

```bash
work=$(mktemp -d)
for n in 101 137; do
  if [ "$n" = 101 ]; then solver="$H"; start=561; count=34
  else solver="$Z"; start=564; count=68; fi
  julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 -O0 \
    test/formation_work.jl "$LIT" "$u/cloud$n" "$work/native$n" "$start" 630 "$count"
done
(cd "$work" && shasum -a 256 -c "$OLDPWD/$wd/native.sha256")
python3 -B test/check_formation_work.py "$u" "$work/report" --native "$work"
diff -r "$work/report" "$w/mechanical"
```
