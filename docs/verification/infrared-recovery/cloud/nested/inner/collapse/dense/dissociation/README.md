# Timing and structure during H₂ dissociation

The [subsequent protostar criterion check](formation/README.md)
shows how the six-face search shifts the flag on the refined grid.

At 10¹⁹ hydrogen nuclei cm⁻³ the refined cloud passes the threshold
about **2.68 days earlier**. Comparing the central region at the same
density reduces its temperature difference from 767 K to 13 K. The
net H₂ destruction rate integrated over the full refined region still
differs by **24.4%**. These two grids do not establish convergence.

[Crossing times](ages.csv) · [Equal age](moments.csv.xz) ·
[Equal density](matched.csv.xz) · [Work](work.csv) ·
[Rates at equal age](cycle.csv) · [Rates at equal density](matched_cycle.csv) ·
[Neutral equilibria](pools.csv)

## Compare the same physical volume

This extends the [earlier comparison](../README.md) of independent
z = 19 starts. The first sphere runs from r = 0 to 1.6118792043 ×
10⁹ cm. It contains the first original shell or the first two refined
shells. The larger sphere reaches 1.36367002947 × 10¹³ cm and includes
36 or 72 shells. Outside it both grids use the same 65 shells.

For equal age, use the original grid's first saved state at or above
the density threshold. Interpolate the refined trajectory to that
clock. For equal density, select the two states around each grid's
milestone. Verify that the mean density in the **same first sphere**
also brackets the threshold on each grid. Interpolate using the mass
required to give X ρ / m_H at the threshold, with primordial X = 0.75.
Use the same weight for every shell on that grid and both clock
words. Sum shell integrals before dividing to get temperature and H₂
fraction. This step changes only the comparison. Neither trajectory
is shifted in the explorer or used to initialize the other.

| H nuclei cm⁻³ | Steps on 101 / 137 shells | Time difference in days | Sampling bounds in days | First sphere T in K at equal density |
| ---: | ---: | ---: | ---: | ---: |
| 10¹⁶ | 468 / 469 | +3.34 | −4.30 to +9.38 | 2193.5 / 2196.3 |
| 10¹⁷ | 494 / 496 | +0.68 | −0.48 to +4.32 | 2583.9 / 2592.4 |
| 10¹⁸ | 520 / 522 | −1.54 | −2.20 to −0.57 | 3193.1 / 3202.5 |
| 10¹⁹ | 546 / 548 | −2.68 | −3.00 to −2.44 | 4111.8 / 4125.2 |

Differences are refined minus original. Bounds allow the crossing
anywhere between the adjacent saved states on each grid, assuming one
crossing in each bracket. They exclude time integration errors. At
10¹⁹ the age comparison uses refined steps 561–562. The refined first
sphere contains 3.28 times as much mass as the original at that age.
Linear interpolation gives 4,888.1 K and using either neighbouring
sample for a quadratic fit gives 4,886.1 or 4,885.5 K. The original is
4,121.2 K. The fraction of hydrogen nuclei in H₂ is 0.56694 versus
0.44046 at equal age and 0.56859 versus 0.56208 at equal density.

## The larger sphere still differs

At the last equal-density comparison the refined sphere has 0.65%
less mass and is 24.2 K hotter by mass. Its H₂ fraction is 0.85024
against 0.85771 on the original grid. The net line power inferred
from luminosity divergence falls from 3.214 to 3.119 × 10³³ erg/s.
The net chemical loss rises from 4.922 to 6.122 × 10⁴⁷ molecules/s.
Summing the signed changes in matched.csv shows that 97.5% of the
additional destruction occurs in original shells 20–36, exterior to
1.687 × 10¹¹ cm. The largest individual differences occur in shells
25 and 26. A comparison of the central temperature alone would miss
these differences. Shell 0 in the tables denotes the whole refined
sphere. Shell 1 denotes the first sphere. Velocity is positive outward
at the outer face of the indicated volume.

### Large opposing chemical terms

A second evaluation with each run's original solver verified 1,656
shell records against the explorer at Float32 precision. The signed
net H₂ rates at equal density agree with the sums from the saved
frames to within 6.1 × 10⁻⁹ relative at 10¹⁹. The neutral three-body
pair alone gives **production** of 1.599 and 1.789 × 10⁵⁴ molecules/s.
Exchange with HD removes comparable amounts. Other channels also
contribute. Use the solver's full net source, especially where
rounded channel totals nearly cancel.

The [ion exchange analysis](ions/README.md) separates three opposing
currents and measures the sensitivity of the net rates to one spacing
of the stored H₂, HD and D⁺ fractions.

The [neutral reaction cycle](../README.md#what-the-deuterium-cycle-does)
remains inconsistent. At steps 546 and 548 the fitted exchange ratio
divided by the ratio required by the association pairs ranges from
3.285 to 4.477 over the two sets of shells. At equal density the
stationary neutral currents with the saved coefficients are +1.599
and +1.789 × 10⁵⁴ molecules/s. The three offline ways to enforce
the ratio give currents between −6.16 and −2.17 × 10⁴⁹ molecules/s.
These are fixed-reservoir tests. They cannot predict the change in
an evolving solution. No coefficient or thermal source was changed.
The molecular binding column excludes ionization and excitation and
must never be added to the internal energy.

## Reproduce

Use Python 3.12 with h5dump and XZ. The [samples](samples.tar.xz)
contain selected checkpoints and frames with pinned ledgers. The
[reactions](reactions.tar.xz) contain the independent shell evaluations.
Elapsed times include verification pauses on Run 101. Use work counts
for comparing cost.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/samples.tar.xz" -C "$w"
tar -xJf "$d/reactions.tar.xz" -C "$w"
python3 -B test/test_inner_density.py
python3 -B test/check_inner_collapse.py --after 15 --through 19 --density-match "$w/data" "$w/report"
python3 -B test/check_inner_cycle.py "$w/data" "$w" "$w/report"
for f in ages work cycle pools matched_cycle; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
for f in matched moments; do xz -dc "$d/$f.csv.xz" | cmp - "$w/report/$f.csv"; done
```

To recapture, use fresh data and report directories and append
`"$RUN100" "$RUN101"` to the collapse checker command. Repeat the
[Julia replay](../README.md) with the same H and Z solver revisions
and the new data directory. The 10²⁰ comparison requires a later
Run 101 clock than the last one used here, even though both runs
have already passed that density.
