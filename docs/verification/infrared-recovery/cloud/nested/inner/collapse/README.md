# Molecular collapse with a refined inner grid

At the first Run 100 sample above a central hydrogen density of
10¹² cm⁻³, about **92.8% of the hydrogen nuclei in the inner region
are in H₂** on both grids. The inner region is the sphere from zero
to 1.36367 × 10¹³ cm. It contains the 36 original shells split into
72 in [Run 101](../README.md). The other 65 shells are unchanged.
These independent starts test inner resolution through the early
molecular transition. The [dense gas comparison](dense/README.md)
continues to 10¹⁵ cm⁻³ and follows the reversal in net H₂ production.
The shock and accretion phases still need
the same comparison.

[Matched ages](ages.csv) · [Shell comparisons](moments.csv) ·
[Solver work](work.csv) · [Selected checkpoints and explorer frames](samples.tar.xz) ·
[Checksums](inputs.sha256)

## Chemistry and cooling

Select the first **saved** Run 100 endpoint at or above each threshold.
The milestone uses n_H = X ρ_c / m_H with primordial X = 0.75.
The explorer scalar `logn_c` is log₁₀(ρ_c / m_H). Omitting X would
select step 350 on the original and 351 on the refined mesh for the
last threshold. Both correct milestone files occur at step **355**.
The audit checks their hashes and the preceding and current densities.
Use the original sample's time, including its low word, as the comparison age.
The table gives the Run 100 sphere averages and instantaneous powers.
Temperature is mass weighted. The H₂ fraction is twice the molecule
count divided by the number of hydrogen nuclei.

| log₁₀ density threshold (cm⁻³) | Step | T (K) | H₂ fraction | Net line cooling (erg s⁻¹) | Neutral binding power / cooling |
|---:|---:|---:|---:|---:|---:|
| 7 | 187 | 142.26 | 0.001764 | 3.1308 × 10¹⁹ | 1.060 |
| 8 | 224 | 402.30 | 0.003954 | 6.8293 × 10²² | 0.175 |
| 9 | 259 | 620.16 | 0.016212 | 1.8793 × 10²⁵ | 0.395 |
| 10 | 291 | 769.66 | 0.151276 | 4.6396 × 10²⁷ | 0.872 |
| 11 | 321 | 1006.70 | 0.631076 | 2.6865 × 10²⁹ | 0.932 |
| 12 | 355 | 1252.70 | 0.928139 | 3.6779 × 10³⁰ | 0.773 |

Neutral binding power is 4.478007 eV per molecule times the net rate
of three-body formation with neutral colliders and reverse dissociation.
This estimates an energy scale already in the equation of state.
Adding it as a separate heat source would count the energy twice.
The denominator is the net H₂ line loss from the gas in this volume.
Neither column accounts for all the heating or cooling of the gas.
The ratio at the first sample compares two small powers in a small
part of the cloud. It does not imply that three-body reactions dominate
there.

## How well can the grid difference be measured?

For each original shell sum the child integrals, interpolate them in
physical time, then take ratios. Compare velocities at the common
outer face. Verify the stored radii, velocity, thermodynamic fields and
species against each checkpoint at the frame precision. Reconstruct
the signed formation channels and check their sum, luminosity divergence
and surface luminosity. Rates and line losses use the Float32 frames.
Density, temperature and composition use the checkpoint values.
Mass here uses the leading density word times volume.

The last comparison age lies 42.50% of the way from Run 101 step
355 to 356. The interval spans 58.74 million seconds. A straight line
through the two samples and a parabola through three samples need
not give the same result. Repeat the interpolation with either adjacent
third point, retaining the unequal time intervals. These differences
measure sensitivity to sampling. They are not rigorous bounds on the
time integration error.

| Run 101 minus Run 100 in the inner sphere | Linear | Earlier third point | Later third point |
|---|---:|---:|---:|
| Mass (g) | 2.26 × 10²⁵ | 9.97 × 10²³ | −2.28 × 10²⁴ |
| Temperature (K) | 0.15081 | 0.00919 | −0.01923 |
| H₂ fraction | 6.38 × 10⁻⁵ | 2.47 × 10⁻⁶ | −7.25 × 10⁻⁶ |
| Outer velocity (cm s⁻¹) | −1.753 | −0.017 | 0.179 |
| Net line cooling (erg s⁻¹) | 3.41 × 10²⁷ | 5.48 × 10²⁴ | −5.21 × 10²⁶ |

Even the signs depend on interpolation. Across all 36 inner shells
at this age, the largest fractional difference in H₂ cooling is
0.096% for linear interpolation and 0.0181% or less for either
quadratic estimate. This does not establish a spatial convergence
order. The physical crossing times also remain unresolved. The saved
brackets for 10¹² cm⁻³ permit Run 101 to cross from 8.37 × 10⁷ s
earlier to 3.72 × 10⁷ s later.

In the shell file, row group 0 covers the full inner sphere and
groups 1 through 101 are individual shells. Avoid summing the sphere
again. The change column uses linear interpolation. The span is the
absolute change across the two bracketing samples. The age table
gives the adjacent times in units where the bracket runs from 0 to 1.

Work covers complete steps to each run's own first crossing, with
slightly different final ages. The 101 and 137 shell runs spent
4,546 and 8,132 wall seconds inside steps. Both had six time-error
rejections and zero Newton rejections. Accepted stages used 15,143
and 14,947 GMRES iterations respectively. Differences in compilation and machine load
are included. The larger grid has yet to establish improved accuracy
in the later accretion flow.

## Reproduction

Use the [parent environment](../README.md#reproduction). The archive
holds the complete time and cost records through steps 355 and 357,
hashes for all checkpoints and the selected state and frame pairs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/samples.tar.xz" -C "$w"
python3 -B test/test_common_time.py
python3 -B test/check_inner_collapse.py "$w/data" "$w/report"
for f in ages moments work; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
```

To recapture the selected data from the two original managed directories,
continue with the following commands. Each directory must include the
history from initialization.

```bash
python3 -B test/check_inner_collapse.py "$w/new" "$w/repeat" "$RUN100" "$RUN101"
for f in ages moments work; do cmp "$d/$f.csv" "$w/repeat/$f.csv"; done
```
