# Comparing the evolving cloud with the next ABN02 output

[Figure 2 of Abel, Bryan & Norman](https://arxiv.org/pdf/astro-ph/0112088#page=4)
shows radial mass-weighted averages. Its red dotted output is about
9 Myr after the initial blue profile. The next dashed output is about
300,000 yr later. These rounded ages give comparison clocks, with
no uncertainty interval supplied. Run 49 starts independently at red.
Run 46 starts from the earlier z = 19 profile. Both runs are experiments.

## Reconstruct the reference

The [third output](third.csv) comes from the paths on page 4 of the
arXiv PDF with SHA-256
`8a117ab3d318454d41c06536ad719f6803fda2282086ced16597430f8764cc7a`.
Use Python 3.11+ and pdftocairo 26.04.0. The converter version matters
because stroke styles and coordinates are serialized as text. The
extractor applies Titan v1's axis calibration and first requires an
exact match for all 235 gas vertices of the red dotted input at the
archived precision. Equal dash and gap lengths of 33.2987 in the
converted path select the third output. The 278 vertices include
both plotted speeds at log₁₀(M/M☉) = 4.29374. Keep the vertical segment.

In the following commands PDF is the file above and FIT is the
[Run 49 directory](../density/README.md). STEP selects a saved step.
Checkpoint comparisons also require h5dump.

```sh
set -eu
p=docs/verification/red/third
python3 -B scripts/abn02_third.py "$PDF" | cmp - "$p/third.csv"
python3 -B scripts/abn02_compare.py "$FIT" 0 red --summary | cmp - "$p/red-initial.csv"
python3 -B scripts/abn02_compare.py "$FIT" "$STEP" third --summary
python3 -B scripts/abn02_compare.py "$FIT" "$STEP" third
```

## Interpretation

Interpolate the simulation in the figure's plotting coordinates,
only between the available Titan samples. Columns x and abn02 give
the plotted abscissa and ordinate. All are decimal logarithms except
velocity in km/s. Use radius in pc for number density (cm⁻³) and
enclosed gas mass (M☉). Use enclosed gas mass for temperature (K),
radial speed (positive outward) and H₂ mass fraction. The four
neutral-H vertices are retained in the source only.

As in the explorer, assign density to the half-volume radius and
enclosed mass to outer faces. Assign gas temperature, X times the
fraction of hydrogen nuclei in H₂, and mean face speed to mid-shell
mass. Convert density to number density using 1.22 hydrogen masses per
particle for comparison only. This approximation changes with ionization
and molecular abundance. A mass-weighted 3D profile also need not
coincide with a 1D shell average.

Differences are Titan minus ABN02. Each covered vertex counts once.
Signed time offsets use the two-component clock. Negative values mean
the simulation is earlier than the nominal output. An empty comparison
means the vertex is outside the simulated sample range. No extrapolation
or time interpolation enters a difference.

At [Run 49 initialization](red-initial.csv), median absolute differences
are 0.00743 km/s for velocity, 0.00100 dex for T, 0.000924 dex for H₂,
0.00460 dex for enclosed mass and 0.0591 dex for number density.
The density offset reflects in part the [density reconstruction](../density/README.md).
These are remapping checks on input data. The third output is reserved
for an independent comparison.

## Explorer

Use **Compare ABN02** on a current or saved frame. Changing the time
updates the offset. Switching to radius displays number density converted
to mass density and enclosed mass. The two initial-profile controls
restore step zero. The external comparison is available only when
the starting input and the relevant bundled reference are verified.
For the original catalogue use `?run=run49&view=abn02-next` for mass
and `?run=run49&view=abn02-next-density` for radius. Run 46 shows the
red output as its next reference. Neither comparison feeds the solver.
