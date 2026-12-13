# Red dotted ABN02 cloud and the outer infall

The [startup comparison](startup/README.md) measures the central
temperature range and fastest outward flow in six red trajectories.

[Figure 2 of Abel, Bryan and Norman](https://arxiv.org/pdf/astro-ph/0112088#page=4)
identifies the red dotted curve with circles as the second output,
nine million years after z = 19. Time zero below is that second output.
This calculation cannot establish a continuous trajectory from z = 19.
Both red starts use solver `e8bbdcc5056d53a1308957dfea252ab4ce21a386`
and the [red data](../../../data/abn02_red_fig2.csv). The static halo
is the solid blue one. The figure has no DM curve at this intermediate
epoch. The fixed bath is the inherited 54.5 K approximation. The
[older initialization](../../../archive/lib/popiii/abn02red/README.md)
also motivates the choice of outer mass and the reconstruction of the
core. This test uses linear interpolation in the plotted coordinates.

| Quantity | Run 47, red-20k-cia | Run 48, red-full-cia |
|---|---:|---:|
| Role | Time evolution | Initial snapshot only |
| Gas mass (M☉) | 20,000 | 42,901.26 |
| Radius (pc) | 66.8323 | 200.7613 |
| Static DM mass inside (M☉) | 355,343 | 824,104 |
| Most negative face velocity (km/s) | −1.776 | −1.787 |
| Minimum gas T (K) | 165.03 | 165.00 |
| Peak gas T (K) | 1,111.37 | 1,111.71 |
| Last shell T (K) | 890.19 | 872.83 |
| Prescribed inflow (M☉/Myr) | 405.28 | 331.96 |
| Total H₂ mass (M☉) | 5.112 | 7.395 |

Both start at r = 0 with 200 zones and a first positive face of 0.03 R☉.
Velocity is zero at the origin and negative at every other face. The 47
red velocities are all negative. The strongest measured infall is
−1.78858 km/s at 3,346 M☉. The temperature peak is 1,118.18 K at
7,017 M☉, about 22.14 pc on the red curve. The old 22.55 pc domain
missed almost the entire decline beyond this peak. On the **blue**
curve it even missed the peak, at 28.32 pc. That earlier curve has a
positive inner velocity maximum of 0.21238 km/s. Its innermost point
is coincident with the zero ordinate to plot resolution. The fitted
−0.00048 km/s at that point is comparable to tick calibration error.
The archived blue run is unchanged.

The inner infall minimum in Run 47 occurs at faces 156 and 157,
enclosing 230.55 and 264.88 M☉ at −0.52079 km/s. The intervening
shell has an H₂ mass fraction of 0.001116. Farther out the temperature
minimum of 165.03 K lies at a mass midpoint of 904.55 M☉. These are
distinct features of the initial cloud. Neither defines a bound core
by itself. The H₂ mass in the table counts only molecules.

Panel B fixes the mass. Its inverse sets the outer radius. The outer
density follows the inside logarithmic mass slope. The inflow is held
fixed, so accumulated mass can grow. The outermost samples of H₂,
velocity and temperature end at 14,256, 19,667 and 19,987 M☉.
Each field holds its last value beyond its own limit. In particular,
the far exterior of Run 48 is a sensitivity case. The temperature
decline to 873 K is measured, the flat tail is assumed. The panel A
number density stops short of the very last radius of panel B.

The gas inside the measured flat core at 0.00924 pc uses the mean density
of the enclosed 0.09049 M☉. The red reconstruction restores v1's common
temperature and H₂ fraction there and takes speed proportional to radius.
The central gas starts at 254.14 K with molecular mass fraction 0.001401.
The initial ionization is a recombination estimate. Fixed inflow starts
now include the comoving [CMB flux](../continuum/README.md) for either
gas epoch. New starts, including the default red inflow, acquire these
corrections. A saved state is never rewritten. Convection, explicit H₂
lines, [collision-induced continuum](../h2/cia/README.md) and compatible
gravity work are active. No parcel evolution equation was added.

## Is the inferred density jump physical?

The [face audit](forces.csv) finds gas pressure acceleration pointing
inward at faces 132, 135, 139, 142 and 184. At face 132, 0.011694 pc,
it is 44.38 times the gravitational acceleration in magnitude.
[Shell density](panel.csv) rises 24.34% across this face from differencing
the interpolated panel B mass. Integrating panel A over those same shells
gives a 0.65% decline. A slope change in the plotted cumulative mass
creates a jump in its derivative. [Refining the sampling](red-20k-cia.csv)
alone does not eliminate such jumps. At high resolution the largest moves
near the temperature peak. [Full extent](red-full-cia.csv) uses the last
common face within panel A for the shared mass comparison. These are
sampling tests, not evolved convergence tests.

The [pressure trials](pressure.csv) are offline. Both conserve 20,000 M☉
and remap T and H₂ at the updated enclosed mass using the original
plateau mass. Ionization remains fixed by shell. A weighted decreasing
pressure fit moves 4.429 M☉, half the sum of absolute shell mass changes.
It converges in nine iterations. The largest density change is 17.4%.
Flat pressure in merged blocks gives zero local support and the remaining
outward density rise reaches 0.584%. The second trial integrates panel A
assuming 1.22 hydrogen masses per particle. It gives 18,510 M☉. A common
multiplier restores 20,000 M☉ and removes pressure and density rises to
roundoff. It moves 556.2 M☉ and reduces the centre density by 23%.
Neither trial validates the flux closure, the boundary reservoir, the
physical shock structure or the subsequent dynamics.

## First eight accepted steps of Run 47

The [startup check](startup.csv) spans 98,515,625 s (3.12 yr). All
positive-radius faces remained inward. The two innermost temperatures
differed by at most 7.45 × 10⁻¹¹ K in the checkpoints. The density
maximum remained in shell 133. Shell 189 contributed 7.53% of positive
H₂ cooling, using the exported net rate times the checkpoint shell
volume, excluding heating from the denominator. The maximum reported
turbulent to gas pressure ratio reached 2.04 × 10⁻¹². Across the first
16 rows of h2_stages.csv the largest absolute difference between held and
escaping power divided by escaping power was 4.58 × 10⁻¹¹. This checks
the line energy ledger. It cannot exclude overlap with continuum physics.
The first step including compilation took 317 s and steps 2–8 took
19–20 s each on the shared host. The interval is too short to establish
stability or collapse.

[Run 47 hashes](red-20k-cia.sha256) and [Run 48 hashes](red-full-cia.sha256)
identify the original files. Provenance and binary hashes are specific
to these runs. Use the physical comparisons below on a new run.

See the [continuous density trial](density/README.md) for the observed
velocity reversal, force refinement and first sound crossing.

## Reproduce

Use the solver revision for the two fresh runs, the analysis checkout for
the checks, Julia 1.12.6 and the pinned project manifest. Set TABLES to
the literature directory and OUT to a new working directory. Run 48 used
-O0, Run 47 used -O2. Both used --compiled-modules=existing -t1.
The managed commands below expect a Julia executable on PATH with the
corresponding flags. Keep BLAS, Julia and GC at one thread.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
here=docs/verification/red
python3 -B scripts/abn02_z19.py --red "$TABLES/ABN02/ABN02.pdf" > "$OUT/red.csv"
grep -v '^#' "$OUT/red.csv" > "$OUT/rows"
grep -v '^#' data/abn02_red_fig2.csv | cmp - "$OUT/rows"
red_cloud() {
  bin/titan run eulerian --cloud-msun "$1" --nz 200 --rtol 0.005 --compatible-gravity-work \
    --h2-tables "$TABLES" --cia --every 1 --snap 1 --steps "$2" --wall 3600 --out "$OUT/$3"
}
red_cloud 42901.25530780174 0 red-full-cia
red_cloud 20000 256 red-20k-cia
for name in red-20k-cia red-full-cia
do
  python3 -B scripts/red_profile.py "$OUT/$name" | cmp - "$here/$name.csv"
done
run="$OUT/red-20k-cia"
python3 -B scripts/abn02_initial.py "$run" 1 8 | cmp - "$here/forces.csv"
python3 -B scripts/red_profile.py "$run" --startup 8 | cmp - "$here/startup.csv"
python3 -B scripts/abn02_density.py --red --mesh "$run" | cmp - "$here/panel.csv"
julia --startup-file=no --project=. -O0 --compiled-modules=existing -t1 \
  scripts/abn02_pressure.jl --red "$run" "$here/panel.csv" | cmp - "$here/pressure.csv"
python3 -B test/test_red_profiles.py
julia --startup-file=no --project=. test/test_red_cloud.jl
```

Open the explorer with `?run=run47&view=abn02` for the original phone
catalogue or select **ABN02 initial profile** in a new catalogue.
Circles mark the source vertices for temperature, velocity and H₂.
The H₂ conversion divides by the initial hydrogen mass fraction.
Lines show shell samples. Velocity averages both bounding faces.
The viewer only overlays matched source hashes. Test a red URL using
`node test/explorer_abn02.cjs "$URL"`. On a 375 pixel viewport both
runs displayed 44 temperature, 47 velocity and 39 molecular samples.
