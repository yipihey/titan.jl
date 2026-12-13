# How the radial mesh leaves the origin

Both [Run 34](base/grid.csv) and [Run 35](fine/grid.csv) cover
the entire sphere. Each starts at r = 0 with zero configured inner
mass. The radius remained exactly zero at every saved step. The
first shell volume is 4πr₁³/3, where r₁ is the first positive face.
The central face has zero area. A regular centre can still develop
numerical heating. In particular the [inward convective power](../)
crosses the outer face of the central shell.

| Quantity | 100 shells | 103 shells |
|---|---:|---:|
| [Control history](base/origin.csv) and [refined history](fine/origin.csv), including initialization | 321 | 313 |
| First radius in solar radii | 0.03 | 0.0075 |
| Second width / first width | 0.27730 | 1.00000 |
| First exterior width / preceding width | 0.27730 | 1.10919 |
| Subsequent exterior ratio | 1.27730 | 1.27730 |
| Largest first-shell fractional mass discrepancy | 2.52e−7 | 1.09e−9 |
| Largest over all enclosed masses | 2.52e−7 | 6.74e−7 |
| Maximum absolute solved mass at r = 0 (g) | 6.30e−8 | 1.08e−11 |
| Maximum absolute solved velocity at r = 0 (cm/s) | 1.87e−25 | 6.89e−28 |

The stored solved inner mass and velocity have small nonzero
residuals in some outputs. The grid position is fixed separately.
From each checkpoint integrate the shell mean densities in extended
precision, using the difference of cubes of the stored radii. Compare
each cumulative result to the enclosed mass variable on its outer
face. Divide the signed difference by the integral. This checks the
mass equation at each snapshot and leaves the states unchanged.
A separate continuity check is needed to measure mass conservation
through time.

The refined run [stopped at step 312](stop/status.toml) with the
same clock limitation as the [control](../../). Its next proposal
of 0.0069906 s could not advance the absolute time. The last central
temperature was 12506 K. The [checkpoint hash](stop/latest.toml)
and the [full prefix](../history/) identify the preserved run.

## A smooth comparison

The original logarithmic grid has a large first cell followed by
a narrower one. Subdivision removes that narrowing but also changes
the first radius. In the smooth trial, the first width is again
0.03 solar radii and only the interior spacing prescription changes.
The original log-to-power conversion rounds this radius about
1.7e−6 cm below the new value. The outer radius and enclosed mass
are identical. The second width grows by 5.54%, 1.30% and 0.30% on
the [100](initial-100.csv), [200](initial-200.csv) and
[400](initial-400.csv) shell initial grids. The 100-shell grid
approaches a width ratio of 1.265 near the outer boundary.
A smooth mesh cannot establish the cause of the heating on its own.

The two-step Eulerian check preserved all radii exactly. The maximum
enclosed mass discrepancy over three snapshots was 2.51e−16 in magnitude.
The managed continuation test compared an uninterrupted run and a
restart after step one. The states, histories and binary profiles
matched for both kinds of spacing.

## Measuring the startup transient

Run 37 uses solver `8e853c37aa19cb5e4773d545780da1e048663e62`
and starts from the z = 19 input with coupled H₂ transfer. The
manifest, configuration and boundary files match Run 34 byte for byte.
The [record](smooth/) includes the initial checkpoint digest. Compare
the [logarithmic](start-log.csv) and [smooth](start-sinh.csv) runs
at identical accepted times and step durations. Only the first sphere
is effectively the same near the centre. Changing the spacing also
redistributes shells throughout the envelope.

For locally homologous flow, q = u/r is constant. The relative gap
is |q₁ − q₂| divided by the larger absolute value at the first two
positive radii. Leave it undefined when both vanish. This measures
departure from linearity over different radial intervals. It is
not an error estimate. A reversal counts a strict sign change in
velocity between checkpoints at any positive radius. The signed
first-face increment includes the change from the initial state.
Temperatures are in K, densities in g/cm³ and momentum terms in
cm/s². The latter are instantaneous profile values at the first
positive radius. The velocities come from the full checkpoints.

Through step 20 at 13297026920.318604 s the accepted times and step
durations match exactly. The central temperature decreases at each
output on both meshes. Its largest absolute difference is 4.57e−10 K.
The largest relative density difference there is 3.27e−12.

| First 20 accepted steps | Log | Smooth |
|---|---:|---:|
| First-face slowdown on step 2 relative to step 1 | 0.02084% | 0.04780% |
| Largest relative gap in q | 3.353e−5 | 2.876e−4 |
| Relative gap in q at step 20 | 1.494e−7 | 1.355e−7 |
| Velocity sign reversals between consecutive outputs | 0 | 0 |

The first face moves inward and slows down only on step 2. Smoothing
the grid leaves this transient in place. The first step spans about
134 central sound crossings, using the endpoint sound speed inferred
from the exported Mach number. The samples cannot resolve oscillations
on that scale. The [shorter-step comparison](crossing/) reveals
nonconverged central accelerations. See the [pressure resolution
check](../). Neither this startup interval nor
the spacing alone explains the later central heating.

## Inspecting the grid

The [terminal audit](smooth/) extends Run 37 to its precision stop
and measures the inward heat at the first face.

The Explorer structure plots and profile CSV include `dr_cm` and
`width_ratio`. These values use the published Float32 logarithms
of the outer radii and assume a regular centre. The first ratio is
undefined. Identical stored radii leave a gap. Use the checkpoint
audit for exact origin checks or thin shells. The mobile browser test
compares each exported width and successive ratio against a bound
from rounding the logarithms on both sides of both shells.

## Reproduction

Use the clean solver checkout 8e853c3 and the original manifests.
Set BASE and FINE to the original run directories and OUT to a fresh
directory. The grid check reads each checkpoint. Run with one Julia
and one BLAS thread.

```sh
mkdir "$OUT"
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project=. -e '
include("scripts/cloud_grid.jl")
audit_grid(ARGS[1],320,joinpath(ARGS[3],"base"))
audit_grid(ARGS[2],312,joinpath(ARGS[3],"fine"))
for n in (100,200,400)
    s = Titan.ABN02.production(:z19;nz=n,spacing=:sinh).st
    for row in grid_profile(s.r)
        Experiment.append_row(joinpath(ARGS[3],"initial-$n.csv"),row)
    end
end' "$BASE" "$FINE" "$OUT"
bin/titan run z19 --nz 100 --spacing sinh --inner-rsun 0.03 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 512 --until 136853835481474.06 --wall 14400 --out "$NEW"
```

The cloud uses Julia 1.12.6 with `-O2` and one thread. NEW must be
a fresh run directory. Compare the two times and radii explicitly
when sampling the new state, since interior faces generally differ.

Run the following from the analysis checkout. Set GRID to this
directory, BASE and NEW to the archived Runs 34 and 37, and BASE_URL
to the control in the Explorer. The hash check requires the original
run files, including their provenance. Use a working Playwright install.

```sh
python3 -B scripts/cloud_prefix.py --at-least "$NEW" 20 "$GRID/smooth"
python3 -B scripts/cloud_acoustics.py --central-flow "$BASE" 1 20 > "$OUT/start-log.csv"
python3 -B scripts/cloud_acoustics.py --central-flow "$NEW" 1 20 > "$OUT/start-sinh.csv"
for file in start-log.csv start-sinh.csv; do
    cmp "$OUT/$file" "$GRID/$file"
done
python3 -B scripts/cloud_resolution.py "$BASE" 1 242 320 > "$OUT/resolution.csv"
node test/explorer_resolution.cjs "$BASE_URL" "$OUT/resolution.csv"
```
