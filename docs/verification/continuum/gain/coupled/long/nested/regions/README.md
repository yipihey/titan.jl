# A shared radius can have opposite velocities

At 0.16877 pc, the 100-shell and 199-shell z = 19 simulations start
with identical enclosed gas mass and a speed of +653.22 cm/s. By
[step 28](grid-28.csv), at 340886771969.5717 s, their velocities
are **+1,980.42 and −488.40 cm/s** respectively. The time grids
match through that step. The comparison rejects the unequal
timestamps at step 29. Neither run continued from the other.

These velocities come from the outer faces of shells 80 and 159.
The explorer's `u` gives the arithmetic mean of each shell's inner
and outer face velocities. At the same step those means are +354.07
and −826.77 cm/s after conversion from km/s. For comparison with
the momentum equation use `u_outer_cm_s` and `trial_u_outer_cm_s`
in [the regional table](regions-28.csv).

At step 28 all 299 velocities downloaded through the phone explorer
matched the face means in the HDF5 checkpoints after Float32 rounding.
The comparison below checks the same identity on local exports.
The browser test `node test/explorer_hover.cjs "$URL"` with the
100-shell pilot selected checked the field and plot descriptions.
All 58 visible charts held their positions during probing on the
radius, zone and mass axes at widths of 375, 760, 1064 and 1300 px.

## What the two grids sample

The [digitized mass profile](../panels.csv) starts at 0.199673 pc.
Titan extends its mean interior density to the centre. The initial
coarse shell immediately outside 0.16877 pc reaches 0.21557 pc,
crossing this join. Its density falls by 10.1% relative to the
inner shell. Both fine shells at this face lie within the uniform
core. The temperature rises slightly across the face on each grid.

| [Initial measurement](regions-0.csv) | 100 shells | 199 shells |
|---|---:|---:|
| Inner and outer shell numbers | 80, 81 | 159, 160 |
| Radial span of the pair (pc) | 0.13213–0.21557 | 0.14933–0.19074 |
| Inner density (g cm⁻³) | 3.55352e−21 | 3.55352e−21 |
| Outer density (g cm⁻³) | 3.19522e−21 | 3.55352e−21 |
| Inner and outer T (K) | 176.31, 177.28 | 176.49, 177.00 |
| Pressure acceleration (cm s⁻²) | +8.736e−9 | −5.242e−10 |
| Gravity acceleration (cm s⁻²) | −4.882e−9 | −4.882e−9 |

The signed accelerations come from the [face comparison](../grid-0.csv).
On the two meshes the total gas masses within all 99 shared interior
radii agree initially to within 2.23e−16 relative. We integrated the
tabulated halo density and the shell gas masses independently of the
stored halo mass and gravitational acceleration. At steps 0, 10 and
28 all 99 coarse and 198 fine interior gravity samples matched after
one Float32 conversion. This checks the gravity field used for the
profiles. The physical halo remains an input assumption.

## How the velocity separates

For each face, M is half the sum of the two neighboring shell masses.
The momentum row evolves M u. Let I denote the integral of M times
the reported acceleration over time. The velocity change is
I/M_final + (M_initial − M_final) u_initial/M_final.
The table uses trapezoidal endpoint samples of the **forces**, with
the accepted durations from the checkpoints. The residual is the
actual change minus the change inferred from the sampled net force
and the mass term. It includes time sampling and storage error.
It cannot serve as a Newton residual or a discrete conservation test.

| Contribution (cm/s) | [100 shells](impulse100.csv) | [199 shells](impulse199.csv) |
|---|---:|---:|
| Gravity | −1,671.61 | −1,682.06 |
| Pressure | +3,019.76 | +534.96 |
| Advection | −25.63 | −1.84 |
| Changing face mass | +4.76 | +11.04 |
| Actual velocity change | +1,327.20 | −1,141.62 |
| Residual | −0.086 | −3.721 |

The viscosity contribution vanishes and radiation contributes less
than 4e−8 cm/s in magnitude. Pressure dominates the separation over
this interval. The analysis retains the initial profile and isolates
a resolution sensitivity. It does not establish a converged solution
or explain the much later rapid heating in the central shell.

## Whole shells and the boundary term

For a sphere ending at interior face n, split the mass of each shell
equally between its two faces. Sum r times the signed force. The
centre contributes zero and the outermost face receives half of
shell n's mass. Faces strictly inside receive their full dual mass.
The pressure force at an interior face is 4πr² times the jump in
gas plus turbulent pressure. Telescoping the sum gives

    pressure moment = 3 V (volume-mean pressure − surface pressure)
    surface pressure = (m[n+1] P[n] + m[n] P[n+1]) / (m[n] + m[n+1])

Here m denotes shell mass. The surface expression follows from the
momentum weights. It is not a prescribed boundary condition. The
last acceleration still samples both sides of the cut. The table
normalizes each moment by the magnitude of the corresponding
gravity moment. Both contributions use that same denominator.

| Radius (pc) | Step | Grid | Interior pressure | Boundary pressure | Total pressure | Net |
|---:|---:|---:|---:|---:|---:|---:|
| 0.16877 | 0 | 100 | −0.0711 | +0.7036 | +0.6325 | −0.3682 |
| 0.16877 | 0 | 199 | −0.0949 | −0.0248 | −0.1197 | −1.1204 |
| 0.16877 | 28 | 100 | +0.0557 | +0.7219 | +0.7776 | −0.2353 |
| 0.16877 | 28 | 199 | +0.0335 | +0.2247 | +0.2582 | −0.7425 |
| 0.44923 | 28 | 100 | −0.8958 | +0.9236 | +0.0278 | −1.0363 |
| 0.44923 | 28 | 199 | −1.5756 | +1.1653 | −0.4103 | −1.4924 |

At 0.16877 pc the last face accounts for most of the difference.
At 0.44923 pc there is also a large difference in the interior.
The maximum relative enclosed gas mass difference at [step 28](regions-28.csv)
is 0.2701%, at 0.16877 pc. A close mass match can coexist with
opposite signs of the gas velocity.

The older [time refinement](../time/README.md) sums only complete
dual cells and uses the rounded explorer radii and masses. The
whole-shell comparison uses Float64 checkpoint weights and includes
the final half shell. At 16516135376983.941 s and 0.16877 pc it gives
pressure ratios −2.3800, −2.3227 and −2.3171 at tolerances 0.005,
[0.0025](time-half.csv) and [0.00125](time-quarter.csv). These are
three time controls on the same 100-shell mesh. The [199-shell
comparison](../equal/README.md) gives −2.4346 at the same time
and tolerance 0.005.

## Reproduction and limitations

Use analysis f09c655, Python 3.11+ and h5dump. BASE, GRID and TIME
refer to the [original experiments](../README.md#time-refinement-control-and-reproduction).
QUARTER is the [additional tighter run](../time/quarter/README.md).
Set HERE to this directory and OUT to a fresh location. All four
simulations use solver 601792e. The [fine-grid manifest](fine/prefix.sha256)
covers initialization through step 238. It includes the checkpoint
digests and identifies the boundary, inputs and provenance. The four
CSV histories alongside the manifest stop at the same step. The
original HDF5 files remain in the managed run directories.

```sh
mkdir "$OUT"
python3 -B test/test_force_window.py
python3 -B test/test_cloud_states.py
python3 -B test/test_cloud_acoustics.py
python3 -B scripts/cloud_prefix.py "$GRID" 238 "$HERE/fine"
python3 -B scripts/compare_cloud_forces.py "$BASE" 28 "$GRID" 28 > "$OUT/grid-28.csv"
for i in 0 28; do
  python3 -B scripts/compare_cloud_forces.py --regions "$BASE" "$i" "$GRID" "$i" > "$OUT/regions-$i.csv"
done
python3 -B scripts/compare_cloud_forces.py --regions "$BASE" 93 "$TIME" 128 > "$OUT/time-half.csv"
python3 -B scripts/compare_cloud_forces.py --regions "$BASE" 93 "$QUARTER" 173 > "$OUT/time-quarter.csv"
python3 -B scripts/cloud_impulse.py "$BASE" 1 28 80 84 85 88 > "$OUT/impulse100.csv"
python3 -B scripts/cloud_impulse.py "$GRID" 1 28 159 167 169 175 > "$OUT/impulse199.csv"
for f in "$HERE"/*.csv; do cmp "$f" "$OUT/$(basename "$f")" || exit 1; done
```

The xH2_mass column is the gas-mass-weighted mean of the local
fraction of hydrogen nuclei bound in H₂. T_mass_K uses the same
gas weights. Cell densities use g cm⁻³. The signed force terms
use the endpoint momentum equation, including advection. The net
is saved before individual Float32 rounding. The closure column
checks the sum against that net using the rounding bound of the
recorded terms. It does not measure physical equilibrium.

## Cost through step 176

The [solver log](fine/solver.csv) records 9,783 GMRES iterations,
14 Newton rejections and six error rejections through
9.971079263274053e12 s. The median measured wall time of 143
uninterrupted warm steps was 24.36 s. Those steps used 4,550.86
solver seconds in total. This is a subset of the run.

Exclude step 1 for compilation and the following steps for known
power, diagnostic and test pauses during the December 12 run.
The list includes the [earlier exclusions](../README.md).

```text
11 32 39 52 65 74 75 77 78 79 83 84 86 88 89 92 95 97 99 100
102 103 105 111 118 120 121 127 130 132 133 135
```

Step 160 required a Newton retry and step 165 required both Newton
and error retries. These costs belong to the numerical calculation.
For later timing studies also exclude step 191, which spans a pause
for the browser check.
