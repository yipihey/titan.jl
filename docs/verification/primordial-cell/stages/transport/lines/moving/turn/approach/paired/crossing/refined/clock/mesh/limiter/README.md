# Does the smaller startup impulse persist?

The velocity difference between refinements stays smaller for the
bounded van Leer reconstruction through the samples around 100,000 s.
The molecular fraction difference does not show a clear improvement.
These are independent experiments starting at Run 69 checkpoint 260.

[First step](../density/endpoint/arrival/README.md) ·
[Time brackets and costs](results/summary.csv) ·
[Root mean square differences](results/rms.csv) ·
[Largest discrepancies](results/comparison.csv) ·
[Mass averages](results/bracket.csv)

## Comparing like masses

Use the [same spatial study](../README.md) with two or four parts
per original cell in shells 11–25, giving 115 or 145 shells in all.
Only the initial slopes change. The van Leer slope uses the harmonic
mean of the two gradients when they have the same sign, limited so
that each end stays within the neighboring averages. Extrema are flat.
Keep the same thermal energy correction, gas composition, gravity,
opacity data, line solver, momentum equation and time controller.
The tests check the mass, elemental inventories, energy and equation
of state on the new grid. Neither method reconstructs the 3D flow.

At each of the original mass coordinates 10–25 take the two-part
value minus the four-part value. Compare velocity at the common
outer face. Compare pressure by volume and temperature and H₂ by
mass over the original shell. H₂ counts H nuclei bound in molecules
per H nucleus. For relative errors use the later four-part value as
the denominator for both samples. Report the RMS over 16 positions
at the first samples at or beyond 100,000 s. Parentheses give the
range across all four combinations of earlier and later samples.
Each combination uses one snapshot per grid across all radii.

| Quantity | Minmod | Bounded van Leer |
|---|---:|---:|
| Velocity (m/s) | 181.6 (165.0–205.1) | 114.7 (98.0–141.2) |
| Pressure (%) | 5.50 (4.62–8.11) | 4.38 (3.92–6.90) |
| Temperature (K) | 203 (112–315) | 158 (103–274) |
| H₂ fraction | 0.00219 (0.00219–0.00404) | 0.00211 (0.00210–0.00429) |

Minmod's later samples differ in time by 93 s and van Leer's by
411 s. The ranges describe sampling sensitivity. Only the velocity
ranges above are disjoint. Even the peak pressure and H₂ differences
at the later samples increase from 8.12% and 0.00664 to 8.81% and
0.00718. Two grids and asynchronous samples cannot establish an
order of convergence. No default has changed.

## Solver cost

The two van Leer calculations used 318 and 334 Newton corrections,
with no rejected steps. LW had the largest normalized residual before
168 corrections. Other equations were still above tolerance every
time. At the only final correction led by LW (four parts, first step,
first line pass, shell 57), LW scored 2.343 × 10⁻⁸ and the largest
other transport or material error was 2.142 × 10⁻⁸. Both exceed the
10⁻⁸ tolerance. Group 2 led the remaining 81 final corrections.
See [which equations led](results/ranking.csv) and the
[guarded radiation comparison](../../reuse/README.md).

## Reproduction

Use the environment and tables of the [mesh comparison](../README.md).
Run the first command to verify the original grids and both new
prefixes, including the archived initial conditions and all balances.
The second also replays steps 39 and 41 from their preceding
checkpoints using a fresh Julia process. Use new output directories.

```sh
bash test/verify_ion_mesh_limiter.sh "$OUT/review"
bash test/verify_ion_mesh_limiter.sh "$OUT/cold" "$IV" "$TABLES"
```

For fresh histories use the command in the parent study with
`$OUT/cold/solver` and `$OUT/cold/driver/test/ion_mesh.jl`. Set
`PARTS` to 2 or 4 and `LINEAR` to `vanleer`. Keep the original
target of 280078.94998916204 s so the controller takes the same
steps across 100,000 s. The 11.56 MB archive contains only the two
new prefixes through their respective upper samples, including every
accepted checkpoint. The other runs are reused from the parent archive.
