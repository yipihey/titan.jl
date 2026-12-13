# Refining just the central sphere

Run 35 starts at z = 19 using solver
`27876c932f8ebe55bf026d5211cbd70b1239db6a`. Run 34 is the
[100-shell control](../). The new mesh divides the innermost
0.03 solar radii into four equal radial widths. It keeps the
99 exterior shells fixed. This isolates sensitivity to the central
mesh where the [earlier trial](../../donor/stop/) developed strong
inward heat transport. The second mesh alone cannot establish a
convergence order.

The launch record matched all 86 source hashes in the clean checkout.
Both runs use the same configuration, boundary data and Julia manifest.
All 100 positive face radii and the [outer gas, radiation and
composition fields](initial.csv) match at initialization. Recomputing
the line transfer changed 120 of 6,237 outer H₂ level populations.
The largest absolute change was 1.32e−23. The public Explorer served
the same 51,088 bytes as the initial local profile.

## First step

At 2,000,000 s the first shared face is at 2.0871e9 cm. The saved
[gravity accelerations](pair1/forces.csv) agree at −2.7254e−17 cm/s².
Pressure acceleration is −2.51e−15 cm/s² in the control and zero
on the refined grid. The control pressure jump is only −6.46e−27
dyn/cm². Subtraction of nearly equal pressures makes a relative
comparison of accelerations unreliable here. The [outer density and
temperature](outer1.csv) differ by at most 2.14e−13 fractionally.
The [mass-weighted central temperatures](pair1/regions.csv) differ
by about 3e−11 K. Compare the same sphere by summing the four
inner shells, including for [H₂ rates](pair1/lines.csv) and
[convective power](pair1/powers.csv).

## Pressure resolution through step 20

At 13297026920.318604 s, [outer](outer20.csv) density and temperature
differences remain below 4.61e−12 fractionally. Inside the shared
sphere the [molecular inventory](pair20/lines.csv) is 5.07e−11
lower fractionally on the finer grid. The [pressure acceleration](pair20/forces.csv)
in the control is now outward at +2.51e−15 cm/s². On the finer grid
it is again zero. Gravity agrees at −2.7254e−17 cm/s².

At a face of radius r the pressure drop required to offset gravity
alone is |g| times the mean of the two adjacent shell masses divided
by 4πr². This is a scale for comparison. The gas need not be static.
The two meshes assign different masses to the same face.

| At step 20 | [Control](base.csv) | [Refined](fine.csv) |
|---|---:|---:|
| Left gas plus turbulent pressure (dyn/cm²) | 4.165e−11 | 4.165e−11 |
| Float64 spacing there (dyn/cm²) | 6.462e−27 | 6.462e−27 |
| Drop to offset gravity (dyn/cm²) | 7.020e−29 | 5.599e−29 |
| Spacing divided by required drop | 92.05 | 115.42 |
| Zero jumps in first 20 endpoints | 3 | 6 |

The two independently rounded absolute pressures cannot represent
that balance. A more precise subtraction after rounding cannot recover
the missing difference. Across both sets of 20 endpoints the replayed
pressures reproduce every exported pressure acceleration at Float32
precision. The measured jumps range from −4 to +4 pressure increments.
The maximum [continuum residual](history/radiation_budget.csv) divided by
shell radiation energy is 5.85e−16. Neither the residual nor the early
agreement in bulk fields establishes accuracy of the central force.
These measurements do not establish a cause for the earlier thermal
runaway. No clamp or change to the evolution equations was applied.

## Reproduction

Use the [cloud environment](../../) and the [parent checks](../)
with a clean solver checkout and new output directories. Before the
cloud launch, all 207 smoke checks, seven supervisor checks and the
two-step Eulerian run passed. Use the same tables as the control.

```sh
bin/titan run z19 --nz 103 --core-cells 4 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 512 --until 136853835481474.06 --wall 14400 --out "$FINE"
```

From the analysis checkout, set BASE to Run 34, FINE to Run 35,
HERE to this directory and OUT to a fresh path. Checkpoints and
profiles remain in their original directories.

```sh
set -e
mkdir "$OUT"
for file in Manifest.toml config.toml boundary.toml
do
  cmp "$BASE/$file" "$FINE/$file"
done
python3 -B scripts/compare_cloud_states.py --split-core \
  "$BASE/ck/ck_000000000.h5" "$FINE/ck/ck_000000000.h5" > "$OUT/initial.csv"
cmp "$HERE/initial.csv" "$OUT/initial.csv"
for n in 1 20
do
  tag=$(printf '%09d' "$n")
  python3 -B scripts/compare_cloud_states.py --split-core \
    "$BASE/ck/ck_$tag.h5" "$FINE/ck/ck_$tag.h5" > "$OUT/outer$n.csv"
  cmp "$HERE/outer$n.csv" "$OUT/outer$n.csv"
  python3 -B scripts/compare_line_profiles.py "$BASE" "$n" "$FINE" "$n" \
    --nested --report "$OUT/pair$n"
  diff -r "$HERE/pair$n" "$OUT/pair$n"
done
python3 -B scripts/cloud_prefix.py --at-least "$FINE" 20 "$HERE/history"
```

For the pressure check, use the clean 27876c9 solver as SOLVER for both
meshes. The only source changes from the control concern initialization
and command-line options. The endpoint replay reads existing states
without advancing them. It checks the saved accelerations, gas heating
and Mach numbers before exporting the full precision pressures.

```sh
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" -e '
include("scripts/cloud_energy.jl")
for (root,out,shells) in ((ARGS[1],ARGS[2],2),(ARGS[3],ARGS[4],5))
    energy_history(root,out,1,20,shells)
end' "$BASE" "$OUT/base" "$FINE" "$OUT/fine"
python3 -B scripts/pressure_spacing.py "$BASE" "$OUT/base/energy.csv" 1 > "$OUT/base.csv"
python3 -B scripts/pressure_spacing.py "$FINE" "$OUT/fine/energy.csv" 4 > "$OUT/fine.csv"
cmp "$HERE/base.csv" "$OUT/base.csv"
cmp "$HERE/fine.csv" "$OUT/fine.csv"
```
