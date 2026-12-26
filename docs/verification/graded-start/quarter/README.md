# Three nested grids at startup

F (Run 106), J (Run 107) and Q (Run 108) contain 101, 137 and 209 shells.
See the [matched collapse profiles](collapse/README.md) for later evolution.
The [surface event comparison](sonic/README.md) separates the molecular
threshold from the resolution-dependent sonic search.
Q quarters the innermost sphere in radius starting at zero and the next
35 shells in log radius. J halves the same parents. All three retain the
same outer envelope, static halo and fitted pressure boundary. See the
[envelope study](../envelope/README.md) for the effect of moving that boundary.

Each regenerated [initial state](initial.csv) matches its checkpoint exactly.
The greatest differences at original faces relative to F are 4.64e−15 M☉
in enclosed mass and 1.14e−13 cm/s in velocity. The gas pressure drop
integrated over the fit supplies 73.4231% of the gravitational weight.
The initial condition deliberately allows inward acceleration.

## Can the gas pressure difference resolve the weight?

[Face data](support.csv) use the outer face of shell i. The pressure drop
is the inner minus outer gas pressure. The weight is the magnitude of
gravity (gas plus halo) times the mean of the adjacent shell masses,
divided by face area. Both are in dyn/cm². Support is their ratio. The
signed acceleration error is the drop minus the fitted fraction of the
weight, multiplied by area and divided by the same dual mass.

| Grid | Fitted faces | Zero drop | Reversed drop | Peak absolute acceleration error (cm/s²) |
|---|---:|---:|---:|---:|
| F | 84 | 11 | 0 | 6.49e−16 |
| J | 120 | 24 | 0 | 9.46e−16 |
| Q | 192 | 52 | 3 | 1.93e−15 |

The residual relative to local pressure stays below 6e−16. Near the
origin the required drop can be smaller than one Float64 spacing in
pressure. This diagnostic measures the initial gas pressure fit alone.
It excludes radiation, turbulent pressure, advection and time evolution.

## Evolution at equal clocks

All 26 snapshots match in both components of the physical clock through
1.01000673176e11 s. Across [F–J](FJ.csv), [F–Q](FQ.csv) and [J–Q](JQ.csv)
the maximum difference in velocity change is 1.50e−7 cm/s over shared
faces and 2.28e−10 cm/s at the first shared face. The mass-weighted
central temperature difference stays below 5e−10 K. The sum of absolute
shell differences in net H₂ power divided by the sum of absolute parent
powers in the refined region stays below 1.41e−8. These tiny differences
give no reliable order of convergence and cannot rule out a common
startup wave or a later instability.

Q used 588.25 solver seconds with no rejected steps, including 95.37 s
on step one. Steps 2–25 averaged 20.54 s on one Julia thread. Compilation
before the solver started was substantial and excluded from these times.
The step-25 checkpoint SHA-256 is
`0d918c32e92bc31229842393b49e54b3b7363389f9bdb075894c3ce35e0637fe`.

## Reproduction

Use the [same inputs](../envelope/README.md), Julia 1.12.6 and fresh
paths SRCQ, Q and OUT. Pilot source 682e39d6 is reproducible from the
archived J project and the three production files changed in 61a5bbac.
Run from the audit checkout.

```sh
git worktree add --detach "$SRCQ" c345dfc6dfb77613edfb78a377a5488ab1b81847
git diff 61a5bbac^ 61a5bbac -- bin/titan scripts/experiment.jl src/experiments/ABN02.jl | git -C "$SRCQ" apply
cp "$SRCJ/Manifest.toml" "$SRCQ/"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
(cd "$SRCQ" && python3 -B bin/titan run z19 --cloud-msun 20000 \
  --nz 209 --core-cells 4 --refine-log 35 4 --inner-rsun 0.02316917068133499 \
  --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir \
  --support-msun 72.48364088190752 --h2-iteration secant --precond-lw \
  --correct-thermal-groups --h2-tables "$TABLES" --out "$Q" \
  --every 1 --snap 1 --steps 25 --wall 1800 --until 3.15576e14 \
  --h2-spectrum racppk --reconstruct-ir --compensated-density \
  --compensated-exchange --compensated-atomic-lines)
julia --project="$SRCQ" --startup-file=no --compiled-modules=existing \
  scripts/graded_envelope.jl "$TABLES" "$F" "$J" "$OUT" "$Q"
python3 -B scripts/graded_envelope.py "$F" "$J" 25 --inner 36 > "$OUT/FJ.csv"
python3 -B scripts/graded_envelope.py "$F" "$Q" 25 --inner 36 --parts 4 > "$OUT/FQ.csv"
python3 -B scripts/graded_envelope.py "$J" "$Q" 25 --inner 72 > "$OUT/JQ.csv"
```
