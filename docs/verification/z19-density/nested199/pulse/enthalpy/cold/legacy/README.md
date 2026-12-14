# Does the v1 convection calculation remove the cold shell?

The v1 face prescriptions still carry energy from the cold shell into
hotter gas. On the [Run 58 snapshots](58-summary.csv), the two changes
together reduce the cooling rate of shell 138 at step 93 by 2.90%.
This is a fixed-state test. The feedback in a new trajectory is unknown.

| Run, step, shell | Current | v1 frequency | v1 geometry | Both |
|---|---:|---:|---:|---:|
| 58, 69, 139 | −0.262825 | −0.262490 | −0.256767 | −0.256440 |
| 58, 93, 138 | −1.992298 | −1.995409 | −1.931540 | −1.934556 |
| 57, 240, 16 | −241.454 | −241.454 | −312.994 | −312.994 |

Rates in erg g⁻¹ s⁻¹ are minus the outer minus inner convective
luminosity divided by shell mass. At each epoch select the shell of
largest absolute current rate and evaluate all variants there. The
[coarser grid](57-summary.csv) can show appreciably larger changes.
The histories have different ages. Across 2,970 fine and 1,683 coarse
interior face samples, 1,714 and 155 respectively have nonzero current
flux. None of the alternatives reverses a nonzero flux to the opposite
sign. Zero flux is excluded from the reversal count.

## What was changed in the diagnostic

* Frequency uses a single √(g δ_frozen / (8 H)) on the face, replacing
  separate zone values of |w|/ℓ. H = P/(ρg) here.
* Geometry uses H, mixing length α / √(H⁻² + r⁻²) and a normalized
  hydrostatic pressure jump −g m_dual / (4πr² P) in the archived
  buoyancy and flux functions. The dual mass is half the sum of the
  adjacent shell masses, consistent with the current momentum row.
* Both retain the actual speed, gravity including the halo, microphysics,
  opacities, evolved ambient pressure and equilibrium radiation in the
  parcel response. This isolates two differences with the archived
  calculation. It leaves the [heat capacity problem](../README.md) intact.

See `archive/julia/TitanResidFast.jl` around lines 1032–1063 and 1176,
`archive/julia/TDC.jl`, and `scripts/cloud_v1_faces.jl`. The latter
loads the archived face kernels and checks the current values before
substitution. The independent reader checks the gas and radiation
forces, fluxes and signed heat against the original Float32 frames.
The [fine](58-peaks.csv) and [coarse](57-peaks.csv) details identify
each face by the shell on its inside. Speeds are in cm/s, pressure and
stress in dyn/cm², flux in erg cm⁻² s⁻¹ and acceleration in cm/s².
The radial stress difference alone is not the radiation force. For
example at step 93, face 138, the former gives +1.65e−11 and the
radiation momentum row +6.40e−20. Material pressure gives −1.10e−6
and gravity −1.32e−9. The stored pressure row includes turbulent pressure.

The original attempt to include steps 280 and 328 of Run 57 stopped
at 280. The zero-correction gas energy differed from the old state,
so no rates are reported for either step. The separate
[rounding test](../../../../../rounding/README.md) investigates that failure.

## Reproduce

Use the [Run 57 through-328 manifest](../../../../../surface/later/README.md)
as PIN57 and the [Run 58 step 93 manifest](../prefix.sha256). Set RUN and
FINE to the corresponding runs, SOLVER to `900a318f`, TABLES to the same
table directory and OUT to a new directory. From the verification root
with the same single-thread settings run in Bash

```bash
set -eo pipefail
mkdir "$OUT"
v=docs/verification/z19-density/nested199/pulse/enthalpy/cold/legacy
for n in 57 58
do
  if [[ $n == 57 ]]; then
    root=$RUN
    pin=$PIN57
    steps=(0 23 34 41 42 43 49 54 60 70 100 120 160 180 200 220 240)
  else
    root=$FINE
    pin="$v/../prefix.sha256"
    steps=(0 23 34 45 49 54 63 69 71 72 79 80 83 89 93)
  fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
    scripts/cloud_v1_faces.jl "$TABLES" "$root" "$pin" "$OUT/$n" "${steps[@]}"
  python3 -B test/check_v1_faces.py "$root" "$pin" "$OUT/$n/faces.csv" \
    "$OUT/check$n" "${steps[@]}"
  for name in peaks summary
  do
    cmp "$OUT/check$n/$name.csv" "$v/$n-$name.csv"
  done
done
```
