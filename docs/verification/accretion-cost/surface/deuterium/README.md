# Deuterium inside the detected surface

At Run 100 step 1429, the enclosed D mass rose by 2.71107 × 10⁻⁸ M☉.
The outward move of the selected surface accounts for **97.85%** of
the increase. Only 5.83337 × 10⁻¹⁰ M☉ accumulated at fixed radius.
At step 577 the surface retreated and the reported D mass fell even
though the larger sphere gained D. The fixed-radius term includes
transport, mixing and reactions. It cannot isolate burning.

| Step | New selected face | D inside (M☉) | Fixed-radius change (M☉) | Face contribution (M☉) |
| --- | ---: | ---: | ---: | ---: |
| 577 | 19 | 2.982e-8 | +1.833e-9 | −1.499e-8 |
| 578 | 19 | 3.140e-8 | +1.580e-9 | 0 |
| 1429 | 22 | 6.538e-7 | +5.833e-10 | +2.653e-8 |
| 1430 | 22 | 6.545e-7 | +6.998e-10 | 0 |

The [early](early.csv) and [late](late.csv) samples have mean D mass
fractions near 3.79031 × 10⁻⁵. The modeled D luminosity is zero at
each sampled endpoint. These data do not establish ignition, or place
a limit on burning between the samples.

For each one-based face index j, sum X_D Δm over j−1 shells from
the origin. X_D counts D nuclei in every chemical form. The check uses
2Y_D from the checkpoint and separately integrates X_D ρ ΔV, including
the low word of density. It compares the same two radii as the
[gas mass check](../README.md). The first valid inventory after a gap
has no step difference.

The browser uses exported Float32 log profiles and the full precision
surface or shock mass at the outer edge. For each shell, the export
uncertainty sums Δm δX and (X + δX) δΔm, where δΔm adds the errors
on both faces. Bounds on the log values are converted to linear units
before combination. They cover export rounding only. Missing shells
and unresolved mass differences leave gaps. An unchanged surface has
exactly zero face contribution by definition.

## Replay

Use Run 100 from solver `d8a19c71`, Python 3.11+, h5dump and Node
with Playwright Chromium. The [input hashes](inputs.sha256) identify
the seven original checkpoints and configuration without a second
copy of the HDF5 files. Use a new output directory.

```sh
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/surface/deuterium
mkdir "$OUT"
(cd "$RUN" && shasum -a 256 -c -) < "$d/inputs.sha256"
python3 -B scripts/cloud_slice.py "$RUN" 575 578 "$OUT/early"
python3 -B scripts/cloud_slice.py "$RUN" 1428 1430 "$OUT/late"
for part in early late; do
    python3 -B test/check_deuterium.py "$OUT/$part" "$OUT/$part.csv" explorer/index.html
    cmp "$OUT/$part.csv" "$d/$part.csv" || exit 1
done
```

The mobile browser check downloads the history CSV and compares each
inventory and change with the checkpoint values within the displayed
export uncertainty. It also checks missing data, a skipped step,
a uniform abundance, a stratified profile, reload and control widths.
Use `?run=run100&view=deuterium-step&step=1429` in the explorer to
inspect the fixed-radius contribution.
