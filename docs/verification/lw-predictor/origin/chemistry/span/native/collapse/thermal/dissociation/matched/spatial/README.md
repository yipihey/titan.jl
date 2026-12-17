# Refining the first sphere

[Matched clocks](comparison.csv) · [Refined history](history.csv) · [Checkpoints](spatial.tar.xz)

Runs 81–83 start again at z = 19 with 86 shells. The first sphere of
[Run 77](../README.md) now contains 16 shells with the same outer
radius. Both origins have exactly zero radius and enclosed mass.
The 71 common positive face radii agree within 8.23 × 10⁻¹⁵ relative.
The early thermal state is nearly uniform inside this sphere.
The central samples on the two grids average different volumes.

| Years | Accepted steps on both grids | Central T, 86 shells (K) | Absolute ΔT (K) | Absolute change in central molecular fraction |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 34 | 174.1946 | 3.09 × 10⁻¹⁰ | 1.46 × 10⁻¹⁶ |
| 1,000,000 | 52 | 186.5337 | 2.13 × 10⁻⁹ | 5.50 × 10⁻¹⁶ |
| 3,000,000 | 65 | 124.2314 | 1.62 × 10⁻⁸ | 4.42 × 10⁻¹⁵ |

Each calculation used 203 H₂ transfers. The 71 and 86 shell runs used
1393 and 1246 GMRES iterations respectively. Both give a dimensionless
LW exposure estimate of 7.05 × 10⁻⁶ through three million years.
For each accepted step multiply its duration by the maximum unshielded
forward dissociation rate across all shells at the endpoint, then sum.
This is a screening diagnostic. It omits intermediate stages, can sample
a different shell at each step and does not measure numerical error.
See the [equal-time LW tests](../../forces/retry/block/README.md).
These early comparisons do not test the late central cooling in
[Run 80](../centre/README.md).

## Verify

Use the parent extraction through Run 79 and the same environment.
The solver source is identical to the copy stored with Run 77.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here="$p/matched/spatial"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/spatial.tar.xz" -C "$root"
python3 -B scripts/native_collapse.py --central --lw --mass-closure \
    "$root"/matched/{z86,z86-1M,z86-3M} | cmp - "$here/history.csv"
python3 -B test/check_native_cloud_mesh.py "$root"/matched/{z71,z86} \
    "$p/matched/centre/history.csv" "$here/history.csv" | cmp - "$here/comparison.csv"
```

## Repeat from the original cloud

Use the parent setup with a fresh trials directory and the same cache.
Run 84 continues beyond the three archived segments.

```sh
"$M/bin/titan" run z19 --cloud-msun 20000 --existing-cache --nz 86 \
    --inner-rsun 1.117048362123127 --rtol 0.005 --compatible-gravity-work \
    --h2-tables "$LIT" --cia --matched-ir --support-msun 72.48364088190752 \
    --h2-iteration secant --every 1 --snap 1 --steps 256 --wall 5400 \
    --until 3.15576e12 --out "$trials/z86"
prev="$trials/z86"
for tag in 1M 3M collapse; do
    case "$tag" in
        1M) target=3.15576e13;;
        3M) target=9.46728e13;;
        collapse) target=3.15576e14;;
    esac
    dst="$trials/z86-$tag"
    grep -q 'state = "target"' "$prev/status.toml" || exit 1
    "$M/bin/titan" branch "$prev" --out "$dst" --existing-cache \
        --h2-tables "$LIT" --every 1 --snap 1 --steps 512 --wall 5400 --until "$target"
    prev="$dst"
done
```
