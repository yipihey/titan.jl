# How well does the grid resolve the shock?

[Endpoint work](visc.csv) · [Heating location](pairs.csv) · [Replay](replay.tar.xz) ·
[Shock profiles](noh.csv) · [Resolution comparison](shape.csv)

## Run 99, steps 1059–1185

At 1132, 89.72% of the artificial viscosity heating is in shells 17
and 18. Only 0.0122% is inside the low-speed core through shell 15.
The candidate surface through shell 17 includes 52.61%. By 1185 the
strongest adjacent pair has moved to 18 and 19 and accounts for 87.22%.
The surface still ends at 17 and now includes 10.24%. These diagnostics
help explain the [force changes](../later/README.md) at a fixed radius.

Across 127 endpoints the instantaneous heating rate spans 2.50–4.54 ×
10³⁷ erg s⁻¹. There is no negative dissipation. Stress and heating
vanish in the central cell. This tests the direct source only. A shock
can affect the interior through advection and pressure. The effective
number of heated shells, the inverse sum of squared heating fractions,
ranges from 2.22 to 2.62. The strongest adjacent pair contains 76–93%.

Independent stress and heat reconstruction from the velocity gradient
agree within 1.3 × 10⁻¹⁵ of the respective peak. The stress divergence
divided by the mean adjacent mass reproduces all 12,700 interior
accelerations at explorer Float32 precision. The sum of kinetic work
and heat less boundary input closes to 2.03 × 10⁻¹⁶ of the sum of
absolute terms. These are instantaneous rates. They do not check time
integration or prove that the shock has the right width.

## Controlled spherical inflow

The Noh test uses the first 30 shells of the step 1132 mesh, the
production artificial viscosity and the existing ideal monatomic
gas fixture. The initial density is 10⁻¹⁰ g cm⁻³, temperature 0.1 K
and inward speed v = 10 km s⁻¹. The origin is fixed at zero. Gravity,
chemistry and radiation are absent in this independent benchmark.
The cold strong-shock limit has speed v/3, downstream density 64 times
the initial density and temperature m_H v²/(3 k_B). The comparison
time 390873.984 s puts the analytic front at the outer face of original
shell 18. The outer boundary is beyond four shock radii, outside the
cold inflow feeding the front.

Each split divides the central radius uniformly and subsequent shells
logarithmically. The table uses the smaller timestep cap, final time
divided by 480 times the refinement factor. Radius and width are in
units of the analytic shock radius. Positions use linear interpolation
at the outermost increasing crossing of the specified infall fraction.

| Splits | 50% radius | 10–90% width | Mean absolute density error | Plateau T / target | Central density / target |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.111 | 0.824 | 29.3% | 1.421 | 1.314 |
| 2 | 1.083 | 0.488 | 17.2% | 1.305 | 0.933 |
| 4 | 1.054 | 0.255 | 8.48% | 1.154 | 0.742 |
| 8 | 1.031 | 0.127 | 4.05% | 1.073 | 0.630 |

Density error averages the absolute relative error inside the analytic
front by volume. Plateau temperature uses intersected volumes from
0.30 to 0.85 shock radii as in the existing benchmark. Doubling each
cap changes the 50% radius by less than 0.000006 shock radii. The
central cell density does not converge to the cold target, even as its
volume shrinks. These errors belong to this test alone. Resolving
the accretion shock requires a separate coupled refinement study.

## Reproduction

Use Bash in the verification tree. Follow the [branch setup](../../../retry/span/branch/README.md)
for Julia 1.12.6 solver d8a19c71 and the v1 tables.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
b="$d/retry/span"
a="$d/storage/run99"
r="$a/later"
w=$(mktemp -d)
for dir in "$b" "$b/branch" "$a" "$r"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
tar -xJf "$r/through1185.tar.xz" -C "$w"
s="$a/shock"
(cd "$s" && shasum -a 256 -c inputs.sha256)
tar -xJf "$s/replay.tar.xz" -C "$w"
python3 -B scripts/cloud_viscosity.py "$w/live" "$w/live/pin" "$w/replay" --include-initial >"$w/visc.csv"
python3 -B test/check_shock_heating.py "$w/live" "$w/replay/shells.csv" "$w/pairs.csv"
python3 -B test/check_nested_noh.py "$s/noh.csv" "$w/shape.csv"
for f in pairs shape visc; do cmp "$w/$f.csv" "$s/$f.csv"; done
```

To regenerate the raw solver samples in the same workspace run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" scripts/cloud_viscosity.jl "$LIT" "$w/live" "$w/live/pin/prefix.sha256" "$w/fresh" 1059 1185
for f in shells origin; do cmp "$w/fresh/$f.csv" "$w/replay/$f.csv"; done
"${jl[@]}" test/nested_noh.jl "$w/live" "$w/noh.csv"
cmp "$w/noh.csv" "$s/noh.csv"
```
