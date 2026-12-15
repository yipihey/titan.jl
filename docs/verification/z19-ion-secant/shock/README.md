# Where does artificial viscosity heat the cloud?

**Boundary work and resolution answer different questions.** All 460
post-initial endpoints agree with the discrete conversion of kinetic
work to heat. In the 183 endpoints from the first candidate accretion
surface through step 460, a single shell receives 42.1% to 57.6% of
the instantaneous viscous heating. Spatial convergence of the shock
and the inferred stellar radius remains open.

## From the centre to the prescribed inflow

The [endpoint replay](viscosity.csv) reads the original stress,
heating and viscosity force at fixed state. Heating in shell k is the
negative of the artificial viscosity term on the energy equation's
left side. The kinetic power at an interior face is its velocity times
its dual mass times the acceleration from artificial viscosity. The sum
of shell heating and interior kinetic power equals the power supplied
by the prescribed outer boundary, −4πr²u q, where q is the outermost
stress. This last term vanishes throughout this sample. Dividing the
absolute difference by the sum of absolute terms gives a maximum
of 2.06 × 10⁻¹⁶ or less. All 46,000 shell heating rates are nonnegative.
These are instantaneous rates in erg/s. They cannot be integrated
using just the final state in place of the solver's two stages.

A separate reconstruction evaluates spherical strain as
r̄ Δ(u/r) / Δr, with r̄ the arithmetic mean radius. This expression
is equivalent to Titan's difference of a velocity gradient and
the average of the two u/r values. It avoids subtracting two
large gradients in nearly homologous contraction. The divergence
comes from the difference of r²u divided by the difference of r³/3.
Use the configured compression switch and stress coefficients.
At interior shells the heating is −4π r̄² Δr times strain times stress.
Use the actual work area at the prescribed inflow. Across all endpoints
the maximum absolute discrepancy divided by the corresponding
profile peak is 9.46 × 10⁻¹³ or less for stress and 3.90 × 10⁻¹⁴
or less for heat.

The first replay required u(0) to be exactly zero. It stopped at
77 with −7.80 × 10⁻⁹⁵ cm/s. We retained the boundary residuals in
the [repeat](origin.csv). The largest absolute velocity is
2.55 × 10⁻²⁴ cm/s at 142. The largest absolute mass at the origin
is 3.99 × 10⁻⁷ g at 170, below 6.66 × 10⁻²² of the first shell's
mass. Across all endpoints the radius, area and mass flux at the
origin are exactly zero and the first shell has zero stress and
artificial viscous heating. Other terms can still heat that shell.

## The force peak and the heating peak

When the Mach 0.1 core grows at step 429, the peak static imbalance
is **3.05%** over the previous faces evaluated at 429 and **36.85%**
when including face 18. These quantities are independently available
from the two peak histories in the explorer, subject to Float32
rounding. The [full-precision force table](balance.csv) uses the
original operator. In this table static imbalance means the sum of
pressure (including turbulent pressure), radiation and gravity
divided by the magnitude of gravity.

At 460 the first-face static imbalance has magnitude 1.72 × 10⁻⁷.
At face 19, the last slow face, pressure gives +61.447 cm/s²,
radiation +0.000143 and gravity −51.673. The static mismatch is
18.91% of gravity. Artificial viscosity contributes −9.412 cm/s².
Including advection and the changing dual mass gives a velocity
derivative of +0.0498 cm/s². A face force depends on **differences**
of adjacent stresses. A large force at the slow edge is compatible
with just 0.284% of total viscous heat inside that edge.

The [shell profile](profile460.csv) places 98.52% of the
3.411 × 10³⁷ erg/s in shells 20–22. Shell 21 alone receives 51.52%.
The surface lies at the outer face of shell 20, and the candidate
shock at the outer face of 21. This one-cell offset follows from the
surface selection rule. The heating maximum coincides with the
candidate shock's inner shell at 136 of 183 endpoints.

To characterize concentration independently of the selected faces,
let p be each shell's share of instantaneous viscous heat over the
entire grid. The effective count 1/Σp² equals N for uniform heating
in N shells and zero elsewhere. Its median after surface detection
is 2.55 shells, range 2.19–2.80. It can include disconnected
compressions. A negative sample or an all-zero profile leaves the
shares and count undefined. This diagnostic measures the spread of
numerical dissipation. It cannot determine a physical shock thickness.

## Reproduction

Use the [Run 63 environment](../README.md) with the original solver S,
the verification checkout and a fresh OUT. The [checkpoint extension](extension.sha256)
follows the previously verified prefixes. Use a new manifest for a
fresh simulation. The independent checks include homologous flow,
compression, boundary work, missing data and invalid shell ordering.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
p=docs/verification/z19-ion-secant/shock
m="$p/../newton/secant/molecular"
d="$OUT/through460"
o="$OUT/stress460"
f="$OUT/surface460"
python3 -B scripts/cloud_prefix.py "$Y" 460 "$d" --extend
cat "$m/later/prefix.sha256" "$m/452/extension.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
"${j[@]}" scripts/cloud_viscosity.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 1 460
python3 -B test/test_cloud_viscosity.py
python3 -B scripts/cloud_viscosity.py "$Y" "$d" "$o" | cmp - "$p/viscosity.csv"
cmp "$o/origin.csv" "$p/origin.csv"
awk -F, 'NR==1 || $1==460' "$o/shells.csv" | cmp - "$p/profile460.csv"
"${j[@]}" scripts/cloud_surface.jl "$TABLES" "$Y" "$d/prefix.sha256" "$f" 270 460 30
head -155 "$f/surface.csv" | cmp - "$m/../surface/accretion/surface.csv"
python3 -B test/check_cloud_surface.py "$f" "$d/diagnostics.csv" --balance | cmp - "$p/balance.csv"
node test/explorer_surface.cjs "${PUBLIC}?run=run63" "$f/surface.csv"
```
