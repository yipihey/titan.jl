# Optical pulse timing on the Run 104 mesh

The [controller comparison](curvature/README.md) extends the measured
history through step 2035 and checks how the transport error affects
the choice of timestep.
The [shock crossings](phase/README.md) trace the optical maxima back
to individual shell luminosity differences through step 2284.

The optical group controlled all ten accepted steps from 1903 to 1912,
including the rejected proposal at 1910. The controlling cells were
shells 57–60. This prompted a separate test of the **spatial** transfer
formula in that region. It revealed an early pulse even with exact
integration in time. No timestep tolerance or production physics changed.

## Measurements and scope

[Controller history](controller.csv) · [Endpoint samples](faces.csv) ·
[Grid refinement](transit.csv) · [Pinned input hashes](inputs.sha256)

At eleven saved states from 1902 through 1912 we recomputed the
angular factors at the outer faces of shells 46–65. This range extends
on both sides of the limiting shells. All 220 face weights were exactly
one for the thin constraint. Optical flux factors h were 0.98689–0.99898.
The saved comoving fluxes agreed with c h times the adjacent inner
shell's energy density to within 3.56 × 10⁻¹⁵ relative. The flux factors
are endpoint measurements. They do not describe every intermediate
stage of an accepted or discarded attempt.

We launched a mathematical unit impulse at the outer edge of shell 46
and collected it at the outer edge of shell 65. The minimum flight time
between those spheres is 810,558 s (9.38 days). Freeze h at each
snapshot and retain only outward transport. This removes material
sources, motion, scattering feedback, absorption and time discretization.
The test isolates the part of the optical group flux that uses the
upwind cell energy. The IR group has a [different treatment](../refinement/interface/README.md).

| Quantity | Original donor | Constant r²E inside each shell |
|---|---:|---:|
| Mean delay across 19 shells (days) | 7.42–7.43 | 9.40–9.41 |
| Energy fraction received before the radial light travel time | 79.40–79.47% | 55.85–55.95% |

The second column of results uses a diagnostic reconstruction. It
recovers the mean in the radial limit but still spreads the pulse
over time. Neither method is adequate evidence of causal arrival.
These fractions refer to the isolated impulse. They cannot measure
precursor energy in the coupled Run 104 solution.

## Derivation and independent checks

With stored energy U, volume V and outer area A, the thin donor
transmits power A c h U/V. Conservation gives a linear equation
dU/dt = incoming power − U/τ with τ = V/(A c h). For inner and outer
radii a and b, this equals

    τ = (b − a)/(c h) × [1 + a/b + (a/b)²]/3.

The bracketed geometric factor divided by three is less than one.
In shell 58 at step 1912 the mean residence time is 24,120 s, compared
with a radial light time of 30,470 s. If r²E is constant in the cell,
the same volume integral instead gives τ = (b − a)/(c h).

For successive cells, the transfer function is the product of
1/(1 + sτ). The impulse delay has mean Στ and variance Στ².
To isolate mesh dependence we split each cell into equal radial
pieces, keeping its measured h fixed. At step 1912, the original
mean in seconds rose from 641,100 to 717,555, 762,227, 786,416 and
799,007 for 1, 2, 4, 8 and 16 pieces per cell. The limiting mean for
these factors is 811,943 s. This calculation involves no hydro solve.

For the original spacing we also computed the exit probability by the
light travel time. We allowed one transition per Poisson event at the
fastest departure rate, with a stay probability in slower cells.
An independent inversion of the product by partial fractions using
60 decimal digits agreed to 3.56 × 10⁻¹⁵ or better on all 22 cases.
Blank probability entries on subdivided grids indicate that only
the delay moments were evaluated.

The [time-dependent comparison](travel/README.md) follows a measured
rise and fall through this region and checks the integrated luminosity.
Its incident signal is already positive, so the impulse above remains
the test for energy before first arrival.

## Reproduction

The archived comparison runs without a live solver.

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical
(cd "$d" && shasum -a 256 -c checksums.sha256)
python3 -B test/test_optical_donor.py --archive "$d"
```

To recover the coefficients, use the original Run 104 in `RUN104`,
its project `D` at `fd831f992e68da368b9c986de41b22e928c1544f`
and its molecular data directory in `LIT`. Use Julia 1.12 and HDF5
command-line tools in the verification checkout.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
w=$(mktemp -d)
python3 -B - "$RUN104" "$w/input" <<'PY'
import sys
from pathlib import Path
from cloud_slice import _copy_interval
_copy_interval(Path(sys.argv[1]),1902,1912,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
    test/optical_donor.jl "$LIT" "$w/input" "$w/medium" 1902 1912 46 65
python3 -B test/check_optical_donor.py "$w/input" "$w/medium/faces.csv" "$w/out"
cmp "$w/medium/faces.csv" "$d/faces.csv"
cmp "$w/out/controller.csv" "$d/controller.csv"
cmp "$w/out/transit.csv" "$d/transit.csv"
```
