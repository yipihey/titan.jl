# Hydrogen conservation at the Run 104 retry

**Shell 32 first spends more hydrogen than is present at step 2333.**
The incoming molecular fraction at its outer face exceeds one.
The control run from this step onward is unsuitable as a physical
continuation. Earlier saved states already have unphysical reconstructed
fluxes. A late restart can diagnose the failure. A corrected full
trajectory needs to start at the initial conditions.

## Where the nonlinear work went

We repeated step 2333 from 2332 in a fresh process using the
[optimized transfer kernel](../bins/README.md). The full accepted
state, clock, rejection counters, timestep, Newton iterations on the
accepted attempt and total GMRES count reproduced the original step.
The replay measured [every solve](attempts.csv), including abandoned
stages. Every linear solve met its requested tolerance. All three
failed Newton calls reached the 25-iteration limit.

| Stage | Duration (s) | Newton | GMRES | Line trials | Largest row before final update |
|---|---:|---:|---:|---:|---|
| Trapezoidal | 161388.13 | 25 | 150 | 278 | Turbulent velocity at face 32 |
| Trapezoidal | 80694.07 | 25 | 157 | 255 | H₂ in shell 32 |
| Trapezoidal | 40347.03 | 25 | 138 | 174 | H₂ in shell 32 |
| Backward Euler | 68876.69 | 16 | 40 | 24 | H⁺ in shell 32 |
| Same stage after H₂ refresh | 68876.69 | 1 | 6 | 1 | H⁺ in shell 32 |

Face 32 is the common boundary of shells 31 and 32, using Julia's
one-based indexing. Line trials count the Newton and active-set
searches, with Cauchy trials recorded separately. The first two
failures caused timestep cuts. After the third failed attempt the
solver used backward Euler on the same proposed full interval.
The controller thus recorded two Newton rejections. The 445 iterations
on failed stages account for 90.6% of the 491 total GMRES iterations.
Tightening the linear solve alone has no support from this evidence.

## Inventory and transport

For each saved shell reconstruct the neutral hydrogen fraction before
the chemistry routine replaces a negative value by zero.

    free = 1 − x(H⁺) − x(H₂) − (D/H) x(HD)

Here x(H₂) counts nuclei and x(HD) is the fraction of deuterium nuclei
bound in HD. Use the solver's isotope-dependent D/H, about 2.527 × 10⁻⁵
at the shock. Separate normalization of H⁺ with H₂ and D⁺ with HD does
not enforce this shared budget. [The minimum](onset.csv) was positive
through 2332, then fell to −3.7564 × 10⁻⁶ at 2333 and −2.5270 × 10⁻⁵
at 2336. One shell was affected at each of the four steps. The
saturated H₂ fraction at 2336 also suppresses the solver's H₂ row
weight. The inventory test uses the unweighted fractions.

The [backward Euler ledger](transport.csv) reconstructs the native
mass, face, mixing, chemical and residual terms at both boundaries of
shell 32. Subtract transport of the initial uniform fraction, keep the
mass equation defect and divide by final shell mass. In parts per
million of the hydrogen inventory, the first step gives

| Contribution | ppm |
|---|---:|
| Advection | +15.72814 |
| Mixing | −2.25360 |
| Chemistry | −9.07094 |
| Unclosed H₂ residual | +0.11015 |
| Net increase in H₂ | +4.51375 |

Only 0.75735 ppm of free hydrogen remained at the start. With inflow
at both faces, the outgoing fraction equals the shell value 0.99997849
and the incoming fraction is 1.00008070. The upstream donor contains
0.99802229. Even removing the residual from this fixed budget leaves
the excess. By 2336 the residual contributes −6.03548 ppm. A zero
reported fallback error estimate is not an accuracy measurement.

## Earlier face violations

The [face audit](faces.csv) re-evaluates the saved instantaneous
Eulerian states in the continuous lineage through 2332. The original
reconstruction first gives negative HD at step 816 and negative H₂ at
996. The most negative values reach −0.002767 and −0.002711 respectively.
In total 622 saved states have at least one negative value among H₂,
HD and the two neutral complements. At 2331 and 2332, both complements
are negative at face 33. The independent fine run through 818 has none.
A comparison of step numbers does not establish time convergence.

The harmonic mean of two slopes can approach twice the downstream
slope. On this grid the inward donor centre is more than half a
centre spacing from the face. Multiplying that slope by the distance
to the face can therefore extrapolate beyond the next cell mean.
Titan's graded reconstruction uses the ratio of the two face
distances in its harmonic average. For monotone data the resulting
face value is a convex combination. A local extremum returns the
donor value. This recovers the usual harmonic interpolation for
equal spacing and is exact for linear data on interior stencils.

Applying that existing interpolation to each chemical fraction removes
all four kinds of negative values on the tested profiles through
2332. The complement check uses the donor D/H. Individual scalar
bounds alone cannot guarantee joint conservation. These are endpoint
tests, with no claim that the trapezoidal intermediate states or an
evolved solution follow the same history.

The [chemistry replay](graded/README.md) tests the same four clocks
and their subdivisions. The [material scan](material/README.md)
extends the reconstruction check to density, EOS energy and isotopes.

## Reproduction

The compact archive retains SHA-256 for every scanned checkpoint, the
minimum and excess count per state, all affected face records, the
solver ledger for the four-step window, the unrounded BE terms and
the iteration traces. Powers of ten are in cgs. In the inventory
tables excess_g is the integrated excess weighted by the shell mass
and the primordial hydrogen mass fraction. Negative counts test the
sign directly. The separate below_eps column counts deficits larger
than the spacing at one in binary64. The four violations exceed that
spacing by many orders of magnitude.

From the verification checkout with Python 3.12, run

```sh
set -eu
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/retry
w=$(mktemp -d)
export PYTHONPATH=test:scripts
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B -m unittest test_accretion_retry
python3 -B test/check_accretion_retry.py "$d/raw" "$w/check"
for f in attempts onset transport faces; do cmp "$w/check/$f.csv" "$d/$f.csv"; done
```

To rebuild the data, set RUN100 through RUN104 to the original
managed directories and LIT to the pinned H₂ tables. D is the
original Run 104 checkout at fd831f992e68da368b9c986de41b22e928c1544f,
B the optimized checkout at 90b34bd95d21c8233e516d23824f4ca0f993616b.
Use Julia 1.12.6 with matching manifests, h5dump and a fresh process
for each calculation. Keep the earlier d and w.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B - "$RUN104" "$w/input" <<'PY'
from pathlib import Path
from cloud_slice import _copy_interval
import sys
_copy_interval(Path(sys.argv[1]),2332,2336,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/raw/input/pin/prefix.sha256"
set -- "$RUN100" 0 1454 "$RUN102" 1455 1772 "$RUN103" 1773 1862 "$RUN104" 1863 2336
for name in inventory faces; do
  case "$name" in
    inventory) primary=cloud; fine=fine ;;
    faces) primary=faces; fine=fine_faces ;;
  esac
  julia --project="$B" --compiled-modules=existing --startup-file=no -t1 -O0 \
    "test/hydrogen_$name.jl" "$@" >"$w/$primary.csv"
  julia --project="$B" --compiled-modules=existing --startup-file=no -t1 -O0 \
    "test/hydrogen_$name.jl" "$RUN101" 0 818 >"$w/$fine.csv"
done
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/be_hydrogen_inventory.jl "$LIT" "$w/input" "$w/be.csv" 32
julia --project="$B" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/trace_accretion_retry.jl "$LIT" "$w/input" "$w/result" 2332 2333
python3 -B test/check_accretion_retry.py "$w" "$w/rebuilt"
for f in attempts onset transport faces; do cmp "$w/rebuilt/$f.csv" "$d/$f.csv"; done
```
