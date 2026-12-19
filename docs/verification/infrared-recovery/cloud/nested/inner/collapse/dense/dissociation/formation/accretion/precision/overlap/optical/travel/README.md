# Timing the optical rise in Run 104

At the outer face of shell 65, Run 104 crosses 8 L☉ **2.58 days earlier**
than a characteristic calculation with the same incident signal and
prescribed transport coefficients. Refining only the timestep barely
changes that result. Subdividing the shells moves the signal toward
the characteristic solution. This diagnostic tests the outward
spatial flux formula in the thin region. It leaves the live model
and all its checkpoints unchanged.

## Measured signal

The input is 73 consecutive endpoints, steps 1862–1934. Day zero is
step 1862. The incident comoving optical luminosity at face 46 peaks
at 11.156 L☉ on day 35.89. We compare at recorded times from step
1880 (day 18.57) through 1934 (day 48.21), after the measured
history covers a full crossing even at the farthest face. We use
L☉ = 3.828 × 10³³ erg/s and a day of 86,400 s.

| Outer face | Recorded 8 L☉ crossing (day) | Characteristic (day) | Recorded lead (days) | Largest sampled difference (L☉) |
|---|---:|---:|---:|---:|
| 58 | 32.26 | 32.60 | 0.34 | 0.374 |
| 62 | 34.32 | 35.38 | 1.07 | 1.075 |
| 65 | 37.90 | 40.48 | 2.58 | 2.064 |

We interpolate the first rising crossing between saved times. The
brackets at face 58 overlap. At face 65 they are disjoint even
without interpolation, days 37.32–37.91 and 40.06–40.58. The sampled
peak there is 10.50 L☉ at day 43.31 in Run 104 and 11.23 L☉ at
day 45.37 in the characteristic calculation. The reference uses
endpoint interpolation. Keeping every other endpoint in the input
moves the reference crossing by 0.010 days and changes the sampled
power by at most 0.096 L☉. Setting the speed to c and local sources
to zero moves that crossing by 0.072 days. These checks measure
sensitivity to those choices only.

The time integral at face 65 is 6.385 × 10⁴⁰ erg along characteristics,
compared with 6.700 × 10⁴⁰ erg using trapezoids on the saved Run 104
powers. Applying those same trapezoids to the reference differs from
its analytic integral by 0.018%. The 4.94% excess in the recorded
window includes energy arriving earlier. It does not measure energy
creation or the full pulse energy. The input was already luminous
when sampling began, so this example has no measured first photon.
See the [unit impulse](../README.md) for the separate causality test.

## Isolating the discretization

At face 65, the replay of Titan's triangular donor equations at the
accepted step durations agrees with the recorded powers to within
0.0034 L☉. Splitting each duration in 16 changes that replay by at
most 0.0054 L☉ and shifts the interpolated 8 L☉ crossing by about
ten minutes. With those finer durations, spatial refinement gives

| Pieces per shell | Crossing (day) | Maximum difference from characteristics (L☉) |
|---:|---:|---:|
| 1 | 37.891 | 2.067 |
| 4 | 39.651 | 0.789 |
| 16 | 40.252 | 0.234 |

Halving the timestep again on the last mesh changes sampled powers
there by less than 0.000085 L☉. On the original grid, assuming
constant r²E in each shell gives day 39.659 but leaves a maximum
difference of 1.135 L☉. Recovering mean travel time alone still
distorts the signal. A conservative numerical treatment should next
be tested with the material response active, including the transition
to diffusive transport and the effects on heating and momentum.

## Prescribed problem

All 1,460 group 2 faces have unit thin weight. The positive flux
factor h ranges from 0.98514 to 0.99899. Stored flux agrees with
c h E from the inner cell to 3.56 × 10⁻¹⁵ relative. We prescribe
incident power L = 4πr²F at face 46. In each receiving shell [a,b]
with volume V, use its outer h to set v = c h throughout the shell.
Interpolate L, v and the signed volume-integrated power S linearly
in time using the two-word simulation clock.

S includes net continuum emission after absorption, line exchange,
negative force work and the inward minus outward face corrections
for motion, pressure work and the background group edge. Each
instantaneous budget is checked against the solver residual evaluated
with the same state on both sides of the time difference. Summed over
the annulus the continuum contributes 0.08770–0.08772 L☉. The absolute
motion contribution stays below 0.000226 L☉. All terms are retained.
The sources and angular factors are prescribed from the coupled run.
They cannot respond to a changed field in this experiment. There is
no reconstruction of the solver's intermediate angular stages.
The [absorption check](absorption/README.md) restores the dependence
of continuum losses on the transported energy and measures the impulse.

For p = 4πr²E the reference solves

    ∂p/∂t + ∂(vp)/∂r = 4πr² S(t)/V.

At exit time t define r(u) = b − ∫ᵤᵗ v(w) dw. The entry time e solves
r(e) = a. With G the cumulative energy through a face, the solution is

    Lout(t) = v(t) Lin(e)/v(e) + v(t) ∫ₑᵗ 4πr(u)² S(u)/V du
    Gout(t) = Gin(e) + ∫₀ᵉ S(u) du + ∫ₑᵗ S(u) [b³−r(u)³]/[b³−a³] du.

The last integrand counts the volume whose emissions have arrived.
An additive constant from initial radiation cancels in differences
after a complete transit. Four-point Gaussian quadrature is exact
through degree seven, the highest degree here between knots. The
implicit comparison uses TR-BDF2 for dU/dt = Lin + S − Lout, with
Lout = 4πb²vU/V. Each radial subdivision inherits its parent's v,
with initial energy and S allocated in proportion to volume.

## Data and reproduction

[Samples](samples.csv.xz) store step, elapsed seconds, outer face k,
radius (cm), h, luminosity (erg/s), adjacent E (erg/cm³), relative
flux discrepancy and the four signed powers (erg/s). Face 46 is a
boundary with no volume contribution. [Light curves](report/light.csv.xz)
give days, powers in L☉ and cumulative reference energy in erg.
[Crossings](report/arrival.csv) are in days. Blanks indicate no rising
crossing in the comparison window. [Energies](report/energy.csv) use
trapezoids except for the analytic reference in exact_erg.

[Maximum absolute differences](report/summary.csv) are in L☉.
The replay column compares the donor with the recorded solution.
Time and half_time compare one and two substeps with 16. Refined_time
compares 16 with 32 on the most subdivided mesh. Sampling and medium
compare alternate input spacing and vacuum with the full reference.
Remaining columns compare the indicated solution with that reference.

Run from the verification checkout with Python 3.12. The reader finds
compressed tables by their logical CSV names.

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/travel
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
python3 -B test/test_optical_transport.py
python3 -B test/check_optical_transport.py "$d/samples.csv" "$w/report"
python3 -B test/verification_csv.py "$d/report" "$w/report"
```

To rebuild from Run 104, use RUN104, D, LIT and the single-thread
environment from the [parent procedure](../README.md). D points
to revision `fd831f992e68da368b9c986de41b22e928c1544f`.

```sh
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),1862,1934,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
(cd "$w/input/pin" && shasum -a 256 *.csv) | cmp - "$d/ledgers.sha256"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
    test/optical_donor.jl --budget "$LIT" "$w/input" "$w/medium" 1862 1934 46 65
python3 -B test/check_optical_transport.py "$w/samples.csv" "$w/replay" "$w/input" "$w/medium"
xz -T1 -dc "$d/samples.csv.xz" | cmp - "$w/samples.csv"
python3 -B test/verification_csv.py "$d/report" "$w/replay"
```
