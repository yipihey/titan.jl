# How the shock redistributes heat during step 1948

See the [energy balance and isotope transport test](ledger/README.md)
for the rising imbalance at short timesteps and the
[Lyman–Werner test](lw/README.md) for the separate group residual.

Four independent Run 104 replays start at step 1947 and span the same
245594.90333677173 s with the same 101 shells. The single-step control
reproduces the original state, controller and solver counts. We held
the maximum interval to the prescribed subdivision, with normal
acceptance tests and no retries. Only the control belongs to the
original trajectory. The finer endpoint step numbers are local to
their respective replays.

| Substeps | Mean convective L at face 27 (L☉) | Final L (L☉) | Max controller | GMRES iterations | Peak local radiation error |
|---:|---:|---:|---:|---:|---:|
| 1 | 283.49155 | 296.33542 | 0.67182 | 92 | 2.48e−5 |
| 2 | 283.47825 | 296.32389 | 0.17178 | 160 | 9.58e−4 |
| 4 | 283.47524 | 296.32106 | 0.04318 | 216 | 1.43e−5 |
| 8 | 283.47452 | 296.32037 | 0.01081 | 398 | 4.26e−4 |

The successive changes in mean luminosity fall by factors 4.4 and 4.2.
The largest endpoint differences between 1 and 8 across the grid are
0.0581 K, 7.71e−6 in relative density, 30.94 cm/s and 1.33e−5 in
absolute molecular fraction (rounded up). This one interval tests time
resolution only. The nearby [photosphere switch](../README.md) and
broad shock still complicate physical interpretation.

## Which terms matter

All means below use the accepted TR and BDF2 stage weights over the
original interval. Positive energy terms heat the gas. Face k is the
outer face of shell k. Powers use 3.828e33 erg/s per L☉.

* Convection brings 962.81 L☉ into shell 27, carries 283.49 L☉ on
  to shell 28, then carries 0.104 L☉ across face 28. The inward
  accretion power scale −Ṁ Gm/r at face 27 is 11975 L☉.
* Shell 27 gains 679.31 L☉ from this flux difference and 12.02 L☉
  from turbulent exchange. Artificial viscosity adds 4638.58 L☉.
  Advection alone removes 5629.64 L☉. After all terms, the change
  in specific internal energy times the final shell mass divided by
  the duration is +297.07 L☉. Direct H₂ line cooling here is only
  5.12e−6 L☉. Shell 28 receives 0.0356 L☉ of net H₂ line heating.
* At face 27 buoyancy (+0.469635 cm/s²), drag (−0.121180),
  advection (−0.348844) and cooling (−3.33e−7) almost cancel in
  the turbulent speed equation. Diffusion adds +0.017465 and the
  mean rate of change is +0.017074 cm/s². Rapid growth in the flux
  cannot be attributed to local buoyancy alone.
* In the separate momentum equation gravity contributes −6.751 cm/s²,
  pressure +4.334, viscosity +5.033, momentum advection −2.637 and
  radiation +0.00051. The large viscous terms motivate a spatial
  refinement test before drawing conclusions about the closure.

[Faces](faces.csv) gives speeds in cm/s at the endpoint, powers in L☉
and stage-averaged accelerations in cm/s². The net column subtracts
the conservative momentum derivative divided by the face mass.
[Energy](energy.csv) gives integrated terms in erg. The gravity term
is the compatible work correction. Radiation includes the effect of
radiation storage. Exchange and radiation defect are alternative
diagnostics and must not be added again. The arithmetic check retains
the combined residual and the initial specific energy times the
continuity correction.

## Stiff chemistry and radiation

Ionized hydrogen in shell 27 controls the original proposal. Its
fraction rises by 0.009328. The molecular fraction falls by 1.025e−6,
while advection supplies 0.180769, mixing supplies 0.006626 and
chemistry consumes 0.187399. The integrated residual of +2.696e−6
exceeds the net molecular change. [Species](species.csv) subtracts
the initial fraction times mass transport and divides by final shell
mass, retaining the continuity correction. Channels 1 and 2 count
hydrogen nuclei in H⁺ and H₂ respectively.

For [the response test](response.csv), hold all other variables fixed
and linearize the four H⁺ and H₂ equations in shells 27 and 28 in
relative abundance. Centered differences at 2⁻¹⁶, 2⁻¹⁷ and 2⁻¹⁸
bracket the cube root of Float64 precision. Over 30 stages the largest
predicted relative shift was 3.62e−14, with a spread below 8e−23
across spacings. The condition number reached 6.82e7 (rounded up).
A nonlinear evaluation on a scratch state sometimes increased a row
residual. These local estimates cannot certify the accuracy of
individual rates or bound the fully coupled error.

The last column of [totals](totals.csv) takes the largest shell sum
of absolute stage residuals integrated over one substep across all
six groups, divided by the final radiation energy in that shell.
The dominant group at the peak is always Lyman–Werner (3), in shell
20 or 21. In the parent run through step 1948, all 15 of the 89
proposal checks limited by radiation energy were limited by group 2.
This residual metric and the step controller measure different things.

[The Lyman–Werner test](lw.csv) independently selects the largest
absolute group 3 power divided by group 3 energy at each stage.
It records E and its low word in erg/cm³, volume in cm³, slopes in
cm³/s and equation residuals in erg/s. The adjacent Float64 values
with zero low words bracket zero in all 30 cases. A scratch correction
of −R/(V/h + θmcκ) is at most 2.65e−18 relative to E. In 27 cases
the leading word stays fixed and the residual falls below 7.30e−7
of its previous magnitude. In three the leading word changes by one
unit, the residual reverses sign and grows by 0.65–0.74%. These
include the peak substeps for 2 and 8 subdivisions. Storage and
continuum respond to the low word. Atomic line rates in this build
use that extra precision only for groups 1 and 2. These frozen-state
probes identify a precision issue to test in the coupled system.
They give no basis for suppressing the band or loosening tolerances.
The [coupled replay and independent product check](lw/README.md)
test the extra precision in group 3 at unchanged solver tolerances.

## Reproduction

Use [the Run 104 project and molecular data](../../optical/README.md)
with Julia 1.12.6, Python 3.12 and HDF5 tools. Run from the verification
checkout. The hooks observe source methods with checked hashes in
separate processes. A separate uninstrumented control also agreed by
h5diff at both stages and byte for byte in powers, line, radiation
and conservation tables. Exclude Run 101 steps overlapping CPU
sharing pauses from timing comparisons.

```sh
set -eu
export PYTHONPATH=test:scripts
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/photosphere/transport
(cd "$d" && shasum -a 256 -c checksums.sha256)
w=$(mktemp -d)
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),1947,1948,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
(cd "$w/input/pin" && shasum -a 256 *.csv) | cmp - "$d/ledgers.sha256"
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
    test/shock_transport_window.jl "$LIT" "$w/input" "$w/held" 1947 1 2 4 8
h5diff -q "$w/input/ck/ck_000001948.h5" "$w/held/bins-1/step-1948.h5"
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
    test/shock_transport.jl "$LIT" "$w/input" "$w/held" "$w/stages" 1947 1 2 4 8
python3 -B test/check_shock_transport.py "$w/input" "$w/held" "$w/stages" "$w/report" 1947 1 2 4 8
for f in "$d"/*.csv; do cmp "$f" "$w/report/$(basename "$f")"; done
```

The local archive `shock-1948.tar.xz` contains input, held, stages,
report and held.log. Its SHA-256 is
`d56a680baf90715c99022ca7ff2634aa5749213ab3b6e67eb24290a5514f4373`.
Extract into an empty directory and use that directory as w to run
the Python check with a fresh report path. The regenerated tables
matched byte for byte after extraction. The repository retains the
59,018 bytes of summary data and input hashes for independent rebuilds.
