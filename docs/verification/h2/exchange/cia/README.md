# H₂ line and continuum exchange in the two clouds

Do the six continuum groups receive H₂ line cooling a second time?
In seven endpoint replays **only the gas thermal rows change** when
the 231-line field is inserted. All group energy and momentum rows,
all other residual rows and the continuum opacity and emission arrays
are identical before and after insertion. This verifies the separation
on these states, including the collision-induced continuum (CIA).
The transfer still needs testing in optically thick gas.

## Trajectories and measurements

* [Run 46](z19.csv) starts from the pressure fit at z = 19 with the
  original 100-zone grid. Its [verified interval](z19/prefix.sha256)
  contains 255 accepted steps and 256 checkpoints through 4.134 Myr.
  It reached a wall-time budget. We checked steps 0, 230 and 255.
* [Run 49](red.csv) starts independently from the red dotted
  [density reconstruction](../../../red/density/README.md), with
  200 zones. We checked steps 0, 25, 26 and 27, including the
  [startup wave](../../../red/density/matched/README.md). Its elapsed
  times are measured from the second output of ABN02.

| At the end of each interval | Run 46 | Run 49 |
|---|---:|---:|
| Central temperature (K) | 455.23 | 257.03 |
| Net line production (erg/s) | 3.96015 × 10³³ | 2.56866 × 10³³ |
| Line power returned by continuum absorption (erg/s) | 2.27641 × 10²¹ | 2.03444 × 10²² |
| Above the IR group (erg/s) | 3.37723 × 10²⁸ | 1.97402 × 10²⁹ |
| Integrated escaped H₂ energy (erg) | 2.46942 × 10⁴⁷ | 4.36134 × 10⁴⁴ |
| Integrated signed total energy imbalance (erg) | +7.279 × 10⁴² | −2.551 × 10³⁹ |

Line frequencies place 181 transitions in the IR group. This frequency
classification is for diagnostics. Titan uses the full line spectrum
for cooling. The continuum absorbs a fraction of the line excess over
its own background, returning that energy to the material. At the two
endpoints the returned fractions are 5.75 × 10⁻¹³ and 7.92 × 10⁻¹².
The escaping luminosity already includes this effect.

The [fixed-state audit](../../../../../scripts/h2_exchange.jl) copies
the group line sources from the residual workspace on each call. It
compares them with and without CIA and with and without explicit H₂
transfer. A separate positive control switches on analytic H₂ cooling
using the legacy continuum. Both sides of that control omit CIA because
the analytic model cannot use the coupled CIA configuration. None of
the controls is advanced. The analytic power column measures the
response of the IR residual to this switch.

For all seven samples, the saved populations and escaping powers were
reproduced exactly. The maximum sum of absolute shell errors between
gas loss and the radial luminosity difference, divided by the sum of
absolute shell line production, was 7.11 × 10⁻¹⁴. The analogous error
for thermal residual insertion was 2.08 × 10⁻¹⁴. These measure numerical
closure at fixed states. The time-dependent solver uses a held source
during each implicit solve. Its largest recorded endpoint discrepancy
was 1.45 × 10⁻⁷ in Run 46 and 6.42 × 10⁻⁸ in Run 49. The regression
test checks the integrated held and escaped energies independently from
the two TR-BDF2 stages of every step, including those between samples.

## Reproduction

Use Julia 1.12.6 with the verified literature inputs and a single
thread. To regenerate Run 46 use solver
`1fbb2d22d4c6475b43a7cd241910acda84b4363d` and the original
manifest with Julia flags --compiled-modules=existing -O2 -t1.
The original limits were 256 steps and 3,600 s. For replay on
different hardware stop at 255 steps with sufficient wall time.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --support-msun 72.48364088190752 --h2-tables "$TABLES" --cia --every 1 \
  --snap 1 --steps 255 --until 157788000000000 --out "$CLOUD"
```

Use the [Run 49 recipe](../../../red/density/README.md) for FIT.
For the following checks run from the analysis checkout and set SOLVER
to the Run 49 checkout at f88990ef899d7d68bc3b3cdea4d613c3a2f61d34.
Only the initialization under src/experiments changed between the two
solver revisions. The audit reads saved states without initializing gas.
The pinned histories refer to the original files. Use a fresh prefix
for a new calculation.

```sh
set -eu
out=$(mktemp -d)
here=docs/verification/h2/exchange/cia
red=docs/verification/red/density/matched/fit
python3 -B scripts/cloud_prefix.py "$CLOUD" 255 "$here/z19"
python3 -B scripts/cloud_prefix.py "$FIT" 27 "$red"
exchange() {
  julia --project="$SOLVER" --startup-file=no --compiled-modules=existing -O2 -t1 \
    scripts/h2_exchange.jl "$TABLES" "$@"
}
exchange "$FIT" "$red/prefix.sha256" 0,25,26,27 "$out/red"
exchange "$CLOUD" "$here/z19/prefix.sha256" 0,230,255 "$out/z19"
cmp "$out/red/exchange.csv" "$here/red.csv"
cmp "$out/z19/exchange.csv" "$here/z19.csv"
python3 -B -m unittest discover -s test -p 'test_cloud_exchange.py'
```

The [continued z = 19 experiment](centre/README.md) develops strong
inward convective heating. The central density response reaches order
unity by step 333. Treat this trajectory as a diagnostic.
