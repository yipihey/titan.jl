# Resolving a pulse in the optical band

Run 110 uses six groups. This offline experiment changes only the weight
of group 2 (0.7551–11.2 eV) in the timestep curvature test. The equations,
Newton and line convergence criteria, and other controller variables stay
unchanged. A twofold or fourfold tolerance multiplier should increase a
step controlled by a smooth quadratic signal by √2 or 2, respectively.

Starting at step 3629, each path advances 932647.4269846553 s. The reference
uses the archived accepted path through 3686 and a fresh step ending at
136594496840000 s with zero low part. Both trials run freely to this same
clock. The final step of each path reproduced exactly after a checkpoint
reload. The test uses f441d875, the solver that produced Run 110.

| Optical multiplier | Steps | H₂ transfers | Newton | GMRES | Largest sampled optical difference / peak |
|---|---:|---:|---:|---:|---:|
| 1 (reference) | 58 | 233 | 579 | 3727 | — |
| 2 (intermediate) | 41 | 165 | 442 | 2953 | 0.223% |
| 4 (trial) | 32 | 129 | 349 | 2414 | 0.303% |

The fourfold trial saves 45% of the transfers. Summed solver wall times
were about 4526, 3679 and 3042 seconds, respectively. These include
different compilation costs and the reference uses historical timings.
Compare [work counts](work.csv) first. No endpoint errors were used to
select timesteps.

[Light curves](curves.csv) use the outward face luminosity in solar units
at shells 125, 162, 166 and 169. Temperatures are in K and molecular
fractions are dimensionless. [Differences](errors.csv) use linear
interpolation on the union of saved times. The peak is the maximum
sampled value, and integral_fraction is the signed trapezoidal difference
divided by the reference integral. The largest absolute optical integral
difference is 4.72e-5 of the reference. Sampling and numerical error both
contribute. The peak times are quantized by the accepted steps.

At the common endpoint, the largest absolute temperature discrepancy
fell from 0.072 K to 0.057 K when reducing the multiplier from four to
two. The largest chemistry difference increased from 4.55e-6 to 5.21e-6.
Some luminosity integrals also changed nonmonotonically. The reference is
itself a numerical solution. This interval supports testing less expensive
optical stepping, but does not establish a general error bound. The
experimental patch affects the whole group including opaque cells.
It is excluded from production.

## Reproduction

Run from the integrated checkout using Julia 1.12.6. B is the Run 110
directory, LIT the verified H₂ tables and OUT an empty absolute directory.
QT is a clean f441d875 checkout with its original Julia manifest.
Create two independent checkouts of that revision, HALF and QUARTER,
with the same manifest. Use absolute paths for these checkouts.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
git -C "$QUARTER" apply "$PWD/$d/optical.patch"
sed 's/0.25 : 1.0/0.5 : 1.0/;s/Fourfold relaxation/Twofold relaxation/;s/a nominal doubling of dt/a nominal sqrt(2) increase in dt/' "$d/optical.patch" | git -C "$HALF" apply -
pulse_replay() {
  julia --project="$1" --startup-file=no --compiled-modules=existing \
    "$d/replay.jl" "$LIT" "$B" "$OUT/$2" "$3"
}
pulse_replay "$QT" reference reference
pulse_replay "$QUARTER" trial trial
pulse_replay "$HALF" intermediate trial
PYTHONPATH=scripts python3 -B "$d/compare.py" "$B" "$OUT" "$OUT"
python3 -B scripts/compare_cloud_states.py "$OUT/reference/step-3687.h5" "$OUT/trial/step-3661.h5" > "$OUT/endpoint.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/reference/step-3687.h5" "$OUT/intermediate/step-3670.h5" > "$OUT/intermediate-endpoint.csv"
```
