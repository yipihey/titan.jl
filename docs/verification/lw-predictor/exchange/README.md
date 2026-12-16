# What does a small LW correction cost the gas?

In a local Run 66 test at the proposed chemical exposure limit,
the added field destroys **0.686 parts per million of the initial H₂**
relative to the original field. The bright test destroys **6.368%**.
These results include depletion of the added field by H₂ and the
existing finite-rate chemistry at fixed gas temperature.

For intermediate predictions, use a ceiling on the total direct
exposure, then budget the chemical and energy changes from the
skipped corrections. Keep the final coupled solve, positivity,
flux, impulse, exchange and timestep tests. A small correction can
occur during a bright pulse. The [history test](../onset/README.md)
also shows why faint endpoints alone cannot qualify a step.

## A test for the predictor

Let C convert incident energy density to unshielded destruction rate.
For each shell take D = C Δt |δE| over the full physical step. At fixed
material and with shielding at most one, D bounds the direct change in
log H₂ survival from that one radiation correction. For a band with
incident and attenuated fields use the same field convention in the
rate and in this test.

Let x₂ be the fraction of H nuclei in H₂ and n the density of H
nuclei. A change of at most D n x₂/2 in the number of forward events
per volume gives these additional tests in units of n kT.

* Gas energy including binding has weight x₂ (4.88 eV)/(2 kT).
* Total energy removed from LW has weight x₂ e_loss(T)/(2 kT).
  This includes the gas share. Never add the two weights.

Accumulate D and D times the total weight separately for each shell
over skipped corrections. Keep both within 10⁻⁶, using the existing
H₂ coupling and Newton scales respectively. This is a proposed
additional screen for the [predictor experiment](../README.md).
Use trial material at the stage and fall back to the ordinary
prediction outside the fit or whenever the illumination history is
unresolved. Repeated predictions are counted conservatively. A
restart would need to preserve accumulated budgets. The test covers
the direct H₂ term at frozen material. It cannot control the whole
nonlinear response or replace the coupled energy and momentum checks.

[Six snapshots, 600 shell samples](weights.csv) show why both tests
matter. The largest unshielded gas weight is 20.37 and the largest
total weight is 239.69. With a **known** external column the
corresponding maxima after mean shielding are 0.00381 and 0.0474.
An internal source may see a different column. Use unshielded
weights for an unknown path in the incident-field test.

[All 41 recorded decisions](screen.csv) include 37 shortened predictions
and four bright vetoes. A worst case over the validated temperature
range takes 10 K and x₂ = 1. The integral J(0) grows with √T, so both
weights are largest there. Applying these weights to the running sum
of shell maxima gives a gas ceiling of 3.53 × 10⁻¹⁰ on D and a total
ceiling of 2.23 × 10⁻¹¹. All 37 pass the gas test. The recorded warm
sequence first exceeds the total screen at step 201 solve 38. This
is a check of the original sequence. Any changed decision requires
a fresh integration to measure work or accuracy.

Using each [accepted endpoint](endpoints.csv) as a proxy for the gas
at all its predictions, the largest cumulative total is 1.34 × 10⁻⁸
in warm shell 36 and 3.20 × 10⁻¹⁰ in mixed shell 1. These sums use the
actual corrections in each shell and no shielding reduction. The
archive lacks the intermediate gas profiles for this check. Endpoint
weights cannot certify the trial weights. No change has been made
to the production solver or to the original predictor.

## Local energy and chemistry test

Use [Run 66 shell 99](../../primordial-cell/initial.csv) at step 170,
T = 1034.10 K, Δt = 6.10354 × 10⁸ s. The [two fields](slab.csv)
add 2.876 × 10⁻¹⁹ and 2.749 × 10⁻¹⁴ erg cm⁻³ upstream of the
fixed overlying column. In the first case C Δt times the full
incident field including background equals 10⁻⁶. In the second case
use the amplitude of the previous synthetic pulse.

| Added field | H₂ loss, held | H₂ loss, depleting | Local excess energy used, depleting | Gas share / (n kT), depleting |
|---|---:|---:|---:|---:|
| At limit | 0.68669 ppm | 0.68592 ppm | 0.2231% | 2.55 × 10⁻⁹ |
| Bright | 6.37443% | 6.36763% | 0.2167% | 2.36 × 10⁻⁴ |

These are [256-substep results](table.csv). Loss is the difference
in final H₂ relative to the weak control divided by initial H₂. The
held control continuously replaces the energy spent. The bright
depleting loss at 128 substeps is 6.36690%. The last three bright
losses give order 0.9994 in both cases. The weak held differences
reach roundoff in the comparison of two nearly identical abundances.

The [experiment](../../../../test/lw_exchange.jl) uses the
[archived v1 integral and gas share](../../../../archive/julia/MGOpac.jl)
and the [integral mean](../columns/README.md) of shielding f
through the current shell. For fixed overlying column N and local
column dN = n(H₂) L evaluated inside Newton, define

    J(N) = integral of f from N to infinity
    a = J(N)/J(0)
    f_mean = [J(N) − J(N+dN)]/dN
    C = c [1.38 × 10⁹/(4π)] / Δν
    e_loss = c / [C J(0)]

Z denotes the incident-equivalent excess. Its energy density locally
is a Z. Chemistry sees the background plus Z with f_mean applied
once. Multiplying Z by a again in the chemical rate would count
attenuation twice. For substep h, eliminate the new excess implicitly

    Z_new = Z_old / [1 + h C f_mean n(H₂) e_loss / a].

The direct event count comes from differencing the actual net LW
rates at identical end composition, cancelling thermal emission.
The difference in integrated incident and exit fluxes per unit
volume gives an independent energy check

    h c a Z_new [1 − J(N+dN)/J(N)] / L = e_loss × events per volume.

The v1 flat-spectrum coefficient 1.1 × 10⁸ and the current coefficient
differ slightly. Matching the current chemistry increases e_loss by
0.167% to 59.46 eV per dissociation, including absorption that
produces fluorescence. The v1 split assigns 4.48 eV to binding
and 0.40 eV to kinetic energy once. The [v1 transfer](../../../../archive/julia/MGRad.jl)
sends the rest to a lower radiation group. Here it is recorded
separately. There is no spectral photon count in this calculation.

Only the **added H₂ channel** has this energy balance. HD chemistry
sees the same changing field and contributes 6.57 × 10⁻⁵ as many
direct events, without a corresponding energy model here. Background
radiation and temperature remain prescribed. Gas shares are recorded,
not fed back into the temperature. There is no transport of the
fluorescent light. The local reservoir uses a uniform slab loss rate.
Light travels only 0.388 shell widths in the interval, so this cannot
represent a time-resolved crossing. The [production exchange gap](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/through254/README.md#does-the-chemistry-have-a-matching-photon-term)
remains open.

## Verification and reproduction

Two separate Julia processes reproduced the [raw records](results.csv.gz)
byte for byte. The [independent audit](../../../../test/check_lw_exchange.py)
checks all 2,044 substeps against 60-digit slab tails, the kinetic
inventory and gross flux checks. The prescribed bright pulse reproduces
all saved species exactly. The largest integrated discrepancy is
2.03 × 10⁻¹⁵ or smaller relative to initial excess energy. Allow one
machine epsilon per rounded update plus four for the initial and
final products. The audit rejects injected errors in attenuation,
fluorescence and binding. The [screen](../../../../test/check_lw_energy_screen.py)
uses archived predictor corrections, full physical step durations
and saved shell profiles.

Use the [single-thread Julia setup](../../primordial-cell/gates/README.md)
at IV `a101e4bc` from the verification checkout with a fresh OUT.
Use Python with assertions enabled and h5dump on the executable path.

```bash
set -eu -o pipefail
export PYTHONPATH=test:scripts
d=docs/verification/lw-predictor/exchange
"${ij[@]}" test/lw_exchange.jl "$OUT/run"
cmp "$OUT/run/slab.csv" "$d/slab.csv"
gzip -dc "$d/results.csv.gz" | cmp - "$OUT/run/results.csv"
python3 -B test/check_lw_exchange.py "$OUT/run" "$OUT/table.csv"
cmp "$OUT/table.csv" "$d/table.csv"
python3 -B test/check_lw_energy_screen.py "$OUT/screen"
for name in screen weights endpoints
do
    cmp "$OUT/screen/$name.csv" "$d/$name.csv"
done
```
