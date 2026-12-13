# Hydrogen after the convective temperature split

The [convection investigation](../cloud-convection.md) identifies
a parcel heat flux that grows before the large atomic radiation loss.
The [energy budget][end] accounts for this loss through hydrogen
recombination. Two questions remain. Does the quadrature resolve
capture near each ionization edge? What fraction of the radiation
energy is actually at the frequencies that stimulate capture?

This revision corrects the first issue. The second remains an
uncertainty of the six-group calculation. These are evaluations at
fixed states. No run was restarted or modified for these tests.

## Threshold integration

The old first 0.02 eV panel puts its lowest Gauss node 0.001389 eV
above threshold, equivalent to 16.1 K. The spontaneous capture
integrand contains exp(−ΔE/kT). At 3.55 K the original integration
misses 87.8% of capture into the resolved H levels (n ≤ 16) and
gives the wrong sign for the temperature slope. The tail above n = 16
uses a different integral.

[Panel comparisons](panels.csv) use the same cross sections, at 54
temperatures including both sides of the cold excursion. The new
panels begin at 0.0001 eV (about kT at 1 K) and triple the distance
from each integration edge up to the existing band limit. There is no
temperature switch. All species sharing this routine see the change.
Relative to growth by 1.25, over sampled T ≥ 2 K up to 10⁶ K, the
maximum errors in the resolved H number and photon-energy integrals
are below 0.005%, and the derivative dα/d ln T differs by less than
0.015%. Growth by four costs fewer evaluations but gives a slope
error above 0.1%. Halving the growth factor from three to 1.5 would
increase setup and direct evaluation costs. The regression checks use
a separate grid with a smaller first panel and also differentiate the
actual ground-state rate through the 30 K table boundary.

For the full dilute H atom at 3 K with no incident radiation, the
[old](titan-cloud-integration.csv) and [corrected](titan-cold-atom.csv)
rates are 3.4103e−11 and 6.7706e−11 cm³ s⁻¹. The differences from
[Verner & Ferland (1996)](https://www.pa.uky.edu/~verner/rec.html)
using [H I in Table 1](https://www.pa.uky.edu/~verner/dima/rec/table1.dat)
are −50.30% and −1.33%. This benchmark applies to spontaneous Case A
capture starting at 3 K. It provides no check at 2.43 K or for
stimulated rates.

Median time per H solve in µs on this laptop (Julia 1.12.6, one
thread, O2, seven batches of 2000 nearby temperatures after warmup).

| T (K) | [Old](titan-cloud-integration.log) | [New](titan-cold-atom.log) |
|---:|---:|---:|
| 3 | 22.12 | 34.54 |
| 54.5 | 12.40 | 13.35 |
| 200 | 12.97 | 13.09 |
| 10000 | 14.39 | 15.07 |

The H atom grew from 14,471,075 to 14,919,875 bytes. Allocations
remained 864 bytes per call. Below 30 K the solver evaluates the
panels directly. The table size above 30 K is unchanged. These are
local timings under concurrent load, with no full-run speed estimate.

## What the helium regression exposed

The first integration change on its own failed the existing 100 K
neutral helium test. The excess over the He I a fit was 3.805%.
Reducing electron density from 100 to 10⁻⁸ cm⁻³ changed this by
less than 3e−9 percentage points. The more accurate integration
exposed a discrepancy previously hidden by underintegration.

Above the last resolved fine-structure terms (n = 5), Titan treats
He I as a hydrogenic series with unit core charge. Explicit shells
6–8 used a pure inverse-cube frequency dependence. The grouped tail
starting at 9 included Titan's Seaton Gaunt factor. We now apply
the same Kramers cross section with that factor throughout the
hydrogenic extension. The CHIANTI terms retain their original data
and approximations. No test tolerance changed.

The [shell sweep](helium.csv) varies the last explicit n from 5 to
40. At 100 K in the dilute limit the spread (max/min − 1) falls
from 0.779% to 0.455%. The runtime atom now differs from the fit by
+3.249%. At 10⁶ K the spread instead rises from 0.099% to 0.242%.
This change enforces consistency across the shell boundary. It
does not establish accuracy at all temperatures. The [authors'
description](https://www.pa.uky.edu/~verner/dima/rec/table.txt)
specifies 2.5% RMS for He I a over 3 K < T < 10⁶ K. Treat the
endpoints as diagnostics. The reference is radiative only.

The sweep also exposed nonfinite rates at 3 K for the n = 5 and 6
truncations. The old inverse term formed exp[(E_lo − hν + χₙ)/kT]
before applying exp(−χ_top/kT). The first can overflow even when
the physical product is tiny. Subtract the largest tail binding
χ_ref from the first exponent's energy and add it to the second.
Since hν ≥ E_lo and χₙ ≤ χ_ref ≤ χ_top these exponentials are now
bounded by one. The direct and interpolated paths use this same
factorization for both number and energy. The tests compare values
and temperature derivatives with the original product evaluated at
extended precision for He I and He II. All 252 shell sweep results
are finite. The largest fractional change in the three H spectral
tables from this rearrangement is below 2e−15.

## The unresolved infrared spectrum

In the [original Run 41 samples](atomic.csv) the full-field solve
must reproduce net H ionization, the recombination coefficient and
all six signed grouped H line powers exactly. Removing incident
radiation at step 41 changes α from 2.351e−7 to 3.263e−11 cm³ s⁻¹.
Restoring just group 1 (0–0.7551 eV) recovers the large rate.

Titan uses a Planck shape at the gas temperature with amplitude
E₁ / [a T⁴ b₁(T)], where b₁ is the Planck energy fraction in the band.
At step 41 the amplitude is about 55,275. This assigns much of the
energy to very low frequencies. For a comparison, define a bath
shape at Tr = (E₁/a)^(1/4) and normalize it to the same finite-band
energy. Here Tr is 54.50 K. Neither temperature can be inferred to be
the true spectral temperature from one band integral alone.

* [Direct Milne integral](tail.csv) sums n = 17…500 with Titan's
  cross-section approximation, independently using Simpson integration
  in log photon energy. The upper limit is the smaller of the group
  edge and 48 kT above threshold. The latter leaves a Boltzmann factor
  below 2e−21. Compare 128 and 256 panels, all shells (bins = 0)
  and ten representative bins. At step 41 the induced feed before
  reionization changes from 2.352e−7 to 1.210e−10 cm³ s⁻¹, a factor
  of 1944. At step 128 this factor is 5241. About 77% and 83% of
  the gas-shape contributions come from n > 250. The upper cutoff,
  cascade and inverse processes need independent validation.
* [Multilevel H solve](bands.csv) uses the corrected panels and
  preserves the five higher groups. Split the first group at the
  n = 500 threshold and refine logarithmically to 0.7551 eV.
  Distribute E₁ using either spectrum, keeping Titan's own shape
  inside each sub-band. With 129 bands in place of one, retaining
  the gas shape changes α by less than 0.015% for these three cold
  states. For the bath, going from 65 to 129 changes α by at most
  0.665% and line power by at most 0.70%. This is a local spectral
  resolution check. It does not evolve a multiband radiation field.

| Run 41 shell 83 | T (K) | α gas | α bath | H power gas | H power bath |
|---:|---:|---:|---:|---:|---:|
| 33 | 17.63 | 4.648e−10 | 4.291e−11 | −0.03996 | −0.003314 |
| 41 | 3.55 | 2.351e−7 | 1.830e−10 | −2.469 | −0.001810 |
| 128 | 2.43 | 9.420e−7 | 2.569e−10 | −2.025 | −0.000525 |

Both columns use 129 sub-bands. α is in cm³ s⁻¹. Power is the H
bound-bound and two-photon gas source in erg g⁻¹ s⁻¹. Negative means
emission. Ionization binding energy must be included before interpreting
this power as a gas temperature change.

The [pressure-fit experiment][fit] stays much warmer. Across 11 saved
times through step 147, the bath shape **increases** α by 2.41–13.88%
in [shell 1](bands1.csv) and 7.61–13.33% in [shell 83](bands83.csv)
relative to the gas shape, both with 129 bands. The largest 65-to-129
change in bath α is under 0.01%. Central H power at step 147 changes
from −8.31e−8 to −8.60e−8 erg g⁻¹ s⁻¹. Even a small direct heat
source can affect the electron supply for H₂ formation. Quantifying
that effect requires a coupled run. These tests give no basis for
selecting a new spectrum, adjusting the density or imposing a floor.

## Reproduction

Use the pinned manifests and data from [Run 41][end] (solver
`b0a6fed648c361d5e8af2ed5c9143129ec2114c0`) and [Run 39][fit]
(`26e42dd950227ea71ab4be0c5ca77845ae255df8`). Set RUN41 and RUN39
to the run roots, S41 and S39 to the matching source trees, and
OLD to the pre-correction source `caab8fe798caba596ca75819df2517c341d24482`.
Run from this revision, with its scripts and an empty output directory.

```sh
set -eu
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d)
base=docs/verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy
cold=$base/drivers/detachment/evolution/end128
warm=$base/initial/pressure/supported/reference
runjl() { julia -t1 --startup-file=no --compiled-modules=existing "$@"; }
runjl -O0 --project="$S41" scripts/cloud_atomic.jl "$RUN41" "$cold/prefix.sha256" \
  "$out/atomic.csv" 83 1 19 33 34 35 36 37 38 39 40 41 42 43 44 48 64 128
python3 scripts/cloud_rydberg.py "$out/atomic.csv" 83 > "$out/tail.csv"
runjl -O0 --project=. scripts/cloud_atomic_bands.jl "$out/atomic.csv" 83 33 41 128 > "$out/bands.csv"
set -- 1 19 33 41 64 99 105 108 120 140 147
for z in 1 83; do
  runjl -O0 --project="$S39" scripts/cloud_atomic.jl "$RUN39" "$warm/prefix.sha256" \
    "$out/fit$z.csv" "$z" "$@"
  runjl -O2 --project=. scripts/cloud_atomic_bands.jl "$out/fit$z.csv" "$z" "$@" > "$out/bands$z.csv"
done
runjl -O0 --project=. scripts/atomic_panels.jl > "$out/panels.csv"
runjl -O0 --project=. scripts/helium_shells.jl > "$out/helium.csv"
runjl -O2 --project="$OLD" scripts/atomic_cost.jl > "$out/titan-cloud-integration.csv" 2> "$out/titan-cloud-integration.log"
runjl -O2 --project=. scripts/atomic_cost.jl > "$out/titan-cold-atom.csv" 2> "$out/titan-cold-atom.log"
runjl -O2 --project=. test/test_cold_capture.jl
python3 -B -m unittest discover -s test -p 'test_*hydrogen.py'
python3 -B -m unittest discover -s test -p test_cloud_rydberg.py
```

The archive tests use the checked-in tables without access to live
runs. In the original fields, band −1 uses all groups, 0 is dark and
1…6 isolate one group. E is energy density in erg cm⁻³, net is
ionization in cm⁻³ s⁻¹, top is continuum injection through the
highest explicit levels per electron and proton, and second is the
H power in group 2. In the split tables without_ir retains only groups
2…6, and energy_error is the fractional change in group 1 energy.

[end]: ../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/evolution/end128/README.md
[fit]: ../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/README.md
