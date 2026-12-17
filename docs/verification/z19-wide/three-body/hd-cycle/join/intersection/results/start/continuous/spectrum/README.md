# Two continuous collapses through the first surface flag

[Saved brackets](brackets.csv) · [Central samples](samples.csv) ·
[Matched phases](phases.csv) · [Chemistry](chemistry.csv) ·
[Radial force checks](support.csv) · [Energy](energy.csv) · [Inputs](cases.tar.xz)

The [explorer check](remote97.json) compared the public Run 97 replay
with the local run, including checkpoint checks from 574 to 579.

Runs 96 and 97 both start at z = 19. Run 97 crosses the first surface
criterion one accepted step earlier in the sequence and about **29 days
later in physical time**. Its central molecular fraction reaches 0.25
at about 75 K lower temperature. The raw time intervals bracket the
difference between the two first detections within 28.69–28.90 days,
conditional on a crossing between adjacent samples. These are numerical
differences between runs. Time and spatial convergence of the delay
remain open.

## Which phase is being compared?

Differences below are Run 97 minus Run 96. Interpolate diagnostics between
the two bracketing samples using log₁₀ of the primordial density marker
0.75 ρ/M_H in cm⁻³, or decreasing xH₂, the fraction of H nuclei in H₂.
Titan's logn_c omits the factor of 0.75. The interpolation works with
elapsed seconds from a common local reference including both clock words.

| Central marker | Run 96 T (K) | ΔT (K) | ΔxH₂ | Δlog₁₀ density | Delay (days) |
|---|---:|---:|---:|---:|---:|
| 10¹⁸ | 3192.54 | +0.41 | −0.00145 | 0 | 28.89 |
| 10¹⁹ | 4112.34 | −0.89 | −0.00303 | 0 | 28.90 |
| 10²⁰ | 5950.27 | −14.39 | −0.00428 | 0 | 28.90 |
| xH₂ = 0.50 | 4548.79 | −25.62 | 0 | −0.01559 | 28.82 |
| xH₂ = 0.25 | 6743.53 | −75.11 | 0 | −0.01257 | 28.87 |

Quadratic interpolation using one additional sample on either side gives
−74.69 and −74.62 K for the last row. This tests interpolation sensitivity
only. The unmodified time brackets overlap at 10¹² through 10¹⁴ and
separate at 10¹⁵. Never use interpolated values to continue either run.

Run 96 uses 258 Dunham levels in solver `6607545c`. Run 97 uses 302
RACPPK levels in `82909445`. The verified initial state, controller,
boundary, manifest and configuration apart from spectrum agree. The
63 transport levels and 231 lines are common. Source revisions differ,
so attribution also needs the [controlled replay](../dissociation/managed.md)
and [thermochemistry checks](../dissociation/README.md).

For a chemical comparison reconstruct n from ρ(Yp + 2Yd)/M_H, subtract
H⁺, H₂ and the network's smooth D/H times xHD to obtain neutral H,
and use n xH₂/2 for H₂. Define Q = n(H)²/n(H₂) in cm⁻³. Split Δln K
for the dilute neutral equilibrium constant into changes of spectrum
and temperature, averaging over the two orders of substitution. At
10²⁰ the terms are +0.04615 and −0.02031 against Δln Q of +0.02599.
The residual includes interpolation, nonideal effects, transport and
departures from equilibrium. Even its sign depends on interpolation here.

## Gravity and surface selection

The independent selection uses saved face velocities and sound speeds
inferred from Mach numbers. The two rounding extremes of the Mach
diagnostic give the same decisions. A sonic jump exists one sample before
each flag. In both runs the central density is between 10⁻⁴ and 10⁻³
g cm⁻³ and the remaining condition is xH₂ < 0.25. The selected outer
faces are 18 and 19, with shocks at 19 and 20 respectively. That one
face difference makes the first surface masses 0.000790 and 0.001134 M☉.
See the [fixed-radius budget](../accretion/README.md) before interpreting
a change of surface mass as accretion.

The inner Mach < 0.1 region extends through 11 interior faces in both
cases. There the radial pressure moment including turbulence divided by
the magnitude of gravity is 1.0095 and 1.0074. Advection contributes
−0.5350 and −0.5538. The full momentum moments are −0.5281 and −0.5489.
They include mass flow through a fixed grid. Near cancellation between
gravity and pressure alone cannot establish equilibrium. These are
candidate surfaces in evolving flows.

Through step 579 the sums of absolute energy imbalances divided by the
sums of absolute escaping H₂ energy are 4.85 and 4.86 × 10⁻⁸. This
global check can miss local problems and omitted terms. No performance
comparison uses these runs' wall clocks, which include scheduling pauses.

## Reproduce

From the verification checkout use Python 3.11+, HDF5 command line tools
and the verified table directory LIT. The archive includes sparse
checkpoints and profiles, the central fraction series and step ledgers.
The full runs stay separate. A capture requires the original run directories
and a fresh output directory. The analysis below uses only the archive
and the level tables.

An initial capture ending at 545 could not bracket 10¹⁹ cm⁻³.
The final snapshot extends through step 579 in both runs and includes
both sides of each reported crossing.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/spectrum
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
levels=docs/verification/continuum/gain/coupled/long/chemistry/dissociation/dunham.csv
python3 -B scripts/cloud_spectrum.py "$w" "$w/report" "$LIT" "$levels"
python3 -B test/check_spectrum_onset.py "$w" "$w/report"
for f in brackets phases chemistry samples energy support; do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
python3 -B -m unittest test_cloud_spectrum test_h2_levels test_cloud_states
# Original capture, with R96 and R97 set to the managed runs
# python3 -B scripts/cloud_spectrum.py "$w/pair" "$w/new" "$LIT" "$levels" --capture "$R96" "$R97" --stop 579
```
