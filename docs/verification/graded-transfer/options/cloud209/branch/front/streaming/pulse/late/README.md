# Run 110 during dissociation in shells 119 and 120

The timestep bottleneck alternates between the local H₂ abundance and a
pulse in the outer optical radiation field. Both phases occur on the
same fixed grid. Keep the archived solver f441d875 and its controller
unchanged for the continuous trajectory.

## Chemistry and replenishment

In [shell 120](chem120.csv), steps 4890–4916, H₂ curvature set 20 of
27 accepted steps, group 2 energy set six and gas temperature set one.
The H₂ fraction (fraction of hydrogen nuclei in molecules) fell from
0.28334 to 0.02327 as the temperature rose from 2863 to 3482 K. The
27 steps cost 133 transfers and 2563 solver seconds. The elapsed time
between first and last endpoints was 2465147 s or 6.85e-8 initial
free-fall times. Work counts include the step ending at the first sample.

Two cancellations matter.

* At every endpoint the neutral three-body channel including reverse
  dissociation **produced** molecules. The HD exchange channel consumed
  more. At 4916 their rates were +6.112e11 and −6.430e11 molecules
  cm⁻³ s⁻¹. The net of all six channels was −2.586e10. The individual
  rates include their own reverse reactions. The forward estimates
  from cloud_chemistry.py are independent comparisons.
* [Instantaneous H₂ fraction rates](transport.csv) show advection
  replacing 98.58–99.18% of the chemical loss in shell 120. At 4916
  chemistry contributed −6.339e-6 s⁻¹, advection +6.287e-6 and mixing
  −1.750e-9. Their sum was −5.354e-8 s⁻¹. The advective contribution
  subtracts x times shell mass change before dividing by shell mass.
  Trapezoidal integration of the total over these endpoints gives
  −0.25894 versus measured −0.26007. This is a sampling check. Exact
  integrated closure would require the internal TR-BDF2 stages.

In [shell 119](chem119.csv) at 4784–4812 advection replaced 99.72–99.81%
of chemical loss. H₂ fell from 3.10e-4 to 3.55e-5 as gas heated from
5039 to 6445 K. A timestep based solely on local destruction misses the
replenishment. An equilibrium shortcut would also need to resolve the
[previously identified HD inconsistency](../../../../../../../../graded-start/cycle.md).
At step 4916 Q = n(HD)n(H)/(n(D)n(H₂)) was 4.758. Neutral exchange
requires 4.762 for balance while the two three-body balances imply
1.127 with ungated atomic densities. Here the density limits exceed
the elemental densities by over 998 times. The k54 fit is extrapolated
above 2112 K. This conflict between paths does not require the cloud
to be in equilibrium or establish which rate to replace.

## Optical propagation

All 29 accepted steps at 4784–4812 were limited by group 2 energy
in shells 161–166. The temperature in shell 162 changed by less than
0.00231 K. [History](history.csv) covers 4745–4840 (2289363 s).
Luminosities are signed gas-frame 4πr²F₂ / (3.828e33 erg/s) on the
outer face of each named shell, in the 0.7551–11.2 eV band. Peak powers
at 125, 162 and 169 were 181.03, 180.70 and 174.30 solar luminosities.

[Falling crossings](flight.csv) use fractions of the inlet maximum
at face 162. The radial travel time to 169 is 242899 s.

| Fraction | Measured lag (s) | Upper sampling bound (s) | Driven outer-area model (s) |
|---|---:|---:|---:|
| 0.50 | 205084 | 215325 | 204773 |
| 0.60 | 189431 | 199602 | 189176 |
| 0.75 | 168581 | 176998 | 168404 |

The [driven calculation](driven.csv) uses measured initial energies,
accepted intervals and the sampled inlet. The thin upwind discretization
stores energy per unit luminosity V/(4πr_outer²c), equivalent to
(1+q+q²) Δr/(3c) for q = r_inner/r_outer. This is shorter than Δr/c.
The observed early decline is consistent with spatial bias and pulse
broadening. Threshold crossings do not measure a signal front. Replacing
the area with the mean-area model overcorrects the half-height lag to
259717 s. Spatial refinement is still needed.

## Matched physical time

All paths start at 4777 and end at 136594537194000 s with zero low part.
The interval is 329844.287 s or 9.17e-9 of the initial 35983529874075 s
free-fall time. Reference reuses archived steps through 4811 and takes
a capped last step. Each final step repeated exactly after reload.
Only group 2 energy curvature weighting changes in the offline trials.

| Tolerance factor | Steps | H₂ transfers | Newton | GMRES | Max face 169 difference / fine peak | Max final ΔT anywhere (K) |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 fine | 53 | 228 | 445 | 2968 | — | — |
| 1 reference | 35 | 161 | 320 | 2427 | 0.0323% | 0.0606 |
| 2 intermediate | 26 | 125 | 254 | 2036 | 0.0565% | 0.1046 |
| 4 trial | 26 | 125 | 254 | 2048 | 0.0620% | 0.1072 |

[Work](interval/work.csv) excludes restart checks. Factor two saved
22.36% of transfers. Its maximum final absolute H₂ fraction difference
was 4.12e-7. During the interval the [interpolated differences](interval/fine-errors.csv)
reached 3.12 K in shell 119 and 0.349% of peak at face 125.
[Sampling cadence](interval/cadence.csv) contributes to these differences.
Fine is a temporal comparison on the same grid. The shorter interval's
vacuum shape test assumes a steady prehistory and its budget remainder
includes source and transport terms. Neither establishes conservation
or spatial accuracy. Test factor two across more fronts before adoption.

## Reproduction

From the repository root use the parent study's B (Run 110), QT
(archived environment), LIT (tables) and an empty absolute OUT.
Run each Julia job separately with one worker and one BLAS thread.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
e="$d/late"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH="scripts:$d"
python3 -B "$e/flight.py" "$B" "$OUT"
python3 -B "$e/chemistry.py" "$B" "$OUT"
julia --project="$QT" --startup-file=no --compiled-modules=existing "$e/transport.jl" "$LIT" "$B" "$OUT/transport"
for mode in fine reference intermediate trial; do
  julia --project="$QT" --startup-file=no --compiled-modules=existing "$e/replay.jl" "$LIT" "$B" "$OUT/$mode" "$mode"
done
mkdir "$OUT/interval"
python3 -B "$e/report.py" "$B" "$OUT" "$OUT/interval"
for mode in reference intermediate trial; do
  last=$(tail -1 "$OUT/$mode/steps.csv" | cut -d, -f2)
  python3 -B scripts/compare_cloud_states.py "$OUT/fine/step-4830.h5" "$OUT/$mode/step-$last.h5" > "$OUT/interval/$mode-vs-fine.csv"
done
python3 -B -m unittest discover -s "$d" -p 'test_*.py'
python3 -B -m unittest discover -s "$e" -p 'test_*.py'
node test/explorer_face_light.cjs "$RUN110_URL" "$e/history.csv" "$PWD/explorer/index.html"
```

The browser check needs Playwright and a server with Run 110 selected.
The Explorer's outer-face plot derives magnitudes from Float32 logs
and omits zeros. The original plot averages signed face powers before
taking the magnitude. On the mobile layout the new CSV values agreed
with nine positive face powers from checkpoints at steps 4745, 4793
and 4840 to 1.67 parts per million.

[Stage-integrated H₂ budgets and refinement](refinement/README.md) reveal unresolved timestep drift. [Retry comparisons](retry/README.md) measure the cost of immediate growth at two fronts.
