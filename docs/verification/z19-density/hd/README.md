# HD cooling and the first red-density crossing

HD radiation has a large effect on this 100-zone collapse. The gas
crosses the red central density earlier and colder with the current
HD rates. Removing only HD radiation in an offline sensitivity run
moves the inner temperature past the red value. **Neither history
reproduces the red output at its nominal age.** The sensitivity
does not establish a correction factor or justify omitting HD.

## Separate the initial wave from the later cooling

Both [control](control.csv) and [sensitivity](omit_hd_radiation.csv)
start at Run 57's blue checkpoint. Over the first 15,000 yr they
share [29 nonzero clocks](startup.csv), ending at 14,531 yr.
The largest absolute differences are 0.2971 K or less in central
temperature and 0.0105 m/s or less in the largest outward interior
face speed. The latter can occur on different faces. Deltas are
sensitivity minus control. The blue input already has outward motion.
See the [separate red startup experiments](../../red/startup/README.md)
for the question about the compact calculation and 54c5d2d.

At 3.807369 Myr the [matched outputs](comparison.csv) have central
temperatures of 101.29 and 186.34 K. The density in the control is
40.0 times as large. The two clocks differ by 0.003323 s because the
requested age uses the high part of the control time. Both parts
are retained. There is no temporal interpolation.

Compare the last sample below and first sample at or above
1.8516069328435103e−18 g/cm³, the [red initial central density](../crossing/README.md).
Read temperature and H₂ mass fraction at 0.01016 M☉, and velocity at
0.01000 M☉, interpolating in the coordinates of each plotted curve.
These are endpoint pairs, not uncertainty bounds or predictions at
an exact crossing instant.

| Model | Step | Age (Myr) | Inner T (K) | Inner H₂ mass fraction | Inner velocity (m/s) |
|---|---|---|---|---|---|
| Control | 68 → 69 | 3.726 → 3.807 | 102.84 → 103.67 | 0.001103 → 0.001111 | −8.70 → −8.06 |
| Omit HD radiation | 79 → 80 | 5.497 → 5.536 | 296.77 → 313.31 | 0.001269 → 0.001284 | −10.35 → −11.33 |
| Red dotted | | 9 | 252.92 | 0.001401 | −14.66 |

The first crossings differ by 1.69 to 1.81 Myr at this sampling.
[ABN02 section 2](https://arxiv.org/pdf/astro-ph/0112088#page=2)
lists nine species without deuterium. Both Titan calculations evolve
deuterium chemistry, HD binding and the associated gas response.
The offline process zeros the common HD emission function including
its derivatives, removing the corresponding absorption, emission
and gas exchange. H₂ lines, collision-induced absorption, transient
IR, convection, the static halo, initial populations and boundaries
are unchanged. Adaptive steps differ. Geometry, initial mapping and
microphysics still differ from the 3D calculation. Time and mesh
convergence remain open.

All 70 control states matched the originals by Julia equality and
HDF5 data comparison. Diagnostics, conservation, radiation budgets
and H₂ stage histories matched byte for byte. Every saved origin
velocity in these two replays was zero. Through the common age,
cumulative escaping H₂ energies were 2.6443e47 and 2.6655e47 erg.
Sums of absolute step energy imbalances were 1.625e43 and 1.076e43
erg. These measure numerical closure of the full energy budget.
They give no error bound on the cooling law. The [control](control/solver.csv)
used 624 timed solve seconds for 69 steps with no retries. The
[sensitivity](omit_hd_radiation/solver.csv) used 689 s for 80 steps,
including two error rejections. Both include compilation within timed solves.

## Account for the actual gas loss

At every shell of steps 1–70 the reconstructed HD and atomic terms
sum exactly to the group 1 line source. The explicit H₂ loss is
separate. This checks 7,000 endpoint samples for duplicate H₂ line
cooling in this configuration. It does not test all radiation groups
or the time integration of each source. The [central replay](spectrum.csv)
stops before the [origin defect at step 71](../boundary/README.md).

Specific rates in erg g⁻¹ s⁻¹ are positive for HD and H₂ loss, positive
for compressional heating and positive for total internal energy gain.
Other exchange loss sums the remaining radiation groups and processes
after subtracting HD from the exchange loss. The total includes transport
and other gas terms. Only the separate H₂ rate comes from a Float32
profile. At step 69 the HD loss is 0.0012221, about 96% of the compression
0.0012753. H₂ removes 0.00001445. The total is +0.00003758.

## Check the molecular rates independently

The [level calculation](levels.csv) assumes optically thin, stationary
HD in v = 0, J = 0 through 9 with atomic H as the collider. Take the
downward rates from Rates_H_HD.dat in [FRIGUS 4.0.1](https://pypi.org/project/frigus/4.0.1/),
interpolate linearly between its 20 K nodes and reject temperatures
outside 100–2000 K. Use detailed balance for upward collisions. The
tabulated collision data and Titan's low-density fit are different.
The two comparisons below separate part of that dependence.

Use frequencies and intensities from [CDMS 003501 version 3](https://cdms.astro.uni-koeln.de/classic/predictions/catalog/e003501.cat).
Recover Einstein A by [inverting the integrated intensity](https://cdms.astro.uni-koeln.de/cdms/portal/general)
at 300 K with partition sum 5.0418. The separate LTE check includes
all 12 transitions. Use vacuum for spontaneous comparisons and a
54.5 K blackbody for the net rate. Titan uses the evolving IR group.
At step 69 its central energy exceeds the bath by 1.97e−7 in relative
terms. Integrated energy does not determine the photon occupation at
individual HD frequencies.

* At step 57 (179.08 K, 9,801 H atoms cm⁻³) the spontaneous rate per
  HD molecule is 3.119e−21 erg/s in Titan and 2.040e−21 erg/s from
  statistical equilibrium. The independent fit in
  [Lipovka et al. table 1](https://arxiv.org/pdf/astro-ph/0503682#page=3)
  gives 1.718e−21 erg/s for negligible incident radiation.
* Keep the ten levels and the same collision data. The dilute limit
  is the sum of ground-state excitation rates times excitation energy.
  The dense limit is LTE. Combining them as L_low L_LTE / (L_low + L_LTE)
  gives 3.465e−21 erg/s, **70% above** the full level solution in
  vacuum. At step 69 that difference is only 2.24%. The interpolation
  itself can introduce substantial error even with consistent limits.
* With the background included, Titan's net rate exceeds this independent
  calculation by 59.4% at step 57 and 7.71% at step 69. At step 69
  Titan's background reduces the rate by 8.38%. A spectrally resolved
  blackbody acting on LTE populations gives 13.92%. The difference
  includes the group approximation and the population assumptions.

Across all 70 samples the maximum relative difference between radiative
loss and collisional energy input is 1.07e−14. Dropping J = 9 changes
the net power by at most 4.42e−16 in relative terms. Using the alternative
spontaneous rates from hd_einstein_coeffs.dat changes it by up to 5.76%.
These are internal checks and sensitivities. The collision data,
optical depth, other colliders, HD chemistry, radiation spectrum and
relaxation time require separate checks before changing the solver.

## Reproduce

Use the [Run 57 environment](../README.md), solver 900a318f and the
original RUN directory with steps 0–92 available. Set TABLES to the
original H₂ input directory, SOLVER to the Julia project and OUT to
a new directory. Run from the verification repository root. Use a
fresh Julia process for each command. The diagnostic directories lack
production provenance and must never be used as restart inputs.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/z19-density
mkdir "$OUT"
pin="$OUT/prefix.sha256"
cat "$d"/{startup,continuation,crossing,origin}/prefix.sha256 > "$pin"
curl -fsSL https://cdms.astro.uni-koeln.de/classic/predictions/catalog/c003501.cat -o "$OUT/c003501.cat"
curl -fsSL https://files.pythonhosted.org/packages/bb/0a/7cbcef55fe59dce27641c83a82ae6da1d68b0ed6df7f9f5b4ba84691d922/frigus-4.0.1-py2.py3-none-any.whl -o "$OUT/frigus.whl"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/cloud_ir_medium.jl "$TABLES" "$RUN" "$pin" "$OUT/ir" 70
python3 -B scripts/cloud_hd_spectrum.py "$RUN" "$pin" "$OUT/ir" "$OUT/c003501.cat" 70 > "$OUT/spectrum.csv"
python3 -B scripts/cloud_hd_levels.py "$OUT/spectrum.csv" "$OUT/c003501.cat" "$OUT/frigus.whl" > "$OUT/levels.csv"
python3 -B test/check_cloud_hd_spectrum.py "$OUT/spectrum.csv" "$OUT/c003501.cat" "$OUT/frigus.whl"
for name in spectrum levels
do
  cmp "$OUT/$name.csv" "$d/hd/$name.csv"
done
for model in control omit_hd_radiation
do
  "${j[@]}" scripts/cloud_hd_loss.jl "$TABLES" "$RUN" "$pin" "$OUT/$model" "$model"
done
python3 -B scripts/compare_hd_loss.py "$RUN" "$pin" "$OUT/control" "$OUT/omit_hd_radiation" "$OUT/results"
for name in comparison startup control omit_hd_radiation
do
  cmp "$OUT/results/$name.csv" "$d/hd/$name.csv"
done
```

Both external files are checked by SHA-256 before parsing. The
wheel is read as data only. The stored checkpoint hashes identify
the original files. HDF5 timestamps and solver timings can change
on reproduction. The local archive hd-loss-900a318f.tar.gz containing
both replays has SHA-256
`b6fed688e94d4b33deefc41a934e62247ca374df12caccd0d63796782a04d514`.

For the read-only explorer, register the Run 57 directory, pin and
spectrum.csv together as an IR replay. Open `?run=run57&view=cooling`.
The history leaves step zero and all steps after 70 empty for these
rates. With BASE set to the guarded viewer URL, test the actual data,
mobile hover, frame selection, gaps and CSV export.

```bash
python3 -B scripts/explorer/verify.py "$BASE" run57 "$RUN" --ir-replay "$pin" "$OUT/spectrum.csv"
node test/explorer_hd_loss.cjs "$BASE" run57 "$OUT/spectrum.csv"
```
