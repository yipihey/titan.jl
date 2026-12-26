# Graded z = 19 cloud startup

The [three-grid startup check](quarter/README.md) measures how accurately
the initial pressure gradients reproduce the fitted gravitational support
and compares the first 25 steps at identical physical times.

Runs 106 and 107 use the 20,000 solar mass z = 19 profile, inner
pressure fit requested at 72.48364088190752 solar masses and applied
through the first enclosing face at 126.79960 solar masses, coupled H₂ transfer,
collision-induced absorption, matched IR and compatible gravity work.
The 101-shell calculation used 471c4992. The 137-shell calculation used
c345dfc6 and bisected the central sphere in radius and the next 35
logarithmic shells. Both have a stationary left face at zero. The
101-shell control on the second revision reproduced the original
startup checkpoints in the shared prefix.

The [envelope refinement](envelope/README.md) extends the nested grid
through shell 60 and checks how the pressure fit changes on a fully
subdivided grid.

## Run 107 checkpoint continuity

The [prefix hashes](run107-976.sha256) include the digest of the
checkpoint manifest reconstructed by cloud_prefix.py and the five
retained history prefixes. The 137-shell worker reached its wall
budget at step 976 with checkpoint SHA-256
`88542139972748fdbce4e4c2ef92c2a6cd852781f69ffc2fd11fcaff34eb36d4`.
It resumed on c345dfc6. Step 977 accepted the saved 785.4767758374161 s
proposal without rejection. Subtraction of the two-part clocks gave
the accepted duration exactly. The full prefix check passed again
after step 977. This verifies stored history continuity only.
Exclude step 964 (worker suspension) and 977 (restart warmup) from
steady performance measurements. Steps 980 and 981 also include
worker suspensions during the isolated momentum tests. Step 983
includes the suspension for the Run 108 gas energy audit. Step 986
includes the offline stage replays and repeat endpoint audit.
Steps 988–990 include the surface profile and mobile checks.

```sh
python3 -B scripts/cloud_prefix.py "$J" 976 "$fresh" --extend
manifest="$PWD/docs/verification/graded-start/run107-976.sha256"
(cd "$fresh" && shasum -a 256 -c "$manifest")
```

## Common times

[Clocks](clocks.csv) agree through step 25. The first time difference
is −0.73154 seconds at step 26. Over the 25 shared steps, the maximum
difference in velocity change at corresponding faces was 1.423e-7 cm/s
at the outer face of shell 43, step 18. The last shared state, at
1.01000673176e11 seconds, shows a peak velocity change of about
−162 cm/s inside the fitted core. Inner refinement alone does not remove
that motion. See the [profiles of core statistics](shared.csv),
[regional contributions](regions.csv) and [integrated budgets](totals.csv).
At this time the two runs agree on 7.70346e32 erg/s of escaping H₂ line
power. This comparison does not test absolute transfer accuracy.

## Common densities

[First crossing brackets](crossings.csv) use log₁₀ of the primordial
hydrogen nuclei density in cm⁻³, calculated as 0.75ρ/m_H. Explorer
`logn_c` is log₁₀(ρ/m_H). The shift is −0.12494 dex. The script checks
both bracket endpoints against the full checkpoint densities and clocks.
Interpolate each field in log density using the recorded upper weight.
The central temperature and molecular fraction sample the first zone on
each mesh, whose volumes differ. Velocity is sampled on their shared
face at 1.6118792043e9 cm.

Across eight levels from 3.25 through 3.90, both runs cross each level in
the same step. Interpolated central temperatures differ by at most
1.12e-9 K, molecular fractions by at most 3.61e-15, and crossing times
by under 164 seconds. The interpolation uncertainty is not included.
These are differences between calculations at early times. They cannot
establish resolution of the later three-body molecular transition.

## Reproduce

Set F and J to the original run directories and CONTROL to the 101-shell
replay at c345dfc6. Use the startup tools in the verification checkout
at cefeefff and a new output directory. The bracket script is in the
audit checkout and needs h5dump. Both histories must include step 115.

```sh
PYTHONPATH="$VERIFY/test:$VERIFY/scripts" python3 "$VERIFY/test/check_inner_start.py" \
  "$OUT/base" "$OUT/fine" "$OUT/check" --graded --capture "$F" "$J" --control "$CONTROL"
python3 test/test_inner_crossing.py
python3 scripts/audit_inner_density.py "$F" "$J" "$OUT/crossings.csv" 115 \
  3.25 3.4 3.5 3.6 3.65 3.75 3.85 3.9
```

## What the inner refinement resolves

The [age brackets](ages.csv) put both runs' first crossings of 10⁶
and 10⁷ hydrogen nuclei cm⁻³ at steps 166 and 187 respectively.
At each density, interpolate the shell integrals in mass inside
the original first face, then divide to obtain intensive quantities.
This compares [the same central sphere](central.csv) on both grids.
Mass-weighted temperatures differ by at most 6.06e−8 K and the fraction
of hydrogen nuclei in H₂ differs by less than 4.74e−14. The interpolated
delays (284 and 1501 s) are tiny compared with the bracketing steps
of order 10¹¹ s. A physical lag is unresolved.

The [overlap table](overlap.csv) compares corresponding shells at the
coarse crossing time (`moments`) and at equal central sphere density
(`matched`). Each fraction sums absolute contributions inside original
shells 1–36 and divides by the total across shells 1–101. The L1 columns
sum absolute differences divided by the sum of absolute coarse values
over the indicated region. Shell zero in the comparison files is an
aggregate and is excluded. The line field integrates flux divergence,
the gas field integrates net H₂ gas loss, and chemistry uses the net
molecular production rate. A negative shell contributes its magnitude.
These are spatial diagnostics, not signed luminosities or gross reaction
rates. Cancellation inside a shell remains possible.

At 10⁷ cm⁻³ the refined sphere carries only about 10⁻¹⁴ of the absolute
line power. The [101-shell milestone profiles](emission.csv) track this
fraction forward. Even at 10¹⁵ cm⁻³ the inner 0.91 AU contains 0.081%
of the absolute line power and 1.09% of the absolute net chemistry.
Half the cumulative line power is reached in shell 53 (57–74 AU).
The `shell90` column gives the first shell enclosing at least 90%.
Both the 50% and 90% markers describe the spatial distribution of the
signal. They do not bound the error in transport.

A further resolution test should subdivide the envelope. At the ten
sampled densities the largest 90% shell index is 96. The existing
`--nz 202 --core-cells 2 --bisect-log 100` would bisect the entire
original grid including the outer boundary region. Compare a fresh
101-shell control at the same revision and settings. This is a proposed
comparison. The present pair establishes only inner-grid sensitivity.

## Extension to higher density

Both calculations crossed 10⁸ and 10⁹ cm⁻³ on steps 224 and 258.
At 10⁹ the common central volume gives 649.217 K and xH₂ = 0.0133725.
The fine minus coarse differences are −5.17e−7 K and +2.74e−11.
Only 3.67e−10 of the absolute line power is inside the refined region
at matched density.

Both runs crossed 10¹⁰ cm⁻³ at step 290. Inside the original first
face the mass-weighted temperature was 776.569 K and xH₂ was 0.133828.
The fine minus coarse differences were −4.65e−8 K and +5.59e−9.
The interpolated crossing delay of 3160 s is much smaller than the
1.05e9 s fine bracket. Only 2.50e−8 of the absolute line power is
inside the refined region. This tests inner remapping during molecular
formation and leaves envelope transport and shock resolution open.

At 10¹¹ cm⁻³ both grids crossed at step 320. The same central volume
reached 1013.222 K and xH₂ = 0.619336. The fine minus coarse changes
were +0.000281 K and +1.38e−7. The interpolated 9930 s delay is small
compared with the 2.51e8 s bracket. The refined region still accounts
for only 4.09e−7 of the unsigned line power and 5.47e−7 of the absolute
net molecular production summed over shells.

At 10¹² cm⁻³ the first accepted crossings are at steps 353 and 354.
Matching the mass inside the original central sphere gives 1255.639 K
and xH₂ = 0.9229943 on the coarse grid. Fine minus coarse is +0.02764 K
and +2.921e−6. The interpolated fine crossing is 2.17e5 s earlier,
within the 5.85e7 s fine bracket. The step numbers alone would suggest
the opposite ordering. The timing difference is unresolved. At the
time of coarse step 353, linear interpolation instead gives changes of
+0.09840 K and +3.930e−5. The fine central temperature from adjacent
quadratic fits spans 1256.770–1256.788 K, bracketing the coarse value.
The refined region contributes only 2.66e−6 of the absolute line
power at matched density. Convergence of the emitting envelope
requires a different spatial test.

At 10¹³ cm⁻³ the first crossings occurred at steps 384 and 385.
Linear matching gives 1505.445 K and xH₂ = 0.989697 inside the original
first face. Fine minus coarse gives +0.04034 K and −4.576e−6 in xH₂.
The refined region contains only 2.23e−5 of the absolute line power
and 3.53e−6 of the absolute net molecular production on the coarse grid.

At 10¹⁴ cm⁻³ the crossings occur at steps 411 and 413. The central
sphere has already passed a [maximum in molecular fraction](turnover/README.md).
Linear matching gives 1758.764 K and xH₂ = 0.964574. Fine minus
coarse is −0.0210 K and −3.10e−6. Both quadratic fits give a positive
temperature difference (+0.0671 to +0.0752 K). The sign is unresolved.
The refined region still contains only 0.0162% of the absolute line power.

At 10¹⁵ cm⁻³ the crossings occur at steps 438 and 440. Linear matching
in the common central sphere gives 2025.670 K and xH₂ = 0.921394
on the original grid. Fine minus coarse is +0.0822 K and −1.537e−5.
Both quadratic fits agree on the signs (+0.0299 to +0.0355 K and
−1.607e−5 to −1.508e−5). In the refined region the shellwise L1
difference in line power reaches 3.98% of the original absolute
power there. This region supplies just 0.0805% of the original
absolute power across the cloud. Agreement in central temperature
does not establish convergence of the outer emission.

At 10¹⁶ cm⁻³ (steps 466 and 468) the two grids diverge more clearly.
Inside the common sphere linear matching gives 2201.75 and 2204.52 K
and xH₂ of 0.92955 and 0.92852. Both quadratic fits give differences
within 0.006 K and 0.000003 in xH₂ of the linear differences. The
central net production of H₂ is positive on both grids. Its value on
the finer grid is 19.3% smaller. The sum of absolute differences of
net chemical rates across the refined shells reaches 22.9% of the
coarse sum of magnitudes. This sensitivity of the net rate warrants
tracking both directions of the reaction separately.

At 10¹⁷ cm⁻³ (steps 493 and 494) the finer grid gives 2600.89 K
against 2592.68 K, with xH₂ lower by 0.00394 in the same central
sphere. Across all three interpolation choices the difference is
+8.21 to +8.33 K and −0.00397 to −0.00394 in xH₂. Both central
net production rates are negative again. The [recovery](turnover/README.md)
is transient. The refined region now accounts for 19.3% of the
absolute net chemical source on the original grid, up from 4.07%
at 10¹⁶. The full-grid sum of absolute differences reaches 4.60%
of the original sum of magnitudes at matched density and 4.42%
at matched time. The corresponding line power differences remain
below 0.012%. This comparison does not establish chemical convergence.

At 10¹⁸ cm⁻³ (steps 519 and 521), the fine central sphere reaches
the target earlier. The two crossing brackets are disjoint by
50,357 s. Linear interpolation gives a lead of 106,934 s and both
quadratics give a lead within 160 s of that estimate. The fine
temperature is higher by 9.02–9.09 K and xH₂ lower by 0.00509–0.00511.
The refined region carries 45.4% of the absolute net chemical source
on the original grid. Full-grid chemical differences rise to 9.56%
at matched density and 13.49% at matched time. Both line power
differences stay below 0.011%. Thermal and chemical histories therefore
need to be checked independently of the surface luminosity.

At 10¹⁹ cm⁻³ (steps 545 and 547), the fine crossing leads by about
195,430 s. The matched fine sphere is 13.57–13.65 K warmer with
xH₂ lower by 0.00648–0.00650. The full-grid chemical difference
is 14.70% at [matched density](net19-matched.csv) and 51.90% at
[matched time](net19-moments.csv). Both adjacent quadratic time fits
give 51.8–51.9%. The time comparison samples the fine solution between
steps 558 and 559, well past its own crossing. The two comparisons
measure different combinations of timing and radial structure.

The largest absolute chemical discrepancy is in shell 25 at matched
density and 21 at matched time. Coarse shells 18–29, spanning
1.006e11 to 2.235e12 cm, contain 72.6% and 85.5% of the respective
sums of absolute differences. This interval was selected after
examining the profiles. The disagreement extends well beyond the
central cell. The full-grid line power difference is below 0.011%
in both comparisons. Rates in both profile files are molecules/s
per common shell, with negative values indicating net destruction.

The [dissociation budgets](dissociation/README.md) separate mass
and rate effects through 10²⁰ cm⁻³. They also test timestep refinement
on each mesh at the 10¹⁹ crossing.

### Sensitivity to interpolation

The [density fits](interpolation.csv) repeat the common-sphere
comparison with a third checkpoint immediately before or after each
crossing bracket. Interpolate local clock offsets, temperature times
gas mass, hydrogen count and the number of hydrogen nuclei in H₂ as
quadratics in enclosed gas mass. Form ratios only after interpolation.
These are sensitivity tests, not bounds on the integration error.

At 10¹³ cm⁻³ the quadratic temperature differences are +0.02909
and +0.03240 K. Both molecular fraction differences are negative,
between −1.76e−6 and −1.51e−6. At 10¹² cm⁻³ both quadratic fits
reverse the signs of the linear timing and molecular differences.
Neither of those signs is resolved. The origin remains included on
both meshes. This comparison covers the same physical volume even
though the central zone on the finer mesh has one eighth its volume.

At 10²¹ cm⁻³ on Run 106, the same region contains 96.0% of the
absolute net chemistry but only 0.212% of the absolute line power.
The [chemical rates](chemistry.csv) separate shells with net production
and net destruction before integrating. Half of formation lies inside
shell 14, half of destruction inside shell 17, and half of line power
inside shell 53. The chemical sign is an instantaneous endpoint
diagnostic. Read the [HD cycle check](cycle.md) before interpreting
the near-cancelling channels.

### Reproduce the overlap check

Use the same verification checkout as above at cefeefff on
`science-red-verification`. Supply both managed runs with milestone files,
Run 106 through step 599 and Run 107 through at least 560.

```sh
PYTHONPATH="$VERIFY/test:$VERIFY/scripts" python3 "$VERIFY/test/check_inner_collapse.py" \
  "$OUT/capture" "$OUT/pair" "$F" "$J" --graded --after 5 --through 19 --density-match
for t in matched moments; do
  awk -F, 'NR==1||($1==19&&$2>0&&$4=="net_molecules_s")' "$OUT/pair/$t.csv" > "$OUT/net19-$t.csv"
done
cp "$OUT/pair/ages.csv" "$OUT/ages.csv"
python3 -B scripts/graded_interpolation.py "$F" "$J" "$OUT/ages.csv" > "$OUT/interpolation.csv"
python3 -B test/test_graded_interpolation.py
awk -F, 'NR==1 || $2==1' "$OUT/pair/matched.csv" > "$OUT/central.csv"
python3 test/test_graded_overlap.py
python3 scripts/graded_overlap.py "$OUT/pair" > "$OUT/overlap.csv"
python3 scripts/graded_emission.py "$F" --through 21 > "$OUT/emission.csv"
python3 scripts/graded_emission.py "$F" --through 21 --chemistry > "$OUT/chemistry.csv"
```
