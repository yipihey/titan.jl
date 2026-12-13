# Why the cold donor shell becomes molecular

The [fresh evolution with restored rates](evolution/) isolates the
convective temperature split from the subsequent H⁻ failure.

At the end of the [first 69 Run 36 steps](../../history/) the donor
shell is at 23.06 K. Of 960 H nuclei per cm³, 77.2% are in H₂. The
recorded net local H₂ production rate is 5.4245e−5 molecules cm⁻³ s⁻¹.
The H⁻ channel contributes 5.4232e−5 and three-body formation with
neutral colliders contributes only 3.03e−23. The large source is a
secondary error after [convective cooling](../) has already set in.

## Failure in the extrapolated inverse

Reaction 14 of [Abel et al. 1997](https://arxiv.org/pdf/astro-ph/9608040#page=26)
describes H⁻ + e → H + 2e. The reverse produces H⁻ at a rate
k₁₄ n(H) n(e)² / K, where K = n(H) n(e) / n(H⁻) in equilibrium.
Write χ for the 0.754195 eV binding energy used by Titan. At low
temperature K includes exp(−χ/kT). Direct extrapolation of the
published polynomial in ln T therefore risks enormous errors in
the inverse even as the forward rate becomes tiny.

There is a model-independent check for a Maxwellian integral
with a fixed nonnegative cross section σ(E) and threshold χ.
Apart from a positive constant,

    T^(3/2) exp(χ/kT) k₁₄(T) = ∫[χ,∞) E σ(E) exp[−(E−χ)/kT] dE.

For colder gas the right side can only decrease. Normalize to 3000 K.
At step 69 in shell 83 the extrapolated fit gives 5.12e18 times that
reference. The [replay](original.csv) gives a reverse coefficient of
3.87e−5 cm⁶ s⁻¹ and an algebraic n(H⁻) of 65.95 cm⁻³. The latter
exceeds the electron density by a factor of 804. The trace-species
assumption breaks down. It first exceeds n(e) on this track at step 56.

The explorer's Structure panel and history track the density ratio
and its maximum. On a 375-pixel viewport, the largest relative error
against all 138 replayed n(H⁻)/n(e) ratios was 2.64e−6. The test
propagates the rounding bound of each stored log through the ratio
and checks the profile and history exports before and after the crossing.
With the Run 36 URL in VIEW and the report path in HERE run
`node test/explorer_hminus.cjs "$VIEW" "$HERE/original.csv"`.

## Recovering the historical treatment

The archived `julia/ChemRates.jl` under `archive/` gives k14 a 3000 K
lower join. Its `ChemNet.reverse_k` extrapolates the exothermic
coefficient as a power law through 3000 and 6000 K. In the dilute
ground-state limit K is proportional to T^(3/2) exp(−χ/kT). Therefore
we can apply the same two-point prescription to ln k₁₄ + χ/kT as a
function of ln T. The [paired solver](paired.csv) uses this scaled
rate in both directions and keeps the density-dependent v2 equilibrium
constant. The threshold cancels analytically in the reverse source,
even if the forward rate underflows. The v1 anchor is a historical
approximation. The join is continuous and its slope can change. The
temperature dependence at 23 K is an extrapolation, with no claim
of laboratory accuracy there.

On identical saved states this yields 2.17e−29 cm⁶ s⁻¹ for the
reverse coefficient, n(H⁻) = 3.14e−10 cm⁻³ and an H⁻ channel of
2.58e−16 molecules cm⁻³ s⁻¹ at step 69 in shell 83. Net H₂ formation
is slightly negative because the old abundances are still present.
The normalized integral becomes 2.88e−6. The four samples at or above
3000 K are unchanged in every column. In shell 83 at step 1 the
relative change in the net H₂ source is below 1e−13. Thus this
correction alone gives no reason to expect the initial buoyancy or
equilibrium radiation issue to disappear.

## Checks and reproduction

Both [tables](check.csv) use the original run for input. The checker
compares all six signed production channels and the net with the
binary fractions and exponents stored by the explorer. It also checks
the displayed temperature, free electrons and H⁻. The log ratio of
the two forward rates, inverse coefficients and inverse inputs agrees
with an independent polynomial evaluation to 1.14e−13 or better.
In the raw files input is H⁻ production by 2e + H and assoc is gross
associative detachment. Columns hm through net are signed H₂ sources.
All densities are in cm⁻³ except rho (g cm⁻³). The forward coefficient
is in cm³ s⁻¹. Threshold is χ/kT.

Set OLD to solver 5f07fbdb853a6bb066cceea646afd9d338e7360a and NEW to
b0a6fed648c361d5e8af2ed5c9143129ec2114c0. From the analysis tree set
HERE to this directory and OUT to a fresh path.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir "$OUT"
for name in original paired; do
    solver="$OLD"
    if [ "$name" = paired ]; then solver="$NEW"; fi
    julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$solver" \
        scripts/cloud_hminus.jl "$RUN36" "$HERE/../../history/prefix.sha256" "$OUT/$name.csv" 69 83
    cmp "$OUT/$name.csv" "$HERE/$name.csv"
done
python3 -B test/check_cloud_hminus.py "$RUN36" "$OUT" > "$OUT/check.csv"
cmp "$OUT/check.csv" "$HERE/check.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$NEW" "$NEW/test/test_hminus_pair.jl"
```

The separate fresh evolution uses the original cloud with convection
and signed infall and outflow. The target matches step 69 in Run 36.
Use a clean NEW checkout, the original line tables and Julia 1.12.6
on PATH with `--compiled-modules=existing -O2 -t1`.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 128 \
  --until 43247019539.667015 --wall 7200 --out "$NEW_RUN"
```
