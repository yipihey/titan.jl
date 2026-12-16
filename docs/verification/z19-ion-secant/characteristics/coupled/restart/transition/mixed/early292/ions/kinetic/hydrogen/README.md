# How proton kinetics and thermal response affect the first face

The [early cloud and relaxation tests](cloud/README.md) extend this
comparison to the initial state and check the fast-ion assumption
at 175 sampled clocks.

The [fixed-proton test](../README.md) found a potentially large missing
reaction rate. Its effect on the actual proton abundance depends on how
the other reactions respond. At step 235, shell 1 the frozen rate over
one step was 6.36 times the proton inventory. Allowing the atomic
populations to respond, including the missing term changes the proton
abundance there by only −4.71 × 10⁻⁹ relative. The largest response
in the cloud is **+1.76% in shell 14 at step 283**.

This is a local sensitivity experiment at the archived clocks. There
is no feedback to the saved line transport, radiation, gravity, motion
or previous history. The local experiments at successive clocks do
not form a time series of evolved states.

## Four-variable solve at fixed temperature

Use the existing multilevel atomic solver with updated neutral H and
electron densities. As in the original branch, the neutral H and H₂
columns include the current shell. Hold overlying columns, continuum
energies, helium populations and deuterium species fixed. Recompute
the atomic occupations at each iterate. The replay first checks the
original atomic excitation energy and pressure correction for exact
agreement with the 1,400 archived targets from 279 through 292.

The unknowns are free atomic hydrogen h, electrons e, H₂ molecules m
and protons p, all in cm⁻³. Solve the [two inventory equations](../README.md#local-calculation)
with p − p₀ added to the hydrogen defect and subtracted from the
electron defect. The H₂ equation uses all six source terms.
The additional proton equation is

    (p − p₀)/Δt = atomic net ionization − D charge exchange
                   + D⁺ exchange with H₂ − MN − DR.

MN and DR are the signed mutual neutralization and dissociative
recombination rates after subtracting their respective inverse rates.
The comparison drops only the last two terms. Both calculations retain
the inventories and the same fast-ion equations. The proton backward
error is scaled by p₀/Δt plus the forward proton loss terms. This
accounts for reactions with large opposing fluxes.

All 11,600 [solutions](protons.csv.gz) converged in five updates or
fewer. In the [summary](summary.csv), p is the central proton fraction,
m and mp count hydrogen nuclei in neutral and ionized molecules.
The raw data use particle number densities. The dp and de columns
give relative changes in proton and electron number densities when
adding the two molecular terms. The dm column is the difference in
the fraction of nuclei bound in H₂. Peak differences retain the
sign at the shell with greatest absolute difference. Electron density
changes by up to 1.76% and the H₂ fraction by 3.65 × 10⁻⁶. Independently
summing the hydrogen, charge and proton equations gives maximum scaled
defects of 3.64 × 10⁻¹⁵, 1.44 × 10⁻¹⁴ and 1.19 × 10⁻¹⁴.

## Fifth equation at fixed gas energy

Use the [original native energy targets](../../equilibrium/targets.csv)
for the inner 13 shells from 279 through 292. Initialize from the
four-variable solution including both molecular terms. Vary log
temperature together with the four log densities. Require the
non-LTE gas specific energy to return to the saved value, with
live atomic excitation and both molecular ions. Compare the existing
H₂⁺ energy (translation plus one kT of internal energy) to the energy
derived from the kinetic oscillator partition sum Z. The second
calculation adds kT (d log Z/d log T − 1) per H₂⁺. It uses the same
kinetic rates as the first.

All 364 [energy inversions](energy.csv) converged in at most four
updates. The [instantaneous force test](forces.csv) replaces only
the thermal pressure difference across each interior face. Use the
archived turbulent pressure, face geometry, mass and other forces.

| At 292, inner shell and first interior face | Archived | Original ion energy | Oscillator derivative |
|---|---:|---:|---:|
| Temperature (K) | 51,864 | 54,363 | 52,763 |
| H nuclei in H₂ | 3.05% | 1.73% | 1.91% |
| H nuclei in H₂⁺ included in inventory | 0 | 22.43% | 22.47% |
| Pressure acceleration / gravity magnitude | 1.01145 | 0.94813 | 0.89327 |
| Instantaneous acceleration (cm s⁻²) | +0.588 | −2.672 | −5.496 |

The inner velocity cannot be inferred from this pressure substitution.
The [equilibrium sensitivity](../../equilibrium/README.md) and these
kinetic tests agree that the original reversal is sensitive to the
ion treatment. The oscillator extrapolates beyond bound levels.
Trace-ion nonideal corrections, rate validity, helium and D response,
radiation energy accounting and transport remain unresolved. Neither
column justifies restarting an evolution from an adjusted state.

## Reproduction

Use the [parent setup](../README.md#reproduction), with the solver at
`dffa362a` and a fresh output directory. Execute from this verification
checkout. The test suite includes independently perturbed starting
abundances, a 5% temperature shift, finite differences of directional
derivatives, a separate energy moment of the oscillator and independent
sums of the gas and force balances.

```bash
export PYTHONPATH=test:scripts
d="$z/kinetic/hydrogen"
"${ij[@]}" "$IV/test/test_hydrogen_inventory.jl"
"${ij[@]}" test/compare_hydrogen_inventory.jl "$OUT/proton" "$a" {235..292}
"${ij[@]}" test/compare_hydrogen_energy.jl "$OUT/thermal" "$a"
"${ij[@]}" test/test_hydrogen_energy.jl "$a"
python3 -B test/check_hydrogen_inventory.py "$z/tables/species.csv" "$OUT/proton/results.csv" "$OUT/summary.csv"
python3 -B test/check_hydrogen_energy.py "$p/early292" "$OUT/thermal/results.csv" "$OUT/forces.csv"
gzip -dc "$d/protons.csv.gz" | cmp - "$OUT/proton/results.csv"
cmp "$d/energy.csv" "$OUT/thermal/results.csv"
cmp "$d/summary.csv" "$OUT/summary.csv"
cmp "$d/forces.csv" "$OUT/forces.csv"
```
