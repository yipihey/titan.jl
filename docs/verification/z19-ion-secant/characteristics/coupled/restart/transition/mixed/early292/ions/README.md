# Molecular ions change the inferred central support

The [kinetic test](kinetic/README.md) recovers both inventories using
the existing reaction rates and identifies a missing molecular term
in the proton equation.

The [coupled equilibrium check](equilibrium/README.md) repeats the force
test with temperature, ionization and composition solved together.

**Treat this lineage as a diagnostic.** Reproduce the velocity reversal
with a conservative chemical inventory and thermodynamically consistent
ion model before interpreting it as a physical event. No state in this
directory replaces an accepted state.

## What the solver actually counts

At the pinned solver revision `7dafa1ed`, `species_densities` in
`src/kinetics/PrimordialNet.jl` assigns hydrogen nuclei to H, H⁺, H₂
and HD. It computes free electrons from H⁺, D⁺ and helium ions. The
network then solves a two-species steady state for H⁻ and H₂⁺ and
uses them in reaction rates. The coupled pressure call in
`src/hydro/Residuals.jl` leaves their densities at the default zero.
In contrast, the archived v1 `archive/julia/ChemNet.jl` includes the
fast species in the hydrogen and charge sums even when it solves
them algebraically.

The [native audit](tables/species.csv.xz) covers 5,800 shell states in 58
[checkpoints](tables/sources.csv). A second evaluation of the chemistry
reproduces all six H₂ source components, their total abundance rate,
electron density, H⁻ density and the hydrogen normalization before
exporting the inferred H₂⁺ density. Densities are in cm⁻³, source
rates in molecules cm⁻³ s⁻¹ and dxdt in s⁻¹. The [independent
inventory](tables/central.csv) reconstructs the tracked densities from
the saved abundances. Define the omitted fractions at fixed state as

    trace = (n(H⁻) + 2 n(H₂⁺)) / n(H nuclei)
    charge = (n(H₂⁺) − n(H⁻)) / n(electrons)

These quantify the inconsistency of treating both ions as trace.
They do not mean that the hydrodynamic mass increased or that one
can simply add this many ions. At 292 the central n(H₂⁺) is
7.30 × 10²¹ cm⁻³ for 3.95 × 10²² hydrogen nuclei cm⁻³. At face 11's
inner shell, 12.46% of hydrogen nuclei would still be required by
H₂⁺ alone.

| Central step | T (K) | Omitted H nuclei | Omitted charge / electrons |
|---|---:|---:|---:|
| 260 | 7,652 | 0.00175% | −2.88% |
| 270 | 22,248 | 2.12% | +5.58% |
| 280 | 37,496 | 18.38% | +26.47% |
| 292 | 51,864 | 36.90% | +35.88% |

## Why there is neutral H₂

The neutral reaction is close to its own equilibrium. At 292 the
central H₂ fraction by nuclei is 0.03047644. Solving the neutral
mass action relation at the same H + 2H₂ inventory gives 0.03047647.
The fixed-coefficient neutral relaxation time is 6.82 × 10⁻¹⁴ s
versus a step of 2,485 s. This is a single chemical mode. It
does not describe the time response of the coupled gas.

The check independently sums atomic and molecular levels and
recomputes the translational factor. It uses the EOS excess chemical
potentials at the saved composition. Using the [previously tested
302-state H₂ table](../../../../../../../../continuum/gain/coupled/long/chemistry/dissociation/README.md)
instead of the 258-state approximation gives 0.03393 with those
same coefficients. The ion discrepancy is a separate, larger effect.

## How much depends on the H₂⁺ level model?

Both v1 and the pinned rates use a rigid rotor through J = 60
and an unbounded harmonic vibrational ladder. At the central T of
292, 86.31% of that partition sum comes from modeled excitation
energies at or above 2.65066 eV. This is a property of the
approximation. It does not measure the dissociated fraction.

[Babb (2015), Table 1](https://doi.org/10.1088/0067-0049/216/1/21)
supplies 337 distinct ground-electronic-state binding energies.
[Zammit et al. (2017), Table 3](https://doi.org/10.3847/1538-4357/aa9712)
identifies the highest bound angular momentum for each vibrational
level and the last sampled by Babb. The code checks their overlap.
For each of 86 missing levels use either zero binding or the
binding of the last available member of that ladder. These bracket
the contribution assuming increasing energy with rotation for
fixed vibration. The spin weight is 2(2J + 1) times 1 for even J
and 3 for odd J, consistent with the original implementation.
The resulting partition sums span 27,215 to 30,392 compared to
74,506 for the oscillator. These limits cover only omitted
ground-state bound levels within this calculation. Dense plasma
effects, continuum states and electronic excitation remain uncertain.

## Restoring two constraints offline

In the [local calculation](tables/ions.csv) fix T, density, deuterium,
helium and the native excess chemical potentials. Use H for the
neutral number density, p for protons, e for electrons and Q for
charge from D and helium. Let A and B be the association constants
of H⁻ and H₂⁺, respectively. For each trial H solve

    (1 + A H) e² − Q e − K_ion H (1 + B H) = 0
    p = K_ion H / e
    n(H₂) = H² / K_diss
    H + p + 2 n(H₂) + A H e + 2 B H p = n(H nuclei) − n(HD).

Use the positive charge root and bisect the hydrogen equation to
adjacent floating-point values. The verifier checks both balances
and all four mass action relations. The omitted control sets A and B
to zero. The two bound cases scale B in proportion to the partition
sum. They share the same binding threshold and nonideal correction.
The test uses the central history and final shells above the existing
10,000 K shielding validity limit to focus on the extrapolated regime.
This selection has no effect on the evolution.

| At the centre of 292 | H⁺ | H₂ | H₂⁺ |
|---|---:|---:|---:|
| Omitted control | 0.49525 | 0.03048 | 0 |
| Conserved with original oscillator | 0.38551 | 0.01866 | 0.22476 |
| Conserved with lower bound on Z | 0.44262 | 0.02447 | 0.10795 |
| Conserved with upper bound on Z | 0.43774 | 0.02394 | 0.11793 |

All three columns are fractions by hydrogen nuclei. This calculation
isolates the size of the missing inventory. It cannot replace a
kinetic treatment in non-equilibrium gas.

## First interior face at 292

The pressure experiment starts from the original state and checks
that the non-LTE EOS reproduces both saved gas pressure and specific
internal energy exactly before changing the mixture. Keep the
atomic excitation energy and occupation pressure terms from the
original radiative solution. Pass each equilibrium mixture to
the same EOS with the existing H⁻ and H₂⁺ arguments populated.

The [shell table](tables/pressure.csv) gives pressure in dyn cm⁻² and
specific energy in erg g⁻¹. Evaluate first at fixed temperature.
Then keep the new composition frozen and find the temperature that
restores the original specific energy. The latter bisection requires
an initial bracket between T/2 and 2T and runs to adjacent floating
point temperatures. No bracket boundary is used as a fallback.
In both cases use the original grid, turbulent pressure, masses
and all other forces. Recompute the [pressure acceleration](tables/forces.csv)
by differencing the two shell pressures across the face.

| First face | Pressure / gravity at fixed T | Pressure / gravity at fixed energy | Velocity rate at fixed energy (cm s⁻²) |
|---|---:|---:|---:|
| Original | 1.01145 | 1.01145 | +0.588 |
| Omitted control | 1.01145 | 1.01145 | +0.588 |
| Original oscillator with conservation | 0.89139 | 0.96338 | −1.887 |
| Lower bound on Z | 0.95844 | 0.99094 | −0.468 |
| Upper bound on Z | 0.95461 | 0.98941 | −0.546 |

The ratios use the positive magnitude of gravity. These are responses
to two particular spectra. They do not bracket a radial derivative
or give a new trajectory. The bound-level tests at fixed energy
raise the central temperature to 52,954 and 53,057 K respectively.
Chemistry has not re-equilibrated after that adjustment. The existing
non-LTE gas energy uses 2.5 kT plus the reference energy per H₂⁺.
That expression does not in general equal the thermal energy derived
from either partition function. The original screening, atomic
response and ionic nonideal terms also need a consistency test before
these ions can be part of the evolved mixture.

The next solver change must address the hydrogen and charge inventory
together with chemical energy and the rates used by radiation, opacity
and the equation of state. A change to the partition sum alone leaves
the missing inventory. Adjusting a checkpoint would also lose the
prior dynamical response. Test the recovered accounting starting in
the dilute regime before the discrepancy grows.

## Reproduction

Use the [parent commands](../README.md#reproduction) to obtain
`$a` (the assembled series through 292) and the single-thread Julia
setup. The two primary data files are external inputs. The checker
requires the original file digests. Use a fresh directory.

```bash
export PYTHONPATH=test:scripts
native="$OUT/hot-chemistry"
data="$OUT/ion-tables"
orig="$p/early292"
mkdir "$data"
curl -fLsS 'https://content.cld.iop.org/journals/0067-0049/216/1/21/revision1/apjs506839t1_mrt.txt' -o "$data/apjs506839t1_mrt.txt"
curl -fLsS 'https://iopscience.iop.org/0004-637X/851/1/64/suppdata/apjaa9712t3_ascii.txt?doi=10.3847/1538-4357/aa9712' -o "$data/apjaa9712t3_ascii.txt"
eos="docs/verification/continuum/gain/coupled/long/chemistry/dissociation/dunham.csv"
python3 -B -m unittest test_hot_ions
"${j[@]}" scripts/hot_chemistry.jl "${inputs[@]}" "$a" "$native" 200 235 292
python3 -B test/check_hot_chemistry.py "$a" "$native" 200 235 292 "$eos" "$TABLES" "$native/central.csv"
python3 -B test/check_hot_ions.py "$native" "$data" "$native/ions.csv"
"${j[@]}" test/check_ion_pressure.jl "${inputs[@]}" "$orig/leg" "$native/ions.csv" "$native/pressure.csv" 200 292
python3 -B test/check_ion_forces.py "$orig/support/faces.csv" "$native/pressure.csv" "$native/forces.csv"
python3 -B test/verification_csv.py "$orig/ions/tables" "$native"
```
