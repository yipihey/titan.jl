# HD thermodynamics and cooling in the graded cloud

Run 106 starts at z = 19 with x(D⁺) = 10⁻⁴ and x(HD) = 10⁻⁵ per
D nucleus in every shell. These are imposed by ABN02.jl and verified
in checkpoint zero. The LTE initializer in PrimordialNet.jl is a
different path. The central neutral exchange quotient starts at 0.0200
against an equilibrium estimate of 18.30. This alone is no reason to
impose chemical equilibrium on a collapsing cloud. The HD fraction
rises to 0.00935 by step 30 (21,032 yr). The initial charged exchange
contribution to its derivative exceeds the neutral exchange contribution
by more than five orders of magnitude.

## Free energy

ExoMol's [neutral HD ADJSAAM data](https://www.exomol.com/data/molecules/H2/1H-2H/ADJSAAM/)
from [Amaral et al. (2019)](https://doi.org/10.3847/1538-4357/ab1f65)
have 402 bound and 64 quasi-bound entries. A sum over all 466
reproduces the distributed partition function at every integer from
1 to 9,000 K to within 8.25e−6 relative using Titan's constants.
We use only the bound entries in comparisons with the 302 RACPPK H₂
states. [Zúñiga et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8543445/)
give 400 and 301 bound levels respectively. The largest relative
discrepancy in the molecular exchange ratio at the five sampled
temperatures is 0.057% at 10,000 K. The differing level inventories
remain an uncertainty.

The archived Helmholtz potential uses separate translational masses
for H, D, H₂ and HD but the same internal levels for both atoms and
both molecules. As a result, at 2,000 K the free-energy derivative
for D + H₂ ⇌ HD + H gives an equilibrium ratio of 0.800, distinct
even from the [three-body ratio](README.md) of 1.231.
For the offline comparison only, add the following free-energy density
to the original potential, keeping its excluded volumes unchanged.

```text
ΔF = −kT [n(D) ln(3/2) + n(HD) ln(Z_HD / Z_H₂)]
     −k (43 K) [n(D) + n(HD)]
```

The first term adjusts atomic nuclear spin and molecular excitation.
The second accounts for the rounded D charge transfer threshold
from [Savin (2002)](https://arxiv.org/pdf/astro-ph/0109356).
Shifting both D and HD leaves the HD dissociation energy relative
to neutral atoms unchanged. This is an approximation with common
atomic excited states. It does not implement isotope-dependent
photoionization or new reaction rates.

In [spectrum.csv](spectrum.csv), eos and corrected come from automatic
differentiation along the neutral exchange reaction at equal number
densities of 10¹⁹ cm⁻³. dilute repeats the corrected result at 10⁸.
charge columns use D + H⁺ ⇌ D⁺ + H. target uses the independent
mass-action calculation with these same state lists, reference uses
published partition sums, and delta columns are relative changes in
those sums. energy_change is ΔF − T ∂ΔF/∂T for one D and one HD per
cm³ in erg/cm³. energy_check compares against the explicit shift in
mean excitation and binding divided by kT for this pair. cv_check
compares the HD excitation derivative against the level variance in
units of k. These checks retain the pressure at fixed densities
because ΔF is linear in the species densities.

In [cloud.csv](cloud.csv), all 101 shells were evaluated at 13
checkpoints. Each step reports the centre and the largest absolute
relative change, once each. T is in K, rho in g/cm³. excitation,
binding and change are in erg/g. relative divides by 3/2 kT times
the number of heavy H, He and D particles per gram. check is the
derivative cross-check on this same scale and worst is its maximum
magnitude over all shells. The direct energy change at fixed abundances
is below 6.4 parts per million of this scale. q is the local neutral
quotient, bound the level-sum prediction, neutral and charged the
two kinetic paths. cx and target_cx compare charge exchange alone.
The hottest states exceed the reference temperature range and the
validity of several fitted reaction rates. They are stress tests only.

## Early cooling

[cooling.csv](cooling.csv) covers steps 0–166, central temperatures
107–207 K. Time and its low part are in seconds. charged and neutral
are exchange contributions to dx(HD)/dt in s⁻¹. nHD is in cm⁻³.
The lte and low columns give Titan's LTE emission and H collision
limit per molecule in erg/s. emit, loss and h2 give HD emission,
net HD loss in the IR group and separate net H₂ line loss in
erg cm⁻³ s⁻¹. The latter uses the Float32 export. Net HD includes
the radiation balance factor used by the solver. hd_fraction is
loss/(loss+h2). It reaches 98.22% at step 161. This denominator
excludes all other energy terms and describes only the central shell.

reference sums LTE level populations times A hν over 5,147
frequency-consistent bound transitions. Changing just the LTE part
of Titan's [Coppola et al. fit](https://discovery.ucl.ac.uk/id/eprint/1305680/1/MNRAS-2011-Coppola-487-93.pdf)
to this value, retaining the low-density limit and radiation balance,
multiplies HD loss by hd_factor and combined loss by pair_factor.
The latter peaks at 1.09692 on step 128. This is a local sensitivity,
not a time-integrated change. It does not test the collision fit,
non-LTE level populations, escape or the accuracy of the IR group.

**Data caveat.** States 397 (bound) and 438 (quasi-bound) have the
same J = 33 and v = 3. Eleven transition wavenumbers involving 397
fail the rounding check on energy differences and match the energy
of 438 instead. No level IDs were repaired. We omit the inconsistent
lines and retain the original bound-state sum. suspect_fraction is
the population fraction at 397. excluded_ratio gives the omitted
bound line power using the literal file labels divided by the retained
power. It stays below 10⁻¹⁰⁴ here. This does not establish reliability
at high temperatures.

## Reproduce

Use the same solver and paths as the [rate-switch check](README.md).
HD and OUT are new directories. Input digests are checked on read.

```sh
mkdir "$HD" "$OUT"
base=https://www.exomol.com/db/H2/1H-2H/ADJSAAM/1H-2H__ADJSAAM
curl -fsSL "$base.states.bz2" -o "$HD/states.bz2"
curl -fsSL "$base.trans.bz2" -o "$HD/trans.bz2"
curl -fsSL "$base.pf" -o "$HD/1H-2H__ADJSAAM.pf"
bzip2 -dc "$HD/states.bz2" > "$HD/HD.states"
bzip2 -dc "$HD/trans.bz2" > "$HD/HD.trans"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SOURCE" --startup-file=no --compiled-modules=existing \
  scripts/hd_spectrum.jl "$TABLES" "$HD" "$OUT/sums"
julia --project="$SOURCE" --startup-file=no --compiled-modules=existing \
  scripts/hd_cloud.jl "$TABLES" "$HD" "$F" "$OUT/cloud" \
  0 1 166 224 258 353 438 488 530 574 599 652 680
python3 -B scripts/hd_cooling.py "$F" "$HD" "$OUT/cloud/startup.csv" > "$OUT/cooling.csv"
python3 -B test/test_hd_spectrum.py
```
