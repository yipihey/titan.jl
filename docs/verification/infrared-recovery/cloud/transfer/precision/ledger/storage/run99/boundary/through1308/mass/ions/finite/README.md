# Finite molecular ions at the Run 99 mass crossing

The [101-shell experiment](transport/README.md) adds spatial continuum
transport, tests sensitivity to the incident background and checks
the positivity of intermediate states at matched elapsed times.

[Prescribed continuum](finite.csv.gz) · [Evolving continuum](exchange.csv.gz)
· [Conservation and refinement checks](checks.csv.gz) · [Force moments](support.csv)

The [trace inventory problem](../README.md) persists as a force
sensitivity in time-dependent chemistry. At **step 1328**, the archived
net core force moment is +0.000147 of the magnitude of the gravity
moment. Both bound-level partition sums give an inward moment in the
closed-cell calculation. The v1 oscillator gives a much larger response.
Each comparison starts from the same 19 shells, evolves the gas locally
and replaces just the thermal pressure gradient on the 18 interior core
faces. Positive acceleration points outward.

| Closed cells with four substeps | Central T (K) | H nuclei in H₂⁺ | Central pressure ratio | First face acceleration (cm s⁻²) | Core net moment |
|---|---:|---:|---:|---:|---:|
| Kinetic oscillator | 71,263 | 31.73% | 0.911207 | −9.059 | −0.027905 |
| Lower bound-state sum | 72,300 | 11.91% | 1.001229 | +0.457 | −0.001129 |
| Upper bound-state sum | 72,564 | 12.61% | 1.003463 | +0.720 | −0.000543 |

The innermost face alone would give the wrong sign for the integrated
response in the two bound cases. This is a local pressure experiment.
The direction of motion in a self-consistent dynamical run is unresolved.

## Inputs and physical scope

Use the 302 neutral H₂ levels configured in Run 99, explicitly including
the same partition in the thermal energy, rate constants and opacity
evaluation. The two limiting H₂⁺ level sums and the density penalties
are the [earlier sensitivity choices](../README.md). Use the derivative
of each selected H₂⁺ partition for its energy. No new reaction was added.

Steps 1308, 1318, 1327, 1328 and 1330 provide 95 initial states.
Each individual test starts from the saved H, He and D populations
with zero inventory assigned to either molecular ion, consistent with
the archived mass and charge constraints. Dropping a previously carried
ion population would invalidate a continuation. These are independent
relaxations over one duration equal to the accepted step ending at
that profile. They are neither replays of the step nor successive states.

For each spectrum and state, integrate one, two and four equal backward
Euler intervals. Carry the ions and the gas energy between subdivisions.
The first experiment holds the six group energies fixed. The second
evolves all six and conserves the sum of material and radiation energies.
The gas-only solution supplies a Newton guess for the second experiment.
Both hold density and the overlying column fixed. The trial concentrations
set the local column. No spatial transport, H₂ line exchange, pressure
work or nuclear source is added. These tests cannot be used as restarts.

## Independent checks

All 1,710 end states and 3,990 substeps converged. The local solver uses
the same tolerance of 64 machine epsilons as the earlier finite cell
tests. The verifier reconstructs H, He, D and charge from individual
species, checks the inventory on every substep and re-sums selected
reaction balances with 256-bit products. Errors in those balances use
gross forward and reverse rates and the history operands in the
denominator. Energy errors use the initial thermal scale n_H k_B T
where n_H counts hydrogen nuclei. The independent Python check
reconstructs the optical Planck integral by a sum of exponentials.

| Largest absolute discrepancy | Prescribed | Evolving |
|---|---:|---:|
| Relative inventory or charge | 5.13 × 10⁻¹⁵ | 6.23 × 10⁻¹⁵ |
| Independent reaction balance | 7.24 × 10⁻¹⁵ | 7.09 × 10⁻¹⁵ |
| Energy / thermal scale | 3.66 × 10⁻¹⁵ | 5.17 × 10⁻¹⁵ |
| Relative pressure versus four parts | 5.67 × 10⁻¹⁵ | 4.89 × 10⁻¹⁵ |
| Relative pressure versus fixed-energy equilibrium | 4.71 × 10⁻⁷ | 6.44 × 10⁻⁷ |

The final composition is close to thermal equilibrium in these dense
shells. Refining long steps cannot resolve a short initial transient.
The equilibrium calculation fixes D species and uses equilibrium atomic
populations. The finite solver evolves D and uses the atomic rate solver.
In the closed test the largest net change of total radiation energy is
4.38 × 10⁻⁸ of the initial thermal scale.

## Unresolved H₂⁺ radiation

The [temperature history](range/README.md) brackets the first step
above 32,000 K and checks the trace inventory on both sides.

The kinetic association coefficient reaches its upper fit limit of
32,000 K in **720 of 855** endpoints for each experiment. The v1
source at `6e912d82`, julia/ChemRates.jl lines 98–99, has the same
temperature limit and a one-way reaction. Titan's current
src/kinetics/PrimordialNet.jl computes a reverse rate from the optical
group relative to thermal equilibrium. The opacity routine in
src/opacity/MultigroupOpacity.jl lacks a corresponding explicit H₂⁺
source or sink. It also counts H⁺ and He⁺ in its singly charged free-free
term. The ratio of H₂⁺ to that count reaches 0.3685 in these experiments.
At 1328 the central ratios for the two bound sums are 0.108 and 0.115.
A number ratio alone does not give a correction to total opacity.

For the lower sum at the center of step 1328, using four parts, the
prescribed optical energy is 94.274% of its Planck value. Association
and photodissociation are respectively 6.1251 × 10²⁹ and 5.7743 × 10²⁹
cm⁻³ s⁻¹. Allowing exchange brings the optical energy to within
6 × 10⁻¹⁴ of its Planck value in relative terms and the two rates
agree within 5 × 10⁻⁷ relative. This compares two large kinetic flows.
Converting their difference into radiative power requires a consistent
photon spectrum. Group 2 spans 0.7551–11.2 eV and includes energies
below the ground-state dissociation threshold. A single assumed photon
energy would not settle the issue. The reported energy checks concern
only the implemented continuum.

## Reproduction

Use Julia 1.12.6 and the parent run's manifest. Set N to the experimental
solver checkout at `72209df291ca58da54c18dc476fac16a0e228187`.
The original simulation used `d8a19c71`. The [parent](../README.md#reproduction)
specifies LIT and data. Use the verification checkout for these commands.

To verify the archived outputs with Python 3.12 and HDF5 tools alone, run

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass
f="$g/ions/finite"
w=$(mktemp -d)
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/states.tar.xz" -C "$w"
for name in finite exchange; do gzip -cd "$f/$name.csv.gz" >"$w/$name.csv"; done
python3 -B test/check_precision_finite.py "$w/mass" "$g/ions" "$w" "$w"
gzip -cd "$f/checks.csv.gz" | cmp - "$w/checks.csv"
cmp "$f/support.csv" "$w/support.csv"
```

To regenerate both experiments in the same shell, run

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
python3 -B test/ion_levels.py "$data" "$w/levels.csv"
jl=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" "$N/test/test_ion_radiation.jl"
"${jl[@]}" "$N/test/test_ion_exchange.jl"
for name in finite exchange; do
    opt=()
    if [ "$name" = exchange ]; then opt=(--exchange); fi
    "${jl[@]}" test/precision_finite.jl "${opt[@]}" "$LIT" "$w/mass" "$w/levels.csv" \
       "$g/ions/species.csv" "$w/new-$name.csv" 1308 1318 1327 1328 1330
    cmp "$w/new-$name.csv" "$w/$name.csv"
done
```
