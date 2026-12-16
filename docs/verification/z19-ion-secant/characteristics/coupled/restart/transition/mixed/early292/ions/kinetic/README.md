# Molecular ions in the kinetic network

The [finite-time extension](../../../../../../../../../primordial-cell/README.md)
carries the molecular ion history, evolves helium and deuterium and
tests the consequences of using the same chemical potentials in the
reaction rates and free energy.

The [coupled hydrogen response](hydrogen/README.md) adds the proton
equation and tests both treatments of molecular excitation at fixed
gas energy.

The [solver verification](gates/README.md) reproduces four existing
production test failures with the same derivative reports as before
the rate extraction.

The six existing H₂ source terms can be used in a local implicit
solve with H⁻ and H₂⁺ in both the hydrogen and charge budgets. Holding
H₂ fixed failed in 15 of 5,800 shells. With H₂ responding all 5,800
converged in at most five Newton updates. **This is an offline test.**
It repeats a local calculation at each saved endpoint. No state is
carried to the next sample.

## Why the proton equation is also necessary

At fixed temperature and proton density the central H₂⁺ abundance
changes substantially from the value calculated with trace ions.
Fractions below refer to hydrogen nuclei. The [complete summary](summary.csv)
also records the electron density relative to its original value.

| Step | Original H₂ | Trace H₂⁺ | Coupled H₂ | Coupled H₂⁺ | Free electrons / original |
|---|---:|---:|---:|---:|---:|
| 260 | 0.18761 | 0.0000102 | 0.18760 | 0.0000102 | 0.974 |
| 280 | 0.04179 | 0.1834 | 0.02495 | 0.12780 | 1.184 |
| 288 | 0.03130 | 0.3513 | 0.01147 | 0.17286 | 1.172 |
| 292 | 0.03048 | 0.3690 | 0.01063 | 0.17539 | 1.171 |

Each intermediate is in steady state for the given material and
radiation. Define net forward rates for mutual neutralization (MN),
H⁻ + H⁺ → H₂⁺ + e (conversion), radiative association (RA),
H₂⁺ + H → H₂ + H⁺ (CT) and dissociative recombination (DR). With
the inverse reactions included, H₂⁺ balance gives

    RA + conversion − CT − DR = 0.

The molecular contribution to proton production is therefore

    CT − conversion − RA − MN = −MN − DR.

The electron equation gives the same result after using H⁻ balance.
The current advancing solver includes atomic and deuterium sources
for H⁺ and omits this molecular contribution. At 235, shell 1,
the reduced term is −1.292 cm⁻³ s⁻¹. Its magnitude times the saved
duration divided by the proton density is 6.36. At 292 that ratio
is 5.26 × 10¹⁴. These large ratios expose the stiffness of the
frozen state. They cannot be interpreted as a loss over the step.
Atomic ionization, charged species, temperature and the radiation
field can all respond. Adding this term explicitly to accepted states
would be inconsistent.

The next coupled test must include the proton residual, atomic kinetics
and consistent gas energy. Check the slow variables and fast-species
assumptions against the detailed network. At high temperature the
oscillator used for H₂⁺, its nonideal corrections and the applicability
of the rates remain open. The radiative association fit ends at
32,000 K and the shielding fit at 10,000 K in this code. The
[fixed-energy equilibrium experiment](../equilibrium/README.md)
illustrates the sensitivity to the partition sum.

## Local calculation

Use solver branch `science-molecular-inventory` at `e29265af`, based
on `7dafa1ed`. The two extraction commits `17a8dad9` and `144286ea`
share the original conditional ion solve, neutral H₂ rates and HD
exchange with the experiment. Before changing any concentrations,
the replay requires exact agreement with both original intermediate
densities and all six H₂ rates from the native residual diagnostic.
All 100 shells at each of 58 clocks passed.

Write h₀ and e₀ for the original neutral H and electron reservoirs,
m₀ for the density of H₂ and h, e, m, a and p for the new H, electrons,
H₂, H⁻ and H₂⁺ number densities. All are in cm⁻³. Recompute equilibrium
constants and solve the original two conditional rate equations for
a and p at each trial. Impose

    h + a + 2p + 2(m − m₀) = h₀
    e + a − p = e₀.

The first test fixes m = m₀. At the [15 failures](failures.csv),
sample h/h₀ from 0 to 1 at 65 and 257 points. Bisect the electron
equation for each h on an interval containing all feasible e. The
[finer scan](scan.csv) found minimum hydrogen excesses of 1.09–4.31%
of h₀. It samples one charge-balanced branch and cannot exclude
unresolved roots.

The second test adds (m − m₀)/Δt = R(H₂) using the duration just
completed as the scale for a backward Euler response. Include the
current shell in the shielding column at every iterate. Keep the
external column, radiation, density, temperature, proton, deuterium
and helium populations fixed. The held populations act as reservoirs.
This exercise does not conserve their energy or model transport.

Solve in log densities using automatic differentiation and halve the
update until the maximum scaled defect decreases. Scale conservation
by the original reservoirs. For the kinetic row use the old molecular
density over Δt plus one direction of each opposing reaction pair.
The stopping target of 64 machine epsilons resolves the summed flux
balance near floating-point precision. It cannot resolve a slow net
rate beneath roundoff in the one-way fluxes. The 64-update ceiling
records failure without accepting that state. No floor or abundance
clipping enters the solve.

[Raw solutions](results.csv.gz) contain both modes, with `m`, `hm`,
`mp` in particles cm⁻³. In the summary those columns count nuclei per
hydrogen nucleus. The [rate audit](rates.csv.gz) uses 256-bit arithmetic
for the reverse products and independent sums, with the same Float64
physical coefficients, partition sums and cross sections. The maximum
relative imbalance of the H⁻, H₂⁺ and H₂ equations is 7.57 × 10⁻¹⁵
on gross reaction scales. Independent sums of nuclear and charge
inventories give maximum discrepancies of 8.05 × 10⁻¹⁵ and 1.44 × 10⁻¹⁴.
This checks the numerical calculation of the existing rates. Physical
validation of the rate fits lies outside this check.

## Reproduction

Use the [parent setup](../../README.md#reproduction) for `$a` and
`$p`. Set `IV` to the solver checkout at `e29265af` with the pinned
manifest. Run from the verification checkout. Use a fresh `$OUT`
and one Julia and BLAS thread throughout.

```bash
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
ij=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$IV")
z="$p/early292/ions"
study="$OUT/kinetic"
"${ij[@]}" "$IV/test/test_molecular_inventory.jl"
"${ij[@]}" test/compare_molecular_inventory.jl "$study" "$a"
"${ij[@]}" test/check_molecular_rates.jl "$OUT/rates.csv" "$a"
"${ij[@]}" test/scan_molecular_inventory.jl "$study/failures.csv" "$OUT/scan.csv" "$a"
python3 -B test/check_molecular_inventory.py "$z" "$study" "$OUT/rates.csv" "$OUT/summary.csv"
gzip -dc "$z/kinetic/rates.csv.gz" | cmp - "$OUT/rates.csv"
gzip -dc "$z/kinetic/results.csv.gz" | cmp - "$study/results.csv"
cmp "$z/kinetic/failures.csv" "$study/failures.csv"
cmp "$z/kinetic/summary.csv" "$OUT/summary.csv"
cmp "$z/kinetic/scan.csv" "$OUT/scan.csv"
```
