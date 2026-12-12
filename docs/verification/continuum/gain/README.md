# Infrared continuum at the alternate grid stop

The [alternate spacing trial](../freefall/README.md) stopped during
advance 55 → 56. Its last accepted checkpoint has SHA-256
`0d11eef4302e8f2dcafeb866e78562fd2f15d641e0fa1d448bf23cb79c4eb2a8`.

## Failing trial state

The [input trace](transfer-trace.txt) records the minimum of each
collider density and of the inverse extinction length before each
new radiation solve. All five densities are positive. At the **start
of the second TR-BDF2 stage** the central shell reaches 75.33529 K
and 1.36717e−21 g cm⁻³. Its first group net absorption opacity is
−4.03821e−17 cm² g⁻¹, giving χ = −5.52094e−38 cm⁻¹.
The original line solver requires nonnegative χ because it uses χBν
for emissivity. This failure occurs before it can solve that stage.
The trial state was never accepted.

## Origin of the sign

In a [separate diagnostic](central-terms.txt) start with a copy of
the accepted state and vary only its central temperature. The thermal
term, hydrogen bound-free contribution and net extinction have units
of cm² g⁻¹. The spontaneous emission is in erg g⁻¹ s⁻¹. The net also
includes helium and the other first-group contributions.

| Input T (K) | Thermal | H bound-free | Net | Emission |
|---|---:|---:|---:|---:|
| 76.4800 | 8.01614e−14 | −7.98421e−14 | 3.19376e−16 | 6.11217e−8 |
| 75.0000 | 8.52716e−14 | −8.54539e−14 | −1.82248e−16 | 6.17318e−8 |

The atomic solver subtracts stimulated recombination in the net
bound-free absorption. It computes spontaneous emission independently.
Clipping χ to zero would erase both terms in a thermal source model.
The sign is a result of the existing group averages. These data alone
cannot establish gain at any particular H₂ frequency.

## Reproduction

Set R to the absolute path of this directory. Use a clean, disposable
checkout of a120310 with the [trial environment](../freefall/README.md),
including the verified table directory T and output parent D. The first
script instruments only the opacity evaluator in its own process. The
second uses a diagnostic-only print patch on that checkout. It should
reproduce the error. Neither script writes checkpoints.

```sh
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project=. "$R/ir_terms.jl" "$D/z19-freefall-outer"
git apply --check "$R/transfer-trace.patch" && git apply "$R/transfer-trace.patch"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. "$R/probe55.jl" "$D/z19-freefall-outer" "$T"
```

The temperature table takes the first shell printed after each input
marker. The trace retains the minima and the original error message.

## Eight-step diagnostic replay

Revision 09fa1c2 adds stable excess-intensity differences and independent
spontaneous emission to a120310. It retains the first-group approximation.
With b₁ the fraction of Planck power in that group, the prescribed
emissivity at a line frequency ν is

    jν = ρ emiss₁ Bν(T) / (4 σ T⁴ b₁).

Its integral over solid angle and the first band recovers ρ emiss₁.
Net extinction remains ρ κP,1, including stimulated recombination. No
division by net extinction is required. The Planck spectral shape is
an assumption even when emission and absorption are independent.

Run this from the signed trial checkout at 09fa1c2 with the same tables,
checkpoint and runtime. The choice of eight steps measures the excursion
through negative extinction. No simulation checkpoint or trajectory was
created. The first new solve recomputes transport from the old gas in a
fresh workspace using the candidate equations.

```sh
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. scripts/replay_transfer.jl "$D/z19-freefall-outer" "$T" 8 > "$D/signed-probe55.csv"
```

[Steps 56–63](grey/replay.csv) passed the stage solver and the explorer
population consistency check. The center cooled to 71.01 K before warming
to 76.11 K. At most 36 shells had negative extinction at the accepted
endpoints. All were positive at 240,666.18 yr. The maximum endpoint
line power residual relative to the sum of absolute shell powers was
3.70e−12 or less. The largest local residual on the thermal scale was
3.69e−13 or less. These are coupling checks, independent of the accuracy
of the assumed continuum spectrum or the time evolution.

Of 231 transitions in the verified 63-level subset, 50 have energies
above the first group's 0.7551 eV edge. The first-group approximation
applies its opacity to those lines too. It requires a separate sensitivity
check before any adoption.

## Group placement at two saved states

The [frozen comparisons](bands.csv) use the two saved endpoints above
and in the first free-fall trial. Each comparison first reproduces the
single-group calculation using a matrix of continuum values at the line
frequencies. It then changes the group assignment according to each
transition's energy. The continuum shape within each group remains
Planckian. Scaling the spectrum and its integral by the same exponential
avoids dividing two vanishing quantities in the Wien tail.

Both single-group controls reproduce the original signed solver's
escaping power exactly. The group-dependent calculation changes that
power by −1.27e−13 in relative terms at step 55 and −9.49e−14 at step
86. Shell differences normalized by absolute shell powers are below
1.27e−13. Both states are cold and have positive net extinction at the
sampled lines. This test does not cover the negative intermediate state,
hot gas or optically thick collapse. It does not validate the spectral
shape within each band.

Use revision 7c255c0 and the original frozen step 86 directory, with D
and T as above. The test suite includes independent continua along a
common ray and recovery of thermal transport from spectral inputs.

```sh
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project=. test/test_h2_transfer.jl
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project=. scripts/compare_h2_bands.jl "$T" "$D/frozen-bands" "$D/z19-freefall-outer" "$D/first-dynamical/frozen/z19-freefall-100"
```
