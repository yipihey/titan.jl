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
