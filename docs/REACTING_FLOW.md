# Finite molecular inventories on a fixed grid

[ReactingFlow](../scripts/reacting_flow.jl) is an experimental
finite-volume material solve. Its [tests](../test/test_reacting_flow.jl)
exercise transport order, conservation, energy derivatives, the
zero-flux limit and a converging flow. It uses the existing primordial
rates, [implicit stage](../scripts/primordial_trbdf2.jl) and non-LTE EOS.
It has no effect on the usual six-species solver. It requires prescribed
mass fluxes and continuum. It does not solve the momentum or radiation
equations, turbulence, nuclear burning or gas heating by radiation.

## Conservative equations

Use integrated face mass flux F in grams, positive outward. At the
origin F = 0. All incoming fluxes use the end-of-step donor state,
with an explicit external reservoir at an inflowing outer boundary.
There is no directed cycle on the line of cells. Sweep donors before
receivers and repeat until the outward columns evaluated with the
updated densities agree with those used to solve the rates. Compare
all four columns (H, He, He⁺ and H₂). Exclude the current cell from
this sweep since the local solver adds it. By default the required
relative change is 64 machine epsilons, the stage residual scale.
After 32 passes report failure. The limit bounds work on an unresolved
fixed point and never authorizes acceptance. Cache results within one
step only if all incoming states and columns are identical.

In a shell of fixed volume V with old mass M, define

    M' = M + sum(in) − sum(out)
    W  = M' + sum(out)
    Y₀ = [M Y + sum(in Y'ᵈ)] / W
    τ  = Δt M' / W

Here Y is number per gram, d marks a donor and in and out are unsigned
masses. The cell solve at density M'/V starts with history (M'/V) Y₀
and effective interval τ. Multiplying its storage equation by W
recovers the conservative balance including the outgoing material.
The two implicit molecular intermediates use this same history.
The reaction operator acts over Δt on the new shell mass M'. The
shorter τ is an algebraic consequence of moving the outflow term
to the storage side. It does not change the cloud clock.

Transport all elemental reservoirs, free neutrons and specific gas
energy u consistently. The energy constraint is

    W u' − M u − sum(in u'ᵈ) + (P + P')/2 [sum(out)/ρ' − sum(in/ρ'ᵈ)] = 0.

The bracket is the integrated outward volume flux. In a separate
diagnostic, prescribed_energy fixes the entire new gas energy and
replaces this balance. That diagnostic cannot test energy conservation.

## Precision and failure handling

The original energy zero gives even cold neutral gas a large binding
energy. In the optional neutral reference, subtract E₀(H) for each H
or D nucleus, including those in molecular ions and HD, directly from
the species coefficients before summing. The transported reservoirs
make this a constant shift per nucleus in the discrete equations.
Use the same convention for the initial state and any external donor.
No modified binding term enters the rates. Do not apply this shift
to a burning network without transforming its nuclear source terms.
The production energy convention is unchanged.

The local solve retains a backward error limit of 64 machine epsilons.
Halve the scales for H, He, D and charge, leaving half the tolerance
for forming the next mixed history. If damping can no longer change
any state component, test the two adjacent floating point values of
each independent coordinate. Only positive finite trials that strictly
reduce the maximum defect are eligible. Use the best such trial and
recheck every row. The 64-iteration limit includes these corrections.
Failure still rejects the solve. A retry from the atomic reservoir
changes the starting guess and helium direction only.

Run the material tests from the molecular inventory checkout.

```bash
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. test/test_reacting_flow.jl
```
