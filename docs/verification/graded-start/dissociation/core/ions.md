# Ionization at the dissociation front

The [six-species replay](feedback.md) left large H⁺ and D⁺ residuals
after tiny changes in state. We can test these two rows independently
by adding the charge equations before solving them. The input records
are [Run 106 step 638](coarse/ions.csv) and [Run 107 step 636](fine/ions.csv).
Each includes both TR-BDF2 stages at 1, 2 and 4 subdivisions. The central
sphere covers one coarse shell or two fine shells.

## What the comparison establishes

The original solver's direct net rates sometimes have the opposite sign
to the chemical increment inferred from the change in stored ions and
net transport. Repeating the arithmetic at higher precision using the
same rounded state still gives wrong signs. Solving the conditional
storage equations gives a positive chemical increment in every sample.

| Grid | Shell-stage samples | H⁺ sign reversals | D⁺ sign reversals | Largest difference from storage |
|---|---:|---:|---:|---:|
| 101 | 14 | 8 | 4 | 5.54e−16 |
| 137 | 28 | 14 | 9 | 7.50e−16 |

Differences are absolute fractions of each element. At the first coarse
stage with one subdivision the raw D⁺ source times the stage duration
and mass ratio gives +6.046. Reassembling with 80 decimal digits at
the recorded inputs gives −0.237. Storage after accounting for advection
and mixing gives +0.00510418. The conditional solution reproduces that
increment with a change of 9.5 binary64 spacings in the saved endpoint.
Across all samples the separation between the conditional zero-rate and
finite-rate roots at the reaction evaluation point was below 0.129
endpoint spacings. Pointwise source evaluation at rounded abundances
cannot reliably determine this small separation.

The 48- and 80-digit solutions agree to within 8e−48 in increment.
Solving directly in binary64 differs from the 80-digit reference by
at most 2.56e−16. Agreement with the independently perturbed six-species
storage budgets is within 6.77e−16. These are observed local differences.
They do not bound global time integration error. All runs use Titan's
atomic coefficients and reaction fits. This calculation checks signs,
charge conservation, storage and numerical conditioning. It leaves
the accuracy of the atomic model and feedback from changing the other
fields open. No live residual, timestep or tolerance is changed.

## Derivation

Use h for stage duration, m for the new shell mass and mθ for the
reaction evaluation mass. The prescribed transport increment is h
times the inward net advective and mixing mass flux. For each ion,
p is the history tracer mass plus this transport increment, divided
by m. Rebuild the BDF history as (1+B) times midpoint tracer mass
minus B times initial tracer mass. The original storage comparison
uses the archived history. The conditional solve carries its own
midpoint forward within each substep.

Let x and y be H⁺/H and D⁺/D at the reaction evaluation point, r the
D/H number ratio and n the hydrogen nuclei density. With fixed H₂
and HD fractions, the reservoirs are U = 1 − xH₂ − r xHD and
V = 1 − xHD. Neutral fractions are U − x and V − y. S and R are
the effective ionization and recombination coefficients in s⁻¹.
The net transfer to D⁺ from charge exchange and fractionation per
D nucleus is

```text
F = n [k50 (V−y) x − k51 y (U−x) − k52 y xH₂/2 + k53 xHD x]
dx/dt = S (U−x) − R x − r F
dy/dt = S (V−y) − R y + F
```

This identity uses the same S and R for both isotopes as implemented
in Titan. The Python test first checks every captured term with the
original density arithmetic. Set a and b to the stage interpolation
of p with the initial abundances. With τ = θ h mθ/m, the charge
combination Q = x + r y satisfies

```text
Q = [a + r b + τ S (U + r V)] / [1 + τ (S + R)].
```

Substitute x = Q − r y in the D⁺ equation. Its storage residual is
quadratic and increasing in the physical domain. Use the rationalized
positive-slope root, verify both neutral complements and check the two
original equations separately. Setting inverse τ to zero in the same
root calculation gives the conditional zero-rate reference. Keep
temperature, radiation, electron-dependent atomic coefficients, other
species, mass and transport fixed throughout.

## Reproduction

Use the [archived projects and table inputs](increment.md) and fresh
directories. One standalone Julia process per grid captures the
coefficients before the atom workspace can be reused.

```sh
julia -t1 --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_ions.jl "$LIT" "$F" "$OUT/ions-coarse" 638 1 2 4
julia -t1 --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_ions.jl "$LIT" "$J" "$OUT/ions-fine" 636 1 2 4
D=docs/verification/graded-start/dissociation/core
python3 -B scripts/graded_ions.py "$D/coarse/ions.csv" "$D/fine/ions.csv" > "$OUT/ion-report.csv"
python3 -B test/test_graded_ions.py
```

In ions.csv, net, cx, fr and di are signed H atomic ionization,
charge exchange, fractionation and D atomic ionization per volume
per second. H and D are species rates per second. In the report,
digits = 0 selects binary64. H and D are solved endpoint fractions.
The q columns are chemical increments, raw and recomputed use the
saved state, required uses original storage, error checks the two
solved equations, shift and zero_distance use endpoint spacings.
Atomic_gap compares the captured atomic H net with its reconstruction
in increment units. Relax is τ (S + R).

The [atomic matrix and HD exchange checks](atoms.md) examine the held coefficients and their equilibrium implications.
