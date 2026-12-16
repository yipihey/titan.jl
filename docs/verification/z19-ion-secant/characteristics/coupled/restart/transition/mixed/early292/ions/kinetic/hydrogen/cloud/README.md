# Fast molecular ions from the initial cloud through the hot core

The algebraic ion solve remains a candidate across the sampled collapse.
The trace approximation fails independently. A fast reaction can hold
a substantial fraction of the hydrogen in H₂⁺ while closely following
its instantaneous steady state.

## Proton response in the early cloud

Repeat the [paired proton calculation](../README.md) at the initial
state and every native checkpoint retained directly in the Run 66
reference legs through 200. Use the mixed IR continuation from that
clock through 235. The [118 clocks](sources.csv) include one overlap
at 235 with the hot audit. The initial diagnostic uses the duration
of the first accepted step. Later probes use the duration just
completed. These are local sensitivities. The durations are not
used to advance the saved solution.

All 23,600 [local calculations](results.csv.gz) converged. The
[summary](early.csv) uses the same units and conventions as the
parent. Python decodes each original state independently and checks
the initial composition before recomputing conservation. The overlap
at 235 agrees exactly, including all signed proton contributions.

The largest relative effect on H⁺ from the two molecular terms in
this sample is −2.00 × 10⁻⁵ in shell 91 at step 66. The largest change
in the fraction of H nuclei bound in H₂ is −1.36 × 10⁻¹⁰ in shell 89
at that clock. Later, the peak proton response first exceeds this
early maximum at 252, reaching +1.04% at 260 in the centre. The
peak is in shell 14 by 262. This comparison measures the contribution
of the molecular reactions to the proton equation at fixed T.
Both versions already include H⁻ and H₂⁺ in the inventories.

## Are the ions actually fast?

Use the paired solution including the proton contribution at all
175 distinct clocks from 0 to 292. Freeze local temperature, protons,
neutral H₂, He, D and radiation. Let z denote the two ion densities
(H⁻, H₂⁺), and q the available densities (H, electrons). The conditional
kinetic system has the form

    dz/dt = A(q) [z_eq(q) − z].

Reconstruct A from the individual gross fluxes, including inverse
reactions. Its diagonal entries are loss rates per particle. The
off-diagonal entries are negative conversion rates per particle.
The two inventories give dq/dz = −C, with rows (1, 2) and (1, −1).
At steady state the derivative of A multiplies zero. Thus

    d(δz)/dt = −B δz
    B = A [I + (∂z_eq/∂q) C].

Compute the derivative with automatic differentiation including
the dependence of the nonideal constants on q. The [mode data](modes.csv.gz)
give the four entries of B and the smallest real part of the
eigenvalues of A and B, all in s⁻¹. Positive rates indicate decay.
The independent check uses the quadratic formula with the determinant
to avoid cancellation in the smaller root. The [time comparison](relaxation.csv)
reports τ, the inverse of the slower decay rate of B.

* All 17,500 samples have positive restoring rates. Their ratio to
  the conditional rates ranges from 0.971 to 1.137.
* In 2,331 samples τ exceeds the step duration. All are at or beyond
  shell 73. The longest initial time is 1.86 × 10¹⁰ s in shell 100.
  The largest ratio of τ to the uniform gas free-fall estimate
  √(3π/(32Gρ)) is 3.83 × 10⁻⁶. This is a local density scale and
  does not include the dark halo or the actual pressure gradient.
* At the 161 clocks with an adjacent saved predecessor, estimate
  the drift of the local equilibrium in the same Eulerian shell.
  The variation column gives the largest τ |Δ log z|/Δt.
  The lag column instead solves B δz = −Δz/Δt and reports the
  largest |δzᵢ|/zᵢ across both species and all shells. The peak
  lag is 3.21 × 10⁻⁵ in shell 99 at step 67. Gaps have no estimate.

These checks concern a linear perturbation and a hypothetical
sustained local drift. They miss transients between samples, transport
of ions from neighbouring shells and rapid illumination changes.
They cannot certify the steady-state assumption for a shock or an
ionization front. Compare to resolved time-dependent chemistry before
using the reduction under those conditions. The limits of the original
rates and the uncertainty in the hot-core EOS still apply.

## Reproduction

Use the [parent commands](../README.md#reproduction), including the
hot replay in `$OUT/proton`. Keep the same archived checkpoint inputs,
pinned initial run `$Y`, `$pin` and assembled series `$a`.

```bash
cloud="$z/kinetic/hydrogen/cloud"
early="$OUT/early"
modes="$OUT/modes"
"${ij[@]}" test/early_hydrogen_inventory.jl "$Y" "$pin" "$a" "$early"
python3 -B test/check_early_hydrogen.py "$Y" "$a" "$early" "$OUT/early.csv"
"${ij[@]}" test/molecular_relaxation.jl "$Y" "$pin" "$a" "$modes"
cmp "$modes/sources.csv" "$early/sources.csv"
cmp "$modes/original.csv" "$early/original.csv"
python3 -B test/check_molecular_relaxation.py "$early" "$OUT/proton/results.csv" "$modes" "$a" "$OUT/relaxation.csv"
cmp "$early/sources.csv" "$cloud/sources.csv"
cmp "$OUT/early.csv" "$cloud/early.csv"
cmp "$OUT/relaxation.csv" "$cloud/relaxation.csv"
gzip -dc "$cloud/modes.csv.gz" | cmp - "$modes/modes.csv"
gzip -dc "$cloud/results.csv.gz" | cmp - "$early/results.csv"
```
