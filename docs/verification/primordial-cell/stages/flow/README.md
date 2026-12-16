# Molecular ions in a transported cloud

**At the gas energy of Run 69 the central pressure falls by 3.96%
at step 303 when the gas can store H⁻ and H₂⁺.** Replacing only
the gas pressure difference in the first interior momentum equation
gives inward acceleration at all eleven sampled clocks. In the
original calculation the acceleration was outward through 300.
This test cannot predict whether the cloud will reverse its motion
once the mass fluxes respond.

The [moving-shell follow-up](../dynamics/README.md) evolves those
velocities and measures the response to nonlocal H₂ line exchange.

![Effect of changing the central pressure gradient](results/acceleration.svg)

## Controlled comparisons

Start from the [Run 69](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md)
reference checkpoint at 292. Carry the 12 concentrations through
all 100 fixed spherical shells over the next 13,728.33 s. Keep the
inner edge at r = 0. Derive the net outward mass crossing each face
from the *decrease* in the corresponding enclosed mass. The inner
flux is exactly zero. Gas flows out through the innermost 11 faces
at first, and 12 after the transition. Farther out the gas flows
inward. Hold the incoming outer reservoir at its initial composition
and specific energy. Set the two missing ions to zero once at the
start, including in that reservoir. Unlike the [separate cell
tests](../hd/README.md), all later steps remember the two ions.

Both experiments prescribe the recorded radiation field, interpolated
linearly in time, and divide each integrated mass flux equally between
substeps. Use implicit first-order donor transport on the net flow.
This cannot resolve transport in opposite directions inside a saved
interval. No turbulent mixing, nuclear evolution or new reactions
are included. The gas is allowed to relax from an inconsistent
initial chemical state. The two energy treatments give a measure
of sensitivity to the missing feedback.

* **Transport and pressure work.** Evolve the specific gas energy
  using advected energy and compression or expansion work. There is
  no radiative heating or cooling in this balance. Photoreactions
  see the supplied spectrum. At 303 the [central pressure](results/forces.csv)
  is 96.19% of the original. The pressure substitution changes
  the acceleration from −0.900 to −4.339 cm s⁻².
* **Same gas energy.** Independently evaluate the gas energy of
  each original checkpoint and prescribe it, interpolating between
  consecutive values on finer grids in time. This replaces the entire
  energy equation. It is a comparison at nearly identical densities
  and the original specific gas energies. The [pressure ratio](results/fixed.csv)
  at 303 is 96.04%, giving −3.684 cm s⁻². H₂⁺ holds 21.44% of the
  central H nuclei. In shell 14 the H₂ fraction is 0.010974 compared
  with the original 0.010990. At fixed energy the centre remains
  sensitive to ion storage even when the H₂ front changes little.

All accelerations above are instantaneous substitutions with the
original face area, dual mass, gravity and other forces. Each
experiment uses the finite inventory chemistry, including the
positive hydrogen balance. Neither isolates just one reaction.
The [partition function uncertainty](../../dissolution/README.md),
high-temperature extrapolation of rates and initial absence of
ion histories still apply. These comparisons neither restart the
production solution nor supply an accepted continuation for it.

## Numerical checks

The [refinement table](results/refinement.csv) compares all shells
and all eleven matched endpoint times with the next coarser level
in the pressure work run. Relative errors use the finer answer.
Molecular fractions count H nuclei. The electron fraction is per
H nucleus.

| Parts per interval | Peak relative temperature difference | Peak relative pressure difference | Peak absolute H₂ fraction difference |
|---:|---:|---:|---:|
| 2 | 0.001582 | 0.001822 | 0.001418 |
| 4 | 0.000802 | 0.000924 | 0.000718 |
| 8 | 0.000404 | 0.000465 | 0.000361 |
| 16 | 0.000203 | 0.000233 | 0.000181 |

The largest temperature and pressure differences are in shell 14,
the largest H₂ difference in 15. All occur at 303. The decrease is
consistent with first-order time integration. It says nothing about
spatial resolution or accuracy within the first stiff relaxation.
[Selected shells](results/samples.csv) include the centre and front.
The out column is the signed mass in grams across the outer face
in the final substep. Temperature is in K, density in g cm⁻³ and
pressure in dyn cm⁻².

The [conservation checks](results/summary.csv) cover 34,100 shell
updates across five resolutions, plus a separate control. Rebuild
signed mass, elemental fluxes, gas energy flux and pressure work at
each face from the saved states. The largest shell energy imbalance
is 1.65 × 10⁻¹⁴ of the initial hydrogen thermal energy in that
substep. The largest global imbalance is below 3.89 × 10⁻¹⁶ on the
corresponding scale. The [independent reaction sums](results/charges.csv)
recompute H⁻, H₂⁺, H₂, proton and electron balances including
transport, forming reverse products at 256-bit precision. The largest
defect normalized by gross rates and storage is 1.41 × 10⁻¹⁴ or
less. The coefficients themselves are evaluated in Float64. The
checks do not validate the physical rates.

Caching across iterations of the shielding columns reduces shell
solves from 3,300 to 2,619 over eleven intervals. All stored states
match byte for byte. Iterations and adjacent-coordinate improvements
count only the successful attempt in a retried solve. The full
pressure-work series including the control, compilation and output
took 114.63 s on one thread with peak RSS 1.46 GB. The equal-energy
comparison took 83.01 s with peak RSS 1.49 GB. Timings are single
observations on a shared machine.

The [material checkpoint](checkpoint-295/latest.toml) saves the
four-part pressure-work case at 295. It includes the two ions and
elemental reservoirs in every shell and identifies the energy
convention, driver, solver, Julia runtime and all twelve inputs.
A fresh Julia process resumed at 296 and reproduced both tables
byte for byte through 303, including the change in transport
direction at face 12. This is a restart of the prescribed-flow
experiment only. It still depends on the original forcing files.

## Failures that determined the method

* The original gas energy includes the large binding energy of
  neutral hydrogen. In the cold envelope a single Float64 spacing
  can exceed the 64 machine-epsilon thermal tolerance. The first
  attempt stalled at 3.62 × 10⁻¹⁴. Subtract the same energy per
  H or D nucleus in each species before summation. The reference
  moves with the elemental fluxes. The new tests check pressures
  and derivatives with both conventions.
* The two-part replay stalled at a scaled H₂ defect of
  1.422 × 10⁻¹⁴ in shell 14 at 297. When the damped update rounds
  away, check neighbouring representable coordinates for a strictly
  smaller full residual. Preserve the original tolerance.
* In shell 69, the first quarter step ended with a charge imbalance
  of 63.5 machine epsilons. Mixing for the next stage exceeded the
  64-epsilon input requirement. The transport solve now reserves
  half of this allowance for subsequent mixing by tightening only
  its four conservation constraints.

## Reproduction

From the verification checkout with Julia 1.12.6, use fresh output
paths. The first command checks the archived data. The second also
regenerates the experiments using the molecular inventory checkout
IV at `f47e5448d48c562a9ccfd15d94dce40ea933b7ed` with the
[pinned Julia manifest](../../../abn02-manifest.toml) installed as
`Manifest.toml` in that checkout. See
`docs/REACTING_FLOW.md` there for the discrete equations.

```bash
bash test/verify_ion_flow.sh "$OUT/archive"
bash test/verify_ion_flow.sh "$OUT/regenerated" "$IV"
```

In the IV checkout the ordinary smoke checks passed, along with
63 workflow, 12,613 solver and 518 production checks. To avoid
waiting on another project's Julia precompilation, the latter
three test files ran directly with the settings below. They cover
the default solver. The additional flow tests and archive comparisons
exercise the experimental path.

```bash
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for name in test_experiment test_v2_perf_improvements test_production_gates
do
    julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. "test/$name.jl"
done
```
