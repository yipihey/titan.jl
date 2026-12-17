# Separating LW continuum stiffness from molecular dissociation

[Endpoint comparisons](results.csv) · [Full zone data](absorption.tar.xz) · [v1 slab benchmark](slab.csv)

In the original Run 92, temperature exceeds the documented shielding
range after step 193. The [last 65 samples](../README.md) therefore
test implementation behavior only. The early interval, steps 172–193,
stays in range. Both use solver `3895325d735670db142475bf27c3ce3c587420d8`.

## What is absorbing the energy?

Recompute all 101 shells at each of 87 endpoints, then repeat on copies
with group 3 energy and flux increased by one part per million. The
opacity components sum to the solver energy mean within 4.43e-16 of
their absolute sum. This check uses the same atomic populations and
cross sections. It independently accumulates the opacity contributions
and cannot validate the input cross sections. The energy mean excludes
coherent scattering. H⁻ absorption and the dissolved-level term return
zero in this band in these samples. In particular, the H⁻ bound-free
fit in AtomicData.jl ends below 11.2 eV.

The table uses shell 1, the location of maximum heating sensitivity
on these steps. Opacities are in cm² g⁻¹. Fractions are shares of the
net energy mean. The remaining absorption comes from helium.

| Step | T (K) | κ | H I bound-free | Ion free-free | Absorption time (s) | Step (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 192 | 8,303 | 0.369 | 99.78% | 0.22% | 1.26e-7 | 24,230 |
| 193 | 9,908 | 3.81 | 99.37% | 0.63% | 7.98e-9 | 29,077 |
| 395 | 26,214 | 4,562 | 53.63% | 46.07% | 4.93e-13 | 134 |

## A maintained error and an initial perturbation

Let x = c ρ κ Δt and u = δE/(ρ cₛ²), with cₛ² = (5/3)P/ρ as in
the [source diagnostic](../../../../../lw/README.md). Holding a
radiation error fixed for a full step, with fixed coefficients, changes
the dimensionless heating by ux. In a homogeneous parcel with only
absorption responding, dδE/dt = −c ρ κ δE. Its integrated heating change
is u(1 − exp(−x)). The latter cannot exceed the initial energy excess
in magnitude. It is an isolated source test. Transport, fresh emission,
radiation work and the gas response can all change this result.

| Step | Re-evaluated sources, all groups held | Group 3 held, fixed coefficients | Group 3 free to relax, fixed coefficients |
| --- | ---: | ---: | ---: |
| 193 | 1.818e-4 | 1.818e-4 | 4.99e-17 |
| 395 | 2.345 | 2.345 | 8.66e-15 |

The first column sums absolute group responses after perturbing only
group 3, evaluating rates at the perturbed field throughout the step.
The second and third use the unperturbed absorption coefficient.
The first two diagnose the risk of leaving an exchange residual
unbalanced. They overstate the effect of a transient local field error
in this stiff limit. Neither case bounds the coupled integration error.
Check the gas and radiation energy residuals separately before spending
less effort on the radiation field.

## Missing molecular radiation term

The v2 chemistry path in `src/kinetics/PrimordialNet.jl` uses group 3
for a forward H₂ destruction rate and its inverse. The column in
`src/hydro/ZoneResponse.jl` includes the entire local shell and all
exterior shells. The radiation exchange in `src/hydro/ResidualAssembly.jl`
uses continuum absorption, emission and line power. The group 3
molecular dissociation reaction has no corresponding photon removal
or fluorescence redistribution term there. Its thermal effect via
composition remains. The explicit H₂ cooling lines have a separate
transfer calculation. The decomposition above distinguishes the
continuum exchange from that missing molecular photon budget.

As a scale, multiply one 11.2 eV photon by the forward reaction count
at fixed endpoint conditions over Δt and divide by ρ cₛ². The maximum
is 1.66e-10 or less in the early interval and 1.51e-9 or less in the
late interval. This uses only the band edge and counts one photon per
forward event. It excludes other absorptions that do not dissociate
H₂. The CSV also gives the same normalization applied to the absolute
net reaction count. Neither quantity represents gas heating or a
bound on fluorescence, molecular feedback or future stellar UV.

## Recovered v1 limit

At v1 revision `6e912d821a57dcdf751f46f9b99cae12d3b5d587`,
`julia/MGOpac.jl` supplies the shielding primitive and energy split.
`julia/MGRad.jl` applies the extinction and redistribution. The
original implementation applies to starlight outside a photosphere,
integrates the column outward and uses a velocity-gradient limit.
A one-sided stellar column cannot represent all the directions in
the present cloud. Simply adding a sink while retaining the current
rate would also miss the correction for attenuation already contained
in the transported field.

The test loads the two original scalar functions from a digest-checked
Git object. It compares the shielding factor to v2 and uses the v2
band edges. For a static slab with flat incident band spectrum,
J(N) is the remaining integral of the shielding factor f from N to
infinity. The exact transmission is J(N)/J(0). Integrate optical depth
using σ = f/J at each cell midpoint and use the cell-averaged attenuated
flux times f J(0)/J for the rate. This tests the scalar closure in
isolation, without reproducing the full v1 transport discretization.

At 1,000 K and 1e24 cm⁻², transmission is 0.0329065 on 512 cells
against 0.0328908 analytically. All nine cases improve under four
successive doublings. The recovered model consumes 59.618 eV per
dissociation at 1,000 K, assigning 4.88 eV to gas including binding
and the rest to fluorescence. This is an internal accounting test.
A coupled implementation still needs a consistent source geometry,
inverse reaction and thermal equilibrium check, and a test of the
emergent spectrum and chemistry against independent transport.

## Reproduction

Restore [the earlier slice](../../../../README.md) and
[control endpoint archive](../README.md), including the corresponding
verified pair probes. Use the pinned solver C, table directory LIT,
Python path and thread limits given there. Run in the verification
checkout. A local Git object for the v1 revision is required.

```bash
d=docs/verification/pressure-precision/exchange/surface/heat/closure/control/absorption
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xf "$d/absorption.tar.xz" -C "$work"
python3 -B -m unittest test_lw_absorption
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O0 \
    test/v1_lw_slab.jl | cmp - "$d/slab.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
    test/lw_absorption.jl "$LIT" "$work/new-bands" "$work/surface" 172 193 "$work/control-end" 331 395
for input in absorption new-bands; do
    python3 -B test/check_lw_absorption.py "$work/$input" "$work/surfaceprobe" "$work/end-probe" | cmp - "$d/results.csv"
done
```
