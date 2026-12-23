# Coupled H and D response to the exchange discrepancy

## What changes at the dissociation front?

Solve H⁺, H₂, D⁺ and HD together, including the neutral complements,
electron contribution from those ions, molecular intermediates, three-body
terms and irradiation. Compare the [two proposed directions of balance](atoms.md)
as separate sensitivity tests. A change to either reverse rate affects
both reactants and products. No production rate or run is changed.

In 42 shell-stage samples of Run 106 step 638 and Run 107 step 636,
the largest change in the H₂ fraction was 6.4 parts per million relative.
HD was more sensitive. The ranges below are relative changes at the
reaction evaluation point across both grids and all subdivisions.

| Trial | H₂ | HD | D⁺ |
|---|---:|---:|---:|
| Tabulated charge transfer | −0.21 to −0.17 ppm | −0.36 to −0.34% | −1.80 to −1.75% |
| Change neutral reverse rate | +2.29 to +2.54 ppm | −13.8 to −13.3% | +0.46 to +0.51% |
| Change ionic reverse rate | −6.4 to −6.3 ppm | +34.4 to +36.7% | −1.65 to −1.57% |

The molecular IR term in these runs contains HD. The explicit H₂ solver
handles H₂ separately. In each trial Titan's molecular IR term matches
its independently called HD cooling function exactly. Net exchange
is at most 4.45e−16 of gross HD emission because the prescribed IR field
is so close to the local Planck field. The net sign is unresolved there.
The change in gross emission also changes absorption. No claim about
emergent luminosity follows from the near cancellation in these shells.

## Cooler controls

At two earlier central endpoints the HD net loss is resolved. The
[bound-level reference](../../exchange/spectrum.md) uses independent
HD levels, the RACPPK H₂ sum and consistent spin weights. Apply that
dilute reference only in the cooler controls. At 110 K the ionic
path is close to the reference and the neutral fit is far away.
Forcing agreement with the latter gives a particularly large perturbation.

| Run 106 step | Temperature | Original HD loss (erg cm⁻³ s⁻¹) | Neutral trial | Ionic trial | Bound trial |
|---|---:|---:|---:|---:|---:|
| 166 | 110.33 K | 2.851e−21 | +0.00081% | −61.0% | −0.126% |
| 438 | 2,026.20 K | 1.236e−7 | −4.12% | +2.4e−8% | −3.28% |

The percentages concern HD alone. The calculations prescribe the
radiation field, temperature, mass, fluxes, shielding, helium, metal
electrons and effective atomic coefficients. Each substep starts from
its archived initial composition. Only the two stages within it share
the perturbed chemical history. An abrupt change to stiff rates can
introduce a transient. No thermal or dynamical feedback, integrated
cooling change or long-term trajectory has been inferred.

## Numerical and physical controls

* fit keeps all archived rate formulas. At the captured stage inputs,
  all four binary64 rates must match the residual workspace exactly.
  When solved again at high precision in the dense samples, all four
  reaction-point shifts from the archived states are below 1e−15
  absolute. The first stage uses θ = 1/2 and the final stage θ = 1.
* table uses [Savin's two columns](../../exchange/charge.md) only inside
  their local bracket. It retains both HD reverse rates.
* neutral changes k55 alone so k54/k55 equals (k50/k51)(k52/k53).
  Ionic changes k53 alone to impose the opposite direction of agreement.
* bound changes both k53 and k55 so each path gives the same independent
  dilute quotient. The three-body and atomic coefficients remain as
  archived. This trial cannot establish full thermodynamic consistency.
* Each nonlinear solve uses a centered numerical Jacobian with relative
  spacing ε^(1/3) at the working precision. Reject a failed solve after
  12 corrections or a nonphysical composition. Each residual must be
  smaller than binary64 epsilon times its own chemical increment in
  magnitude. Repeating at 192 and 256 bits gives the same binary64
  stage fractions and increments. The [charge equation](ions.md) checks
  the combined ion abundance using the solved H₂ and HD reservoirs.
  The tests also reconstruct mass storage, BDF history and net IR loss.

## Reproduction and units

Use [the archived environments](increment.md) and the verified HD
directory described in the [spectral check](../../exchange/spectrum.md).
From the audit root in zsh, with fresh output paths, run

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for grid in coarse fine early166 early438; do
    src="$SRCF"
    run="$F"
    bins=(1 2 4)
    extra=()
    case "$grid" in
        coarse) step=638 ;;
        fine) src="$SRCJ"; run="$J"; step=636 ;;
        early*) step=${grid#early}; bins=(1); extra=("$HD") ;;
    esac
    julia --project="$src" --startup-file=no --compiled-modules=existing -t1 scripts/graded_bath.jl "$LIT" "$run" "$OUT/$grid" "$step" "${bins[@]}"
    julia --project="$src" --startup-file=no --compiled-modules=existing -t1 scripts/graded_response.jl "$LIT" "$OUT/$grid/bath.csv" "$OUT/$grid-result" "${extra[@]}"
done
python3 -B test/test_graded_response.py
```

The second command also works from the archived bath.csv without a
hydrodynamic replay. Use the matching archived project. The files are
under coarse, fine, early166 and early438. The group energies E1–E6
are in erg cm⁻³, b1–b6 are Planck fractions, ne_I is in cm⁻³ and
N_H2_col in cm⁻². The stage time h is in seconds, masses in g, flux
in g s⁻¹ and dx in s⁻¹. Species indices 1, 2, 5, 6 denote H⁺, H₂, D⁺
and HD. H₂ counts hydrogen nuclei and HD counts deuterium nuclei.
In response.csv, x is the solved stage endpoint, delta its change
from the original multiplied by θ, q the chemical increment per new
shell mass and err the largest absolute increment residual. In ir.csv,
emission and net loss are in erg cm⁻³ s⁻¹, absorption is in cm⁻¹.
The 256-bit charge_error is an absolute fraction per H nucleus.
Ratios in the cooler cases are dimensionless.
