# Central heating in the continued z = 19 cloud

[Run 46](../README.md) continued from the early 255-step interval.
This is the 100-shell z = 19 experiment. The [red startup
wave](../../../../red/density/space/wave/README.md) occurs in separate
experiments. The regular inner edge is r = 0. The first outer face
lies at 2.0871e9 cm. No correction was made to any saved state.

**This trajectory fails the small-perturbation assumption used in the
convective heat flux.** The first-face linear density response reaches
order unity even though the temperature perturbation stays small. Heating
is concentrated in a very small mass. A global energy check cannot
establish accuracy there. Step 333 is a diagnostic endpoint chosen to
include the first saved crossing of |Δρ/ρ| = 1 on this face in steps
256–333. This does not establish validity up to the crossing.

## Local gas budget

At 4,346,100.344 yr the last interval here is 2.05131 s, 0.000933 of
a central acoustic crossing. T₁ rises by 407 K to 8,067 K while T₂ is
2,571 K. The first shell contains 5.788e12 g at 1.520e−16 g/cm³.
The first moving face travels outward at 0.379 km/s. Pressure gives it
+294.55 cm/s² and gravity −8.87e−14 cm/s². Radial velocity divided
by radius differs by 70% between the first two moving faces. These
values describe a strongly nonuniform central flow.

| Specific energy contribution at step 333 | erg g⁻¹ s⁻¹ |
|---|---:|
| Convective enthalpy convergence | +2.68116e10 |
| Pressure work | −2.94488e7 |
| Radiation exchange including atomic lines and HD | −1.16528e8 |
| Explicit H₂ lines | −0.8044 |
| Turbulent exchange | −0.1058 |
| Remaining terms by subtraction | +9.754e3 |
| Total instantaneous rate | +2.66657e10 |

These [endpoint rates](energy.csv) are instantaneous. The measured
change in specific internal energy divided by the accepted interval
is +1.99977e10 erg g⁻¹ s⁻¹. Endpoints alone cannot recover the
time-integrated budget. See [flow](flow.csv) for changes from each
preceding checkpoint. The central temperature exceeds its neighbour
at all 78 samples. The tiny interval and local heating warrant scrutiny
even with a small global residual.

## Why the flux turns so strongly inward

Use the [v1 loss relation](../../../../parcel-history/README.md)
with the original unit coefficients and α = 1.5. At a face with
positive g write κ for the parcel opacity, ℓ for mixing length,
τ = κρℓ, δ for the thermal expansion coefficient and S for the
superadiabatic driving term. Eliminating Titan's velocity scale and
loss coefficient gives

    F_drive = (α/2) ρ c_P T w S
    F_loss = 32 σ_SB T⁴ τ w² / [g δ ℓ (1 + τ²/3)]
    F_conv = F_drive − F_loss

The explicit c_P cancels from the loss. Its inverse dependence on g
holds at fixed other inputs. The local speed and opacity can also vary.
At step 333, w = 54.44 cm/s and τ = 8.50e−11. The two terms are
+2,135.57 and −4,970.64 erg cm⁻² s⁻¹, giving −1.552e23 erg/s across
the first face. No heat flux crosses the origin. The same formula
reproduces all 78 first-face fluxes to within 3.1e−16 of the sum of
term magnitudes. Independently reconstructing powers on both sides
of all 7,722 faces from exported shell luminosities and heating rates
gives differences within 0.462 of the Float32 rounding allowance.
2,928 samples lack a resolved enthalpy contrast, including faces at
rest. The [first-face values](power.csv) are resolved throughout.

The evolved radiation energy averaged across this face is 2.994e−6
erg/cm³. Averaging aT⁴ at the two gas temperatures gives 16.189
erg/cm³. Titan uses evolved radiation stress in the ambient gradient
and equilibrium radiation terms in the parcel derivatives. The
first-face δ is 265,235. The formal temperature perturbation is only
−5.58e−6 in fractional units, but its implied density deficit
−Δρ/ρ = δ ΔT/T is −1.480. A first-order expansion can no longer
be trusted. This is distinct from a negative parcel temperature.

The [response check](response.csv) solves the constant-pressure
linearized equations directly at high precision using the same rate
derivatives. Across 234 zone samples, c_P and δ agree with Titan to
relative errors below 7e−16 for the original calculation and 2.7e−13
when omitting explicit radiation terms. This checks the linear algebra
given the derivatives. It cannot establish the underlying closure.

In the [offline comparison](faces.csv), keep the evolved ambient
stress, radiation-dependent rates, state, parcel frequency and speed.
Omitting only explicit equilibrium radiation from the derivatives
lowers the face c_P by a factor 1.62e11 and δ to 0.923. The net
inward power **increases** by a factor 503,607. Separately using the
v1 common turnover frequency gives nearly the original final power.
Neither sensitivity is a coupled evolution. Switching just the heat
capacity or clipping the flux would leave the physical question open.

The independent [time-dependent infrared check](../../../../red/density/settling/rays/README.md)
extends to step 331 here. The first 255 baseline records match the
earlier calculation exactly. The [additional records](ir.csv) and
[controls](ir-audit.csv) show shell 2 at 62.79 times the offline
energy by step 331. The largest change on refining rays and time
together is 5.39e−7 of the incident bath over this extension.
Gas feedback and velocity terms are still absent. This finding and
the convection failure may interact. Neither explains the full
evolution independently.

## Reproduce

Use the original CLOUD directory and TABLES from the [CIA
recipe](../README.md). Set SOLVER to a clean checkout of
`1fbb2d22d4c6475b43a7cd241910acda84b4363d`. Run the analysis from this
repository. The [manifest](fit/prefix.sha256) binds the configuration,
boundary, dependencies, provenance and 334 checkpoints. The IR
comparison uses a shorter prefix of the same inputs.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/h2/exchange/cia/centre
out=$(mktemp -d)
run_julia() {
  julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER" "$@"
}
python3 -B scripts/cloud_prefix.py "$CLOUD" 333 "$p/fit"
python3 -B scripts/cloud_acoustics.py "$CLOUD" 256 333 --central-flow | cmp - "$p/flow.csv"
run_julia -O0 -e '
include("scripts/cloud_contrast.jl")
include("scripts/replay_tables.jl")
tables,root,manifest,out=ARGS
replay_tables(tables,root)
contrast_history(root,manifest,out,256,333;pressure=true,ambient=true,shells=3)' \
  "$TABLES" "$CLOUD" "$p/fit/prefix.sha256" "$out/details"
python3 -B test/check_cloud_enthalpy.py "$CLOUD" "$out/details/contrast.csv" \
  333 1 --first 256 | cmp - "$p/power.csv"
run_julia -O0 -e '
include("scripts/cloud_shell.jl")
include("scripts/replay_tables.jl")
tables,root,manifest,out=ARGS
replay_tables(tables,root)
inspect_shell(root,manifest,out,256,333,2)' \
  "$TABLES" "$CLOUD" "$p/fit/prefix.sha256" "$out/stress"
cmp "$out/details/energy.csv" "$p/energy.csv"
for file in energy faces response
do
  cmp "$out/stress/$file.csv" "$p/$file.csv"
done
python3 -B scripts/cloud_prefix.py "$CLOUD" 331 "$out/pin" --extend
run_julia -O0 scripts/cloud_ir_medium.jl "$TABLES" "$CLOUD" \
  "$out/pin/prefix.sha256" "$out/medium" 331
run_julia -O2 scripts/cloud_ir_history.jl "$out/medium/medium.csv" "$out/replay"
head -256 "$out/replay/base.csv" | cmp - docs/verification/red/density/settling/rays/z19.csv
awk 'NR==1 || NR>256' "$out/replay/base.csv" | cmp - "$p/ir.csv"
python3 -B scripts/cloud_ir_audit.py "$out/replay" "$out/pin" |
  awk 'NR==1 || NR>256' | cmp - "$p/ir-audit.csv"
python3 -B -m unittest discover -s test -p 'test_cloud_centre_response.py'
```
