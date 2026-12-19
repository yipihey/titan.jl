# Sensitivity of H₂ transport to the mixing speed

On the [100-shell control](../README.md), at step 194, the central
mixing contribution to dxH₂/dt was +1.5994e−13 s⁻¹. At the same
velocity and composition, removing the smooth onset would give
+2.6296e−13 s⁻¹. The difference is 4.48 times the local chemical
source of +2.3020e−14 s⁻¹. The first face diffusivity changes from
1.2937e10 to 2.1269e10 cm²/s. At step 86 every one of the 80 faces
with positive linear diffusivity was below 10% of that linear value.

The [interior sums](summary.csv) tell a different part of the story.
Weighting absolute changes in the mixing rate by shell mass and dividing
by the same norm of the chemical source gives 1.6062e−6 at step 194.
The largest ratio among the eleven samples is 4.8901e−5 at step 130.
The small mass of the innermost zone limits its influence on this norm.
These are instantaneous sensitivities. They cannot predict the result
of evolving the velocity, chemistry and thermal balance together.

## Definitions and scope

In v2 the coupled species diffusivity is α_D ℓ w_eff / 3. For positive
w the speed is w² / √(w² + (10⁻⁵ c_s)²), otherwise zero. This gives
a continuous first derivative at rest. It also reduces transport away
from rest. At the crossover the speed is w/√2. The comparison keeps
the factor of three and uses max(w, 0). The samples do not justify
the inherited crossover as a physical scale.

In v1 at 6e912d8, julia/TitanResidFast.jl calls tdc_dmix from
julia/TDC.jl with α_D ℓ w. The Population III driver defaults to
α_D = 1, as does this v2 run. The linear comparison isolates smoothing
within v2. Reproducing v1 would also require checking the coefficient
convention. α_t governs a different process, turbulent energy diffusion.

The [rows](interior.csv) cover shells 1 through 99 only. Shell 100
provides the adjacent state at the last interior face. Its own rate
is omitted from all sums. The sound speed, diffusivities and signed
outward tracer fluxes refer to each shell's outer face. The flux is
−4πr²ρD ΔxH₂ / Δr using the adjacent mean density and centre spacing.
Mixing rates are the negative outward flux difference divided by shell
mass, with zero flux at the origin. Chemistry is the local network
rate. These g/s columns refer to the solver's mass times abundance
equation. They do not measure molecular mass flow. The norm of the
difference is computed before summing. No state was advanced or changed.

## Reproduction

Use scripts/cloud_convection.jl at 7246f2d with solver a120310, the
same line tables and Julia 1.12.6 on one thread including BLAS. Choose
a fresh OUT. Run the final commands from this directory.

```sh
set -- 1 86 130 150 165 180 188 194 200 294 342
julia -O2 --compiled-modules=existing --startup-file=no --project="$SOLVER" \
  "$ROOT/scripts/cloud_convection.jl" "$TABLES" "$OUT" "$RUN" "$@"
cut -d, -f1,2,5,22- "$OUT/convection.csv" > "$OUT/interior.csv"
python3 -B summarize.py "$@" < "$OUT/interior.csv" > "$OUT/summary.csv"
cmp interior.csv "$OUT/interior.csv"
cmp summary.csv "$OUT/summary.csv"
```

Each replay used a fresh line workspace and matched the stored H₂
populations exactly, along with ten exported Float32 fields. The first
eight snapshots reproduced all 21 columns of the earlier convection
table byte for byte. With -O0 those eight still matched. Step 200 then
failed the exact population check. An independent fresh transfer found
one difference at level 13 in shell 90, one Float64 spacing (4.039e−28
absolute, 1.195e−16 relative). Steps 194, 294 and 342 had no differences
in the same -O0 check. Keep the original optimization level for exact
replay. No comparison tolerance was added.

## Checking the shared implementation

Revision 8346737 shares the configured convection parameters between
the residual and stage history. The standalone diffusion step still uses
the nonnegative speed directly. The coupled calculation still uses the
smoothed speed. Tests exercise the values, derivatives and a two-zone
transport problem. Neither the crossover nor the defaults changed.

Use the [spectral run](../../../gain/coupled/long/README.md) for
this comparison. Set BEFORE to 601792e and AFTER to 8346737.
Both evaluations used the same 7246f2d diagnostic driver, Julia 1.12.6
and a single thread including BLAS.

```sh
julia -O0 --compiled-modules=existing --startup-file=no --project="$BEFORE" \
  "$ROOT/scripts/cloud_convection.jl" "$TABLES" "$OUT/before" "$SPECTRAL" 1 34 36 41
julia -O0 --compiled-modules=existing --startup-file=no --project="$AFTER" \
  "$ROOT/scripts/cloud_convection.jl" "$TABLES" "$OUT/after" "$SPECTRAL" 1 34 36 41
cmp "$OUT/before/convection.csv" "$OUT/after/convection.csv"
```

The 396 rows matched byte for byte. SHA-256 of either file is
`296c5e8889c62805c6f6dc4c52af2607827a9553faabc39851eb9706882899ad`.
This compares the endpoint operator at fixed inputs.

At 8346737 the smoke checks (272), integration checks (778), managed
workflow checks (31), solver checks (12,309) and production checks
(184) passed with Julia -O0. The production time refinement orders
were 2.07 and 2.10 on the production fixture.
