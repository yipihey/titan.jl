# What cooled the gas in shell 32?

The temperature fell 122.37 K over 26.13 days. The H₂ lines **heated**
the gas slightly. The discrete gravity correction removed 180.03 L☉.
Most of that loss was offset by energy advected into the fixed shell,
compression and kinetic energy redistribution. Those large opposing
terms left a small net cooling rate. The importance of the correction
and its [sensitivity to resolution](../nested/README.md) make the
depth of the cold layer uncertain.

## Energy on the accepted stages

We replayed steps 2185–2199 of Run 104 from checkpoint 2184 with
the [optimized H₂ sweep](../../bins/README.md). At all 15 endpoints
the complete Julia state matched the original. The time, timestep,
error estimate, Newton and GMRES counts and retry decisions matched,
including the rejected proposal at 2197. We saved the intermediate
state, the actual H₂ losses used in each solve and the gas and group
residuals. Independent checks covered all 90 shell stages in shells
31–33 and all 540 associated group rows.

The [gas budget](energy.csv) uses erg, with positive work into the gas.
The table divides sums by the duration of each phase and by
3.828 × 10³³ erg/s. The two phases begin at the saved states 2185
and 2191. They share no step. Values in the table are rounded.

| Mean power in shell 32 (L☉) | Cooling through 2191 | Warming through 2199 |
|---|---:|---:|
| Advection of specific internal energy | +140.764 | +131.295 |
| Gas compression | +25.094 | +28.853 |
| Gravity correction | −180.025 | −188.059 |
| Kinetic terms including stage history | +11.838 | +30.583 |
| Turbulent exchange | +0.002 | +0.004 |
| Radiation groups | −0.040 | +0.002 |
| Held H₂ line term | +0.097 | +0.101 |
| **Net change of specific energy times final shell mass** | **−2.270** | **+2.779** |
| Part associated with temperature | −2.200 | +2.755 |
| Part associated with all other EOS inputs | −0.070 | +0.025 |

The strongest change toward heating was in the kinetic terms.
The gravity correction became more negative during the recovery.
The sum of the kinetic terms includes the time and history terms
(`kinetic`, `history`) as well as the spatial term (`kin_adv`).
The table omits zero terms and a neutrino loss below 10⁻⁴² L☉. The radiation entry uses minus the radiation
storage and transport terms in the combined energy equation.
The H₂ loss already includes local continuum return.

For every step, subtract the initial specific internal energy e₀
times continuity on both implicit stages. The stored change then
measures m₁(e₁−e₀), with m₁ the final shell mass. Use the same e₀
for both face fluxes. Weight the trapezoidal stage by 1+B and the
BDF stage by one, including the respective stage durations. This
accounts for the BDF extrapolation. Across all three shells the
largest absolute reconstruction gap was below 1.1 × 10⁻¹⁴ of gross
energy throughput. The signed combined residual per step was below
1.1 × 10⁻¹³ of gross throughput in magnitude. These are checks of
discrete accounting. They do not bound errors in the physical fluxes.

For the last two rows of the table, evaluate the EOS again after
exchanging only the temperatures of the initial and final states.
Average the temperature contribution at fixed initial and fixed final
values of the other inputs. Allocate the remaining energy change to
those other inputs, which include density, composition and radiation.
The difference between orders in shell 32 was below 0.00057% of the
temperature contribution at every step. These are changes of stored
energy, separate from the individual source terms above.

## Where did the apparent molecular imbalance come from?

Over 44.38 days the [chemical contribution](molecules.csv) to the
fraction x = 2 n(H₂)/n(H nuclei) was +0.40303345 and advection
contributed −0.40285918. The neutral three-body pair accounted for
+0.40303607. The Lyman–Werner contribution was −6.74 × 10⁻¹⁴.
The gas occupies a fixed volume with continual inflow, so these
integrated changes do not describe a single parcel.

The original [endpoint calculation](../README.md) missed 22.93% of
the small net change. The [decomposition](quadrature.csv) closes
that difference using the actual rates in the solver.

| Contribution to Δx | Value |
|---|---:|
| Trapezoids using stored endpoint estimates | +1.3431641 × 10⁻⁴ |
| Replace endpoint estimates with full-precision rates | +1.2408 × 10⁻⁹ |
| Replace trapezoids with implicit stage sampling | +3.9960101 × 10⁻⁵ |
| Apply actual stage mass weights | +9.2866 × 10⁻¹⁰ |
| Molecular equation residual | −2.1472 × 10⁻¹¹ |
| Mass residual and arithmetic remainder | −8.1766 × 10⁻¹⁶ |
| **Observed change** | **+1.7427866 × 10⁻⁴** |

Sampling accounts for about 99.995% of the gap. The long step 2186
alone accounts for about 70% of the sampling difference. This does
not prove that the timestep resolves the thermal history. Comparing
to smaller steps over the same time interval is a separate test.

## Sensitivity of energy advection to molecular binding

A nonlinear slope limiter acts differently on a sum and its parts.
On the same frozen stage, compare the original reconstruction of
specific energy e with reconstructing e + b(x−1) and then subtracting
b(x_face−1). The reference b is X D₀/(2m_H) with X = 0.75 fixed at
the configured primordial value. This is a sensitivity test on the
scale of molecular binding. The EOS and the fluxes used in the actual
solution are unchanged.

We checked the reconstructed energy and molecular fluxes against
the solver before taking this difference. The [alternative](transport.csv)
would have added 0.461 L☉ to the original mean advective heating in the
cooling interval and 0.842 L☉ during recovery. It would add 0.806 L☉
over step 2191 alone, larger than the magnitude of that step's net
−0.504 L☉. Selecting a reconstruction requires coupled convergence
tests. Adding a separate chemical binding source would double count
energy already in the EOS.

## Computational cost

With one Julia thread and one BLAS thread, steps 2186–2197 took
411.1 s in this replay and 481.7 s in the original histories.
The solver performed 1,199 GMRES iterations and 66 H₂ transfers
in both cases. We exclude the warm-up and the final two steps
because of other work during the original run. The comparison
uses different times and diagnostics. The observed 14.7% reduction
is specific to this workload.

## Reproduce

Use the [input commands](../README.md) through the comparison of
`powers.csv`. Keep the new directory w and its pinned input slice.
The replay uses solver B at `90b34bd95d21c8233e516d23824f4ca0f993616b`
with the same Julia 1.12.6 environment, manifest and H₂ tables as Run 104.
The [transfer comparison](../../bins/README.md) describes this build.
Run the following from the verification checkout.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1 PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/upstream/stages
(cd "$d" && shasum -a 256 -c SHA256SUMS)
test "$(git -C "$B" rev-parse HEAD)" = 90b34bd95d21c8233e516d23824f4ca0f993616b
test -z "$(git -C "$B" status --porcelain)"
cmp "$w/input/Manifest.toml" "$B/Manifest.toml"
python3 -B -m unittest test_upstream_stages test_upstream_work test_front_h2
julia --startup-file=no --compiled-modules=existing --project="$B" -O2 -t1 -e '
include("test/shock_transport_window.jl")
observe_lines()
Base.invokelatest(refine_window,ARGS...,2184,2199,34,[1];radiation_budget=true,observe_step=capture)' \
  "$LIT" "$w/input" "$w/window"
julia --startup-file=no --compiled-modules=existing --project="$B" -O2 -t1 \
  test/upstream_stages.jl "$LIT" "$w/input" "$w/window" "$w/sample" 2184 2199 31 33
python3 -B test/check_upstream_stages.py "$w/input" "$w/window" "$w/sample" \
  "$w/powers.csv" "$w/results"
for x in energy molecules quadrature transport; do
  cmp "$w/results/$x.csv" "$d/$x.csv"
done
cut -d, -f1-13 "$w/window/bins-1/steps.csv" > "$w/decisions.csv"
cut -d, -f1-13 "$d/steps.csv" | cmp - "$w/decisions.csv"
```

The [step data](steps.csv) include wall time, allocated bytes and peak
resident memory. These last three columns vary with the host and run.
The first step includes compilation and starts with an empty transfer
cache. The `tr-only` files are intermediate states for analysis. Only the
accepted checkpoints in the managed run are continuation points.

## Explorer verification

The [gas-work chart](../README.md) estimates instantaneous kinetic
transport from the saved profiles. In a phone-width browser, the
maximum relative difference against the 45 BDF endpoint values of
`kin_adv` in shells 31–33 was 0.00105%. The largest difference
against the independent shell 32 reconstruction was 0.000151 L☉.
The test includes profile and single-zone history downloads, refresh,
homologous inflow and expansion, and unresolved face speeds.

To repeat the check, serve Run 104 locally, set URL to its viewer
root and use Node with Playwright and Chromium.

```sh
python3 -B test/gas_work_reference.py "$w/input" "$w/reference.csv" 2185 2199
node test/explorer_gas_work.cjs "$URL" "$w/reference.csv" "$w/powers.csv" "$w/sample/gas.csv"
node test/explorer_hover.cjs "$URL"
```

The local supplement `stages-2199.tar.xz` contains window, sample
and results. It occupies 5,382,852 bytes with SHA-256
`af78f1a1560a177ad1ed6ca777ee110bbeee7ad1d39208b643e5133442a12c6b`.
Every member was checked against the original file. The inputs and
commands above suffice to reproduce the study without the archive.
