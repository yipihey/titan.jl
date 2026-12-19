# When the linear parcel response becomes large

In the [100-zone pilot](../../../../README.md), the first interior face
transports heat with an implied fractional density contrast larger than
one in magnitude from step 343 through the stop at 377. The same 35
endpoints have a measured central logarithmic heating rate above one
per [sound crossing](../README.md). This coincidence identifies a
regime to investigate. It does not establish which change occurred
first within the step or which caused the other.

## A diagnostic of the existing equations

Use the outward sign convention of Titan 601792e and the parcel
equations in v1 at 6e912d8, docs/POPIII_CONVECTION.md D1–D2.
At a face, let S be the superadiabaticity, δ the thermal expansion
coefficient at constant pressure, w the turbulent speed, ℓ the mixing
length and α its ratio to the effective pressure scale height. Let
a and U be the [velocity scale and loss parameter](../README.md).
With the unit source coefficients of the pilot, define

    θ = (α/2) (S − 2Uw/a)
    D = δ θ
    F = ρ cₚ T w θ
    b = (a² S − 2aUw)/ℓ = g D/4.

Here θ is the fractional temperature excess implied by heat transport
and D is the corresponding first-order density deficit −Δρ/ρ at
constant pressure. Positive D denotes a lighter parcel. The last
equality follows from a² = αℓgδ/8. The term b is the buoyancy
contribution to dw/dt before drag, advection and diffusion. It is
distinct from the material acceleration in the momentum equation.

The linear estimate of the parcel density would be ρ(1 − D).
At D > 1 it becomes negative. At D < −1 the *linear correction*
is larger than the reference density. In both cases the interpretation
as a small perturbation requires scrutiny. Titan does not evolve an
independent parcel density. No negative gas density is inferred.
The scale one is an interpretation guide, never a clamp or timestep
control. A smaller value alone cannot establish validity.

## Observations

| Step | θ | δ | Drive | Loss | D | F (erg cm⁻² s⁻¹) |
|---:|---:|---:|---:|---:|---:|---:|
| 310 | −2.925e−9 | 1,149 | 1.157444 | 1.157447 | −3.359e−6 | −3.989e−5 |
| 338 | −1.793e−5 | 6,262 | 2.316 | 2.428 | −0.1123 | −10.51 |
| 342 | −9.724e−5 | 9,981 | 3.046 | 4.017 | −0.9705 | −165.9 |
| 343 | −1.435e−4 | 11,266 | 3.344 | 4.961 | −1.617 | −325.6 |
| 350 | −8.438e−4 | 21,409 | 5.239 | 23.306 | −18.07 | −8,217 |
| 377 | −5.174e−3 | 67,503 | 15.832 | 365.112 | −349.28 | −599,515 |

Drive and loss are the two dimensionless contributions to D, in
subtraction order. Their magnitudes at this face first exceed one
with w > 0 at step 292. The close cancellation conceals this until
much later. At 377 even a temperature contrast of only 0.52% implies
a very large D because the equilibrium radiation term enters the
[parcel thermodynamics](../../face/README.md). The saved turbulent
speed is 20.23 cm/s. At step 100 the formal D is −2.94 with w = 0
and zero flux. Inspect both quantities before interpreting the ratio.

The [first-face series](face.csv) records every accepted endpoint,
including exact zero and tiny signed speeds. The radius and mixing
length are in cm, density in g/cm³, temperature in K, cₚ in erg/g/K,
accelerations in cm/s², speeds in cm/s and flux in erg/cm²/s. Zone k
identifies its outer face. Across all 99 interior faces there are
52 snapshots with at least one positive speed and |D| ≥ 1 at the
same face. The first is step 1 at face 87, D = 2.17 and flux only
1.24e−7 erg/cm²/s. Positive w is a sign test with no noise threshold.
The peak magnitude for positive speeds is the central result at 377.

### Sensitivity to the heat-flux formula

The [comparison](sensitivity.csv) multiplies each fixed-state first-face
flux by the same pilot factor δ/(ρ cₚ T w). This expresses the fluxes
on a common density contrast scale. It leaves the saved thermodynamic
prefactor fixed, even when a trial changes that input. The rate column
is Δln T times the sound-crossing time divided by accepted dt.

| Flux evaluated on the same 68 snapshots | First step with magnitude ≥ 1 | Count | Value at 377 |
|---|---:|---:|---:|
| Pilot | 343 | 35 | −349.28 |
| [Flux-row opacity](../trial.csv) | 350 | 28 | −31.54 |
| [Harmonic opacity](../pressure.csv) | 342 | 36 | +13.97 |
| [First law](../adiabat_trial.csv) | 343 | 35 | −349.88 |
| [Complex response](../thermal/phase/README.md) | 343 | 35 | −349.88 |
| [Mass width](../geometry/README.md) | 315 | 61 | −336.32 |
| [Efficiency at transported speed](../balance.csv) | 310 | 68 | +15.82 |

The sampled interval begins at 310. A positive final flux from a
different loss formula would still require a large response at this
state. Compare fully evolved solutions before changing the closure.
The relevant checks include whether the large contrasts persist on
refined grids, how the actual radiation energy compares to aT⁴ and
whether the same interior shells supply the central heat.

The [coupled first-law test](early/README.md) finds a large contrast
in the dilute outer cloud as early as step 1. The trial has D above one
at face 83 through step 17. Its enthalpy power was checked against a
full-precision residual replay.

## Near step 290 in independent runs

The [bracketing samples](window.csv) are at or immediately around
136825112325058.11 s. The time offsets in seconds are kept in the
table. No interpolation, restarts or spliced states enter these
measurements. The times differ and the comparison cannot establish
the error at equal elapsed time.

| Run | Steps | Central T (K) | Peak-density zone | Peak T (K) | First w (cm/s) | Driving term |
|---|---|---:|---:|---:|---:|---:|
| Pilot | 290 | 1749.7 | 41 | 702.3 | 20.76 | 0.946 |
| Face opacity | 261–262 | 2540–2574 | 41 | 719–720 | 23.17–23.22 | 1.101–1.107 |
| α_t = 0.01 | 250–251 | 697.7–700.5 | 1 | 698–700 | 0.000930–0.000986 | −0.000446 to −0.000396 |

Peak T here means temperature at maximum density. The first two
cases use α_t = 1. In the third, central density exceeds the
second shell by only about 0.0025%. The checker confirms the
maximum in the Float64 checkpoint as well as the saved profile.
The central convective source in the third case is about 0.0012
erg g⁻¹ s⁻¹ compared with 124 in the pilot. The nominal first-face
speed is more than four orders of magnitude smaller. Test this
sensitivity with more than one resolution and with the
[energy-consistent diffusion stencil](../diffusion/README.md)
before inferring a physical coefficient.

At the later [exact common time](matched/README.md), the two diffusion
choices still give very different central temperatures. The bulk of the
H₂ luminosity difference comes from shells 61–80.

The [density comparison](early/density/README.md) brackets the first
peak-density crossings in all four runs. It separates differences in
collapse timing from differences that persist at similar peak densities.

Both comparison prefixes retain solver, energy, H₂ stage and
diagnostic histories with checkpoint hashes. The [opacity prefix](eddy348/prefix.sha256)
has 349 checkpoints and the [diffusion prefix](alpha273/prefix.sha256)
has 390, including step zero. Their Julia manifests and boundaries
agree byte for byte with the pilot. The bracketing tool verifies the
initial fields read by compare_cloud_states.py and all controls except
the declared diffusion coefficient. Different source revisions still
matter for the opacity experiment. The [late opacity trial](opacity/README.md)
shows strong central heating and outward acceleration even with the
solver's face opacity. It includes a separate compiler replay check.

For these fixed clouds the centre has zero interface superadiabaticity
and the first saved zone contains half the first interior value. The
checker therefore multiplies zone one's stored value by α and by
the mean expansion coefficient of zones one and two. Reconstructed
drive agrees with the full replay within 9.00e−8 relative over 377
pilot steps. The allowance of four Float32 unit roundoffs covers
the stored inputs and arithmetic. The CSV includes this drive, the
sum of the first two speeds recovered from the stored average,
the two individual checkpoint speeds, temperatures and densities
in cgs, and central convective heating in erg g⁻¹ s⁻¹.

## Reproduce and inspect

Use a clean, instantiated checkout of solver 601792e as SOLVER,
the managed pilot as RUN, this directory as HERE and a fresh OUT.
For the bracketing check, FACE_RUN and DIFFUSION_RUN are the
[face-opacity](../README.md#coupled-comparison-protocol) and
[diffusion](../../../../README.md#diffusion-comparison) runs through
at least steps 348 and 273 respectively. Run from the analysis checkout
with Julia 1.12.6, Python 3.12 and h5dump.
The replay verifies every checkpoint digest and compares the
original explorer heat, Mach number, turbulent exchange, pressure
and net acceleration at Float32 precision before writing diagnostics.

```sh
set -e
mkdir "$OUT"
manifest="$HERE/../../../../prefix.sha256"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia -t1 --startup-file=no --compiled-modules=existing -O0 --project="$SOLVER" \
    scripts/cloud_contrast.jl "$RUN" "$manifest" "$OUT/pilot" 1 377
table="$OUT/pilot/contrast.csv"
python3 -B scripts/parcel_profiles.py "$table" "$RUN" 1 377 "$OUT/export" "$manifest" \
    --reference "$HERE/../balance.csv" > "$OUT/verified.txt"
python3 -B test/check_parcel_profiles.py "$RUN" "$table" "$OUT/export"
python3 -B scripts/compare_contrasts.py "$OUT/export/face.csv" "$HERE/.." > "$OUT/sensitivity.csv"
python3 -B scripts/cloud_prefix.py "$FACE_RUN" 348 "$HERE/eddy348"
python3 -B scripts/cloud_prefix.py --at-least "$DIFFUSION_RUN" 273 "$HERE/alpha273"
python3 -B scripts/contrast_window.py "$OUT/export/face.csv" 290 "$RUN" "$FACE_RUN" "$DIFFUSION_RUN" > "$OUT/window.csv"
cmp "$HERE/window.csv" "$OUT/window.csv"
cmp "$HERE/face.csv" "$OUT/export/face.csv"
cmp "$HERE/verified.txt" "$OUT/verified.txt"
cmp "$HERE/sensitivity.csv" "$OUT/sensitivity.csv"
bin/titan explore "$OUT/export" "$RUN"
```

The full contrast table SHA-256 was
`b5a86a66e120503255521447124880377220aaa66a54d1d97f2df4ff349d5317`.
The [checks](verified.txt) use gross driving and cooling terms as
the scale for rounded subtractions. The allowance of 32 machine
epsilons covers two evaluation orders of the same products, divisions
and square root. The largest scaled difference was 9.23e−16 or less.
The six inner faces also matched all overlapping fields in the
earlier balance calculation over steps 310–377.

The saved export packs seven new fields into each of 377 frames.
Every original profile byte and all original scalar values were
retained. The last zone has no adjacent outer shell and its new
values are missing. With Chrome and Playwright, run
`node test/explorer_parcel.cjs URL "$OUT/export"` using the URL of the
replay. The mobile test compares all first-face values of θ, D and
flux, probes the surface, opens the recent-time track and checks
the profile CSV. The original cloud remains at a numerical stop.
