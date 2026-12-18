# Which radiation has reached the edge of Run 100?

**Keep the incident CMB. Resolve travel through the outer shells.**
At step 1021 the signed outgoing IR signal is dominated by emission
from the earlier collapse. A calculation along rays through the saved
history gives 1.2963 × 10⁻⁸ erg cm⁻² s⁻¹. The [coupled endpoint](../../../background/README.md)
gives 1.4602 × 10⁻⁸ in the same units. We can reproduce most of this
difference with the radiation sweep alone. All comparisons below
keep the same 54.5 K background. These are diagnostic calculations.
No saved state or live solver has been changed.

The [follow-up](memory/README.md) tests two spatial moments per ray
segment and the existing characteristic transport on the same history.
It isolates an early response caused by merging illuminated intervals.

[Shell contributions](shells.csv) · [Surface flux](escape.csv) ·
[Sweeps](sweep.csv) · [Differences](differences.csv) ·
[Source history](history.csv.xz) · [Checkpoint hashes](prefix.sha256) ·
[Checksums](inputs.sha256)

## Where did the light come from?

Follow the rays backward from the surface at step 1021. The initial
protostar flag was 11.11 days earlier. A radial ray takes 283.46 years
to get here from the centre. Even the **outermost shell** takes about
64.5 years to cross radially. The [stationary result](../README.md)
of 8.0317 × 10⁻⁷ assumes the present sources have had time to fill
the sphere. The transient signal is about 62 times smaller.

* Shells 53–60 supply 69.2% of the **net** IR flux in the reconstruction.
  Their outer radii span 1.10 × 10¹⁵ to 6.73 × 10¹⁵ cm. Both legs of
  their rays sample the cloud between steps 310 and 311, when the
  centre was at 913–922 K.
* The contribution through shell 32 is 1.62 × 10⁻¹⁶ erg cm⁻² s⁻¹.
  In the stationary calculation it would be 1.81 × 10⁻⁷.
* The incident hemisphere contributes a gross 500.26 erg cm⁻² s⁻¹.
  Most of that intensity passes back out. A uniform temperature or
  energy floor cannot represent attenuation or the time delay.

These are contributions of the signed source on the path to the
observer. That source already includes scattering, work and the
subtraction of background absorption. The decomposition does not
trace the original creation of every photon. It also cannot establish
causal propagation in the separately solved steady H₂ lines.

## How the reconstruction works

Use 141 snapshots at steps 288–360, then every fourth step through
576, every 32nd through 992 and finally 1021. Check each digest and
two-part clock against the [surface survey](../../../background/README.md).
Recompute the coefficients of the formal IR equation on these states
as in the [fixed medium test](../README.md). Use the stored radii,
extinction χ in cm⁻¹ and signed source q in erg cm⁻⁴. For excess
intensity D = 4πI/c − B the incident D vanishes. At distance s
back along the ray use time t − s/c. Each element contributes
q(s) exp(−∫₀ˢ χ dx) ds. The history covers more than the full
diameter, so the initial intensity does not enter this integral.

Split the path at every shell and clock boundary. Integrate a linear
source with the mean extinction on each interval. All sampled q here
are nonnegative. Replacing χ locally by the larger or smaller endpoint
therefore bounds the effect of linear extinction interpolation.
The two fluxes differ by 6.7 × 10⁻¹¹ of the result. These bounds
hold on the sampled rays for the interpolated history only.

For a projected annulus [a,b] integrate in t with impact parameter
squared b² − (b² − a²)t². Use the projected area weight
c(b² − a²)t/(2R²) dt. Orders 16 and 32 agree to about 10⁻¹⁵
relative. Using one volume-averaged path per annulus instead changes
the result by 1.26 × 10⁻⁷ fractionally. The controls cover an analytic
time ramp, a pulse visible only near the edge, and the independent
stationary result. Keeping every other snapshot changes the linear
result by 0.17%. Holding the earlier or later source and extinction
for the whole interval gives 1.247 or 1.306 × 10⁻⁸ respectively.
Those are sensitivity tests, not bounds on the coupled solution.

## What accounts for the discrepancy?

Use the same source and extinction history in Titan's reconstructed
formal sweep, starting with zero excess at step 288. The exact solution
forgets that initial condition. Numerical memory can persist. Use
TR-BDF2 with linearly interpolated coefficients at the TR midpoint
and BDF endpoint. No adjustments to match the moment equations enter.
For each radial shell of width Δr, divide each of its half chords into
ceil(p Δr / max Δr) equal pieces. This preserves the physical mesh,
the angular quadrature and the total path length.

| p | Half paths per direction | One step per interval, flux × 10⁸ | Relative excess | Four steps, relative excess |
|---:|---:|---:|---:|---:|
| 1 | 5,151 | 1.45888 | 12.55% | 12.50% |
| 4 | 6,243 | 1.35300 | 4.38% | 4.40% |
| 16 | 11,154 | 1.31058 | 1.10% | 1.30% |
| 64 | 31,501 | 1.29917 | 0.23% | 0.30% |

At p = 1 the one-step replay is within 0.091% of the coupled flux.
Turning off q in shells 1–90 after step 360 cannot affect this endpoint
physically. It changes the coarse flux by 4.1 × 10⁻⁷ of the reference,
far too little to explain the observed discrepancy. The travel time
distribution of the earlier signal matters. The sixfold storage
increase at p = 64 and the absence of a coupled conservation and
restart test argue against adopting that setting in production.

## How does the near-core sweep handle time variation?

[Harmonic sweeps](transfer.csv) · [Response errors](errors.csv) ·
[Angular references](reference.csv) · [Uniform spheres](uniform.csv)

Keep the step 1021 extinctions through shell 32, with R = 4.8514 × 10¹² cm
at face 33. The incident perturbation is zero. Set the equilibrium
source to χB, then modulate it by 1/16 in shell 30 or 32. Report complex
flux in units c(B/16)/4. This is an isolated linear response test with
prescribed sources. It does not estimate the amplitude or frequency
of genuine oscillations in the coupled gas.

Solve for the discrete periodic state directly. For each segment use
the linear responses to incident intensity, history and emission. With
phase lag l = exp(−2πi/N) and endpoint z the old value is lz. Given
the TR midpoint m, the TR endpoint is 2m − lz. Use the average of the
prescribed source at the start and TR endpoint, then the source at
the BDF endpoint. The two equations for m and z determine both
outgoing intensities and hence the incident values downstream.
Check real and imaginary parts using the unmodified Julia sweep.
Across 270 cases the maximum normalized discrepancy is 1.12 × 10⁻¹⁵
or less. The minimum checked total mean exceeds 0.953 B.

The analytic transport equation replaces χ by χ + iω/c for the
harmonic intensity. Integrate both legs of the source shell, attenuate
through every intervening layer and integrate over the projected disk.
Compare orders 64 and 128 and check nine uniform spheres. The angular
reference also includes the exact harmonic response on Titan's
finite set of mean chords. For shell 30 at 2,048 steps per period,
the following are absolute complex differences divided by reference
amplitude. The pieces column applies to shells 30–32 only.

| Annuli per shell | Pieces | Period R/c | Period 4R/c | Period 64R/c |
|---:|---:|---:|---:|---:|
| 1 | 1 | 119.81% | 30.73% | 1.85% |
| 16 | 1 | 120.38% | 30.94% | 1.78% |
| 16 | 16 | 16.35% | 2.60% | 0.048% |

At period R/c = 161.82 s the coarse amplitude is 52.8% of the exact
value and leads it by 98.5°. At 64R/c the lead is 1.01°. Increasing
angular resolution alone does little here. The angular history needs
to preserve how intensity varies along the ray. A useful next test is
a more compact representation of that variation, checked against
both the light cone and the near-core response before coupling it
to the energy and pressure equations.

## Reproduction

Run from the verification checkout with Python 3.11 or later, Julia
1.12.6 and H set to the solver checkout at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`. Use the
[original environment](../../../README.md#reproduction).
The saved inputs suffice to repeat both experiments.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/angular/delay
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/../angles.tar.xz" -C "$w" medium.csv
tar -xJf "$d/../../../background/survey.tar.xz" -C "$w" run100.csv
cp "$d/prefix.sha256" "$w/"
xz -dc "$d/history.csv.xz" > "$w/history.csv"
j=(julia --project="$H" --compiled-modules=existing --startup-file=no -t1 -O1)
"${j[@]}" test/ir_escape_sweep.jl "$w/history.csv" "$w/sweep.csv"
"${j[@]}" test/ir_harmonic.jl "$w/medium.csv" "$w/transfer.csv"
python3 -B test/check_ir_escape_history.py "$w" "$d/.." "$w/light"
python3 -B test/check_ir_harmonic.py "$w" "$w/report"
for file in "$w"/{sweep,transfer}.csv "$w/light/"*.csv "$w/report/"*.csv; do
    cmp "$file" "$d/${file##*/}"
done
```

To regenerate the history from the continuous Run 100 directory
`a` and its original table directory `LIT`, continue in the same shell.

```bash
mkdir -p "$w/slice/ck" "$w/slice/pin"
cp "$d/prefix.sha256" "$w/slice/pin/"
while read -r hash file; do cp "$a/$file" "$w/slice/$file"; done < "$d/prefix.sha256"
"${j[@]}" test/ir_escape_history.jl "$LIT" "$w/slice" "$w/extracted.csv"
cmp "$w/extracted.csv" "$w/history.csv"
```
