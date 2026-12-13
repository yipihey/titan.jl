# The first-law correction changes the outer cloud early

The [continuation through step 283](cost/README.md) measures the
later central heating, pressure and solver cost.

At the last common time before the time controllers diverge, the
[largest temperature difference](states.csv) is in shell 83. Its outer
face lies at 1.08524e18 cm. The trial has 6.92 times the outward
convective power of the pilot there. The pressure moment through shell
84 changes sign. This sensitivity appears long before the central
heating episode.

Both calculations start independently at z = 19. The [pilot](../../../../../README.md)
uses 601792e and the [first-law trial](../../README.md#coupled-test-of-the-first-law-correction)
uses 341bbab. The initial states, boundary, configuration and Julia
manifest match. Both retain equilibrium radiation in the parcel
thermodynamics. The changed derivative and code factoring are detailed in
the trial protocol. Both solvers use α_t = 1.

The [later comparison at the same time](matched/README.md) shows
a much cooler centre in the trial and a lower peak density. The
initial agreement does not persist over the collapse.

## Matched clocks through step 20

All 20 elapsed times agree exactly. Step 20 ends at 13297026920.318604 s
(421.36 years). The next accepted durations are 6.651e9 and 5.173e9 s.
The [trial history](adiabat/solver.csv) records the difference.

| Step 20 | Pilot | First-law trial |
|---|---:|---:|
| Temperature, shell 83 (K) | 177.302 | 165.447 |
| Temperature, shell 84 (K) | 178.089 | 183.309 |
| Turbulent speed, face 83 (cm s⁻¹) | 2.992 | 10.328 |
| Outward convective power, face 83 (erg s⁻¹) | 6.013e31 | 4.161e32 |
| Outward H₂ luminosity, face 83 (erg s⁻¹) | 1.224e30 | 1.085e30 |
| Gas plus turbulent pressure acceleration, face 83 (cm s⁻²) | −1.539e−8 | −1.879e−8 |
| Gravity acceleration, face 83 (cm s⁻²) | −4.063e−9 | −4.063e−9 |
| Normalized pressure moment through 84 | +0.01397 | −0.11101 |
| Normalized total moment through 84 | −1.04421 | −1.16922 |

The [face accelerations](forces.csv) are outward positive.
The [integrated moments](regions.csv) are normalized by the absolute
gravity moment within the same boundary. Through shell 80 the two pressure
ratios still agree to 0.000002. Compare [enclosed powers](powers.csv)
with the [shell chemistry and H₂ emission](lines.csv). The gas is hotter
outside face 83 while convective power is outward. These are instantaneous
measurements in a dynamical flow. They do not establish the time integral
of heat deposited in any shell.

## What contrast does this flux require?

For positive speed w, Titan's transport equation gives F/w = ρ cₚ T θ.
This has units of energy density and measures the enthalpy contrast
implied by the flux. Compare it with the mean of the two actual radiation
group sums, with a times the mean of T⁴ (equilibrium), and with the mean
of ρ k_B T/m_H (a gas thermal scale, independent of the particle count
model). Each mean uses the two adjacent shells.

| Face 83 at step 20 | [Pilot](pilot83.csv) | [Trial](trial83.csv) |
|---|---:|---:|
| F/w (erg cm⁻³) | 1.358e−6 | 2.722e−6 |
| Actual radiation (erg cm⁻³) | 6.675e−8 | 6.675e−8 |
| Equilibrium radiation (erg cm⁻³) | 7.543e−6 | 7.106e−6 |
| F/w divided by actual radiation | 20.35 | 40.79 |
| F/w divided by gas thermal scale | 34,641 | 70,087 |
| Linear density deficit D | 0.125 | 0.286 |

At the first accepted endpoint, the trial already gives D = 1.187 at
this face. It stays above one through step 17 (124.8 yr). The pilot
gives D = 0.343 at step 1 and stays below one here throughout these
20 steps. Other faces can exceed one in the pilot. See the
[linear approximation](../README.md) for the interpretation of D.
Large F/w alone is neither a conservation error nor an upper bound
on the energy the gas can transport. It calls into question how well
the equilibrium parcel heat capacity describes this dilute,
radiatively unequilibrated cloud. These diagnostics make no change
to any limit or equation.

At the [later bracket](window.csv) around pilot step 57 (223,979 yr),
the trial centre is 214–216 K against 147 K in the pilot. Peak density
is in shells 63 and 62 at the trial endpoints and shell 80 in the
pilot. The times differ by −936 and +1,892 yr. This bracket cannot
determine an equal-time difference or isolate the cause of central
heating. The two other runs in the table use the
[opacity and diffusion controls](../README.md#near-step-290-in-independent-runs).

## Reproduction

Use the managed pilot as RUN, first-law calculation as TRIAL and
the other two managed runs as FACE_RUN and DIFFUSION_RUN. Set HERE
to this directory, SOLVER and ADIABAT to instantiated checkouts of
601792e and 341bbab, and OUT to a fresh path. Use Julia 1.12.6,
single-threaded including BLAS, Python 3.12 and h5dump. Run from the
analysis checkout.

```sh
set -e
mkdir "$OUT"
for f in config.toml boundary.toml Manifest.toml
do
  cmp "$RUN/$f" "$TRIAL/$f"
done
h5diff -q "$RUN/ck/ck_000000000.h5" "$TRIAL/ck/ck_000000000.h5" /state
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 20 "$HERE/adiabat"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_contrast.jl "$RUN" "$HERE/../../../../../prefix.sha256" "$OUT/pilot" 1 20
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$ADIABAT" \
  scripts/cloud_contrast.jl "$TRIAL" "$HERE/adiabat/prefix.sha256" "$OUT/trial" 1 20
python3 -B test/check_cloud_enthalpy.py "$RUN" "$OUT/pilot/contrast.csv" 20 83 > "$OUT/pilot83.csv"
python3 -B test/check_cloud_enthalpy.py "$TRIAL" "$OUT/trial/contrast.csv" 20 83 > "$OUT/trial83.csv"
python3 -B scripts/compare_cloud_states.py "$RUN/ck/ck_000000020.h5" \
  "$TRIAL/ck/ck_000000020.h5" > "$OUT/states.csv"
python3 -B scripts/compare_cloud_forces.py "$RUN" 20 "$TRIAL" 20 > "$OUT/forces.csv"
for kind in powers regions
do
  python3 -B scripts/compare_cloud_forces.py "--$kind" "$RUN" 20 "$TRIAL" 20 > "$OUT/$kind.csv"
done
python3 -B scripts/compare_line_profiles.py "$RUN" 20 "$TRIAL" 20 > "$OUT/lines.csv"
python3 -B scripts/contrast_window.py "$HERE/../face.csv" 57 "$RUN" "$TRIAL" \
  "$DIFFUSION_RUN" "$FACE_RUN" > "$OUT/window.csv"
for f in pilot83 trial83 states forces powers regions lines window
do
  cmp "$HERE/$f.csv" "$OUT/$f.csv"
done
```

Each shell gives two face powers from its saved mean luminosity
and its mass times specific heating. Recover the inner power by adding
half the heating to the mean and the outer power by subtracting it.
Require neighbouring estimates to agree within the sum of their error
allowances. Use the estimate with the smaller allowance. Each term
allows 2⁻²³ times its magnitude or the subnormal spacing, whichever
is larger. This covers rounding
to nearest and Float64 conversion of units and volumes. When the sign
is unresolved or speed is nonpositive, the contrast and both ratios
are blank. Radii and speeds are cgs, flux is erg cm⁻² s⁻¹, cₚ is
erg g⁻¹ K⁻¹ and δ, θ and D are dimensionless.

All 1,980 powers per run matched a full-precision residual replay.
The maximum absolute error divided by the allowance was 0.4952 in
the pilot and 0.4999 in the trial. Across all faces 1,119 and 1,245
samples respectively lacked a resolved positive-speed contrast.
