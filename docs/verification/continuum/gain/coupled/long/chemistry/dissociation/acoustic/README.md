# The innermost shell heats faster than sound can cross it

The [z = 19 pilot](../../../README.md) loses temporal scale separation
in the centre while the [density maximum](../peak.csv) is still near
731 K in shell 40. At step 350 the first shell contains just 2.44e−20
solar masses. It has lower density than at step 310 and is expanding.
The central temperature alone is a poor measure of collapse progress.

| Step | Central T (K) | Step (s) | Sound crossing (s) | Δln T × crossing / step | First face speed (cm/s) | F / (ρ cₛ³) |
|---:|---:|---:|---:|---:|---:|---:|
| 338 | 4,649 | 1,510 | 2,895 | 0.0372 | +8,271 | −0.0205 |
| 343 | 5,659 | 98.96 | 2,624 | 1.151 | +35,625 | −0.505 |
| 345 | 6,114 | 24.74 | 2,525 | 3.668 | +41,325 | −1.438 |
| 350 | 7,101 | 1.753 | 2,343 | 26.70 | +46,167 | −9.124 |

The [crossing time](acoustics.csv) uses the first radius and central
gas sound speed. The step first falls below that time at 338. The
temperature column scaled by crossing time uses a backward difference
of ln T over the accepted step. It first exceeds unity at 343. It
cannot predict a finite change over an entire crossing. The last
column compares the outward convective heat flux to a dimensional
scale using the central gas. We impose no flux bound.

The [parcel contrast replay](contrast/README.md) finds that step 343
also marks the onset of a large first-order density deficit in magnitude
at the first face with positive turbulent speed. It includes the
separate driving and loss contributions and two live-run comparisons.

## Pressure and momentum

The [spherical grid benchmark](geometry/README.md) measures the
different widths in the pressure and buoyancy gradients. It also
checks the v1 gravity weights against a uniform sphere and the
derivative of the shell binding energy. The [halo precision
test](geometry/jump/README.md) bounds the corresponding numerical
heating error of the original nodal work term on saved states.

At 350 the inner three faces move outward through 3.405e9 cm.
The first moves at 5.18% of the central gas sound speed. Gas plus
turbulent pressure falls from 6.0653e−4 to 3.0086e−4 dyn cm⁻²
between shells 1 and 2. The resulting first-face pressure acceleration
is +236.40 cm s⁻². Gravity contributes −7.43e−13, viscosity −18.14
and advection −1.49 cm s⁻². The endpoint sum is +216.77 cm s⁻².
The momentum change over the step divided by duration and final dual
mass gives +208.10 cm s⁻². In the [inner 65 shells](../forces.csv)
enclosing 11.66 solar masses, the pressure and net moments relative
to the magnitude of gravity are +0.8671 and −0.3093.

## Where the heat comes from

At 350 the [first face](../face/README.md) carries 8,217 erg cm⁻² s⁻¹
inward from 2,001 K gas into the hotter centre. The turbulent speed
is 20.23 cm s⁻¹, the parcel optical depth is 1.66e−9 and the radiative
loss term 0.001451 exceeds the driving term 0.000326. The [convective
powers](comparison.csv) are +4.49805e23 erg s⁻¹ in the first shell and
−4.49772e23 in shells 2–6 combined. The latter supply 99.9926% of the
central gain at this instant.

| Central [energy terms](energy.csv) at 350 | erg g⁻¹ s⁻¹ |
|---|---:|
| Convection | +9.27438e9 |
| Pressure work | −3.16041e7 |
| Matter and radiation exchange | −2.32600e7 |
| Coupled H₂ lines | −0.02382 |
| Total including remaining sources | +9.21954e9 |
| Mean from consecutive specific energies | +8.10907e9 |

Summed convective power agrees with the flux at the sixth face
within 2.39e−8 of the sum of absolute powers over steps 310–377.
The first pressure acceleration matches the stored Float32 value
throughout. The sound speed inferred from the stored Mach number
agrees with the EOS to 4.89e−8 relative. These checks establish
consistency of the saved fields. Conservative redistribution can
still drive unphysical heating. Test the transport model and its
grid and timestep dependence before interpreting this feature.

The [temperature perturbation test](thermal/README.md) separates
the direction of the heat flux from its response to an exchange
of gas energy between the central shells. The first face switches
from damping to amplification between steps 348 and 349.

## Numerical stop

The first three temperatures at step 377 are 10,458, 157 and 2,050 K.
The density maximum remains in shell 40 at 731 K. The first interior
face carries 5.995e5 erg cm⁻² s⁻¹ inward. The turbulent velocity at
that face changed by less than 0.02% from step 350. Over the same
interval the magnitude of the flux grew by a factor of 73. At 377
the central convective gain reaches 6.770e11 erg g⁻¹ s⁻¹ and the
radiation exchange term is −3.467e10 erg g⁻¹ s⁻¹. The first shell
gains 3.282e25 erg s⁻¹ by convection. Shells 2–6 lose 99.9987%
of this amount in total. This steep temperature inversion, extreme
flux and rapidly shrinking timestep remain unresolved.

The [solver](../../../status.toml) stopped before advancing the next
step. At 136853835601877.56 s the Float64 spacing is 0.015625 s.
Adding the attempted 0.007373973437559825 s leaves the clock unchanged.
Even step 377, which advanced one tick, used only 0.00890367419 s.
Subtracting the last two timestamps would overestimate its duration
by 75.49%. Use dt_s for the accepted interval in rate calculations.
Over steps 351–377 the sum of dt_s is 6.97404546 s while the absolute
clock advances 6.921875 s. These steps used 405.13 solver seconds,
798 GMRES iterations and 12 error rejections.

Reproduce the clock check from the pilot directory with Python 3.11+.

```python
import csv, math, tomllib
from pathlib import Path

s = tomllib.loads(Path("status.toml").read_text())
t = s["time_s"]
assert s["failure_mode"] == "time_resolution"
assert t + s["attempt_dt_s"] == t
with open("solver.csv") as f:
    rows = {int(row["step"]): row for row in csv.DictReader(f)}
print(math.ulp(t), t - float(rows[376]["time_s"]), s["dt_s"])
print(math.fsum(float(rows[k]["dt_s"]) for k in range(351,378)),
      t - float(rows[350]["time_s"]))
```

A finer clock would allow smaller steps. It would leave the inward
transport into an already hot shell unexplained. The pilot has no
identified protostar and cannot establish any later stellar outcome.

## Reproduction

Use solver 601792e, analysis 75abf86, Python 3.11+ and h5dump.
Set RUN to the pilot, SOLVER to its checkout and OUT to a fresh path.
See the run guide for field definitions. The replay uses the stored
line losses at profile precision. It does not independently solve
for the level populations.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_energy.jl "$RUN" "$OUT" 310 377 6
python3 -B scripts/cloud_acoustics.py "$RUN" 310 377 > "$OUT/acoustics.csv"
python3 -B test/check_cloud_energy.py "$RUN" "$OUT" > "$OUT/comparison.csv"
```

## Which face inputs control the sign?

The [pressure and opacity comparison](pressure.csv) evaluates 408
faces at their original saved states. The comparisons vary two inputs
independently. The first is the pressure in the buoyancy gradient
and scale height. The second is the opacity in the eddy loss term.
Keep gas and radiation states, chemistry, parcel thermodynamic
derivatives, turbulent velocities and the v2 length prescription
fixed throughout. All numbers below are first-face convective heat
fluxes in erg cm⁻² s⁻¹, positive outward.

| Step | Original | Evolved pressure only | Flux-row opacity only | Harmonic opacity only | Evolved pressure and harmonic opacity |
|---:|---:|---:|---:|---:|---:|
| 310 | −0.00003989 | −10.20 | +0.9292 | +0.8448 | −9.351 |
| 324 | −0.01430 | −42.23 | +12.83 | +14.57 | −27.65 |
| 338 | −10.51 | −171.3 | +63.63 | +70.59 | −90.25 |
| 350 | −8,217 | −10,010 | −573.0 | +1,145 | −647.9 |
| 377 | −599,515 | −618,924 | −54,136 | +23,973 | +4,564 |

Pressure columns in dyn cm⁻² separate gas, equilibrium radiation
at the gas temperature (eq) and the sum of each evolved group energy
density times its Eddington factor (rad). Add gas to one radiation
term. At step 324 equilibrium radiation alone contributes 0.43064,
compared with 1.607e−7 from the evolved field and 4.214e−4 from gas.
Using the evolved pressure reduces the driving term from 0.0008812
to 0.0002306. It barely affects the loss term at fixed velocity.
Changing the pressure alone strengthens the inward flux.

The three opacities in cm² g⁻¹ are constructed as follows.

* **Zone** averages the two zone Rosseland means, each using its
  own temperature. This is the pilot calculation.
* **Face** uses the actual interface extinctions from the v2 radiation
  flux equations. Combine their reciprocals with normalized group
  weights proportional to the Planck temperature derivative evaluated
  at the mean temperature of the two zones.
* **Harmonic** applies the same weighting to the equal-weight harmonic
  mean of the two zone extinctions in each group. This recovers the
  default interface averaging order of v1. The zone extinction inputs
  themselves are still from v2.

We checked that the electron conduction resistance was infinite in
both zones for each pair. In the pilot the first face carried energy
inward on all 68 snapshots. With only the face substitution, it first
carried energy inward at step 348 and did so on 30 snapshots. With
only the harmonic substitution, it carried energy outward throughout.
Replacing pressure as well gave inward flux on 61 snapshots in that
last case. Choosing an averaging rule for the sign it gives here
would confound transport with the chosen trajectory. A coupled
comparison and refinement are essential.

The historical sources at 6e912d8 are julia/TitanResidFast.jl
(_tdc! and mg_kappa_eddy), julia/MGRad.jl and the SLABFLUX default
in julia/popiii_run_body.jl. The v1 mixing length, buoyancy
normalization and response frequency also differ. None of these
columns represents a complete v1 simulation.

### Reproduction at fixed state

Use the same RUN, solver and environment as above with analysis
e3be472. Choose a fresh PROBE directory. The original flux and
superadiabaticity must match the residual exactly before writing a
comparison. The energy file matched the original byte for byte.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_pressure.jl "$RUN" "$PROBE" 310 377 6
cmp "$PROBE/energy.csv" "$HERE/energy.csv"
cmp "$PROBE/pressure.csv" "$HERE/pressure.csv"
```

## Experimental solver replay

Revision a2b2b48 on science-cloud-pressure applies the face
substitution to the eddy opacity. It retains equilibrium radiation
in the parcel response. It combines the same electron resistance
as the conductive gas flux with photon transport in parallel.
Electron conduction vanishes on this sample. The Rosseland group
weights now use the face temperature. The photosphere still uses
zone photon opacities. A separate correction in 9c652bc extends
the integrated low-frequency Planck series through B₂₀ so its
derivative also resolves the last terms near the branch at x = 1.
The tests compare to a high-precision integral and analytic slope.

All 408 [recomputed interface opacities and fluxes](trial.csv)
matched the kap_face and flux_eq_face columns of the earlier
[fixed-input prediction](pressure.csv) exactly, including both signs.
The maximum difference between drive minus loss and the evaluated
flux was 3.54e−16 or less relative to their summed magnitudes.
Both calculations use the same Titan thermodynamics and radiation
kernels. This checks assembly and supports a coupled test. The
saved trajectory was evolved using the original operator.

### Comparing loss terms away from local equilibrium

The local mixing-length root at step 377 is 0.0953 cm/s and the
saved turbulent velocity is 20.23 cm/s. In the trial evaluation
the driving term is +27,174 erg cm⁻² s⁻¹ and the radiative loss
subtracts 81,310 in the same units. The two velocity scales matter
because the former term is linear in w and the latter quadratic.

For a comparison on the 383 faces with positive driving, let
ζ = w_local/a. The steady equation gives ζ² + 2Uζ = sup.
At that root the ratio of net driving to sup is ζ/(ζ + 2U).
The efficiency_flux column multiplies the driving flux at the
saved velocity by that *local* efficiency. This is motivated by
[Jermyn et al. (2023), section 3.5, equations 20–24](https://arxiv.org/pdf/2208.03651#page=11),
which distinguish the efficiency in the luminosity from the
time-dependent speed. The comparison uses Titan's local root and
normalization. It does not reproduce all of MESA's equations.
Where there is no positive steady root the column is missing.

At the first face of step 377 this comparison gives +26,791
erg cm⁻² s⁻¹ versus −54,136 for the trial flux. Agreement at
the local steady root leaves a large ambiguity away from that root.
No sign restriction, efficiency multiplier or new convection model
has been introduced in the solver.

Use analysis 58b0088 and TRIAL_SOLVER at a2b2b48. Set HERE to this
directory and use a fresh OUT. Compare the original checkpoint
digests, including configuration and boundary files, before any
operator evaluation. Use one thread and Julia 1.12.6 as above.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL_SOLVER" \
  scripts/eddy_replay.jl "$RUN" "$HERE/../../../prefix.sha256" "$OUT" 310 377 6
cmp "$HERE/trial.csv" "$OUT/trial.csv"
cut -d, -f1,2,20,22 "$HERE/pressure.csv" | tail -n +2 > "$OUT/predicted.csv"
cut -d, -f1,2,4,9 "$OUT/trial.csv" | tail -n +2 | cmp - "$OUT/predicted.csv"
```

### Solver checks before the coupled comparison

Revision a2b2b48 passed the checks below with Julia 1.12.6, one Julia
and BLAS thread, `--compiled-modules=existing` and `-O0`. These are
the same settings for the Julia executable used by bin/titan. Set
CHECK to a fresh output directory.

```sh
for suite in smoke integration workflow solver production; do
  bin/titan test "$suite" || exit 1
done
bin/titan run eulerian --out "$CHECK" --nz 12 --steps 2
bin/titan status "$CHECK"
```

| Suite | Checks passed |
|---|---:|
| Smoke including photon and electron diffusion | 298 |
| Explorer integration including signed H₂ chemistry | 778 |
| Workflow including exact continuation | 31 |
| Solver | 12,309 |
| Production | 184 |

The radiative relaxation test gave observed orders of 2.067 and
2.098. The 12-shell run stopped at its step budget with t = 5.0e6 s,
central T = 252.9183074768929 K and a step-2 checkpoint. These checks
do not measure the accuracy of convective heat transport in the pilot.

### Coupled comparison protocol

The [face-opacity run](contrast/opacity/README.md) shows rapid
heating and [stopped at step 348](contrast/opacity/stop/README.md)
before reaching the requested comparison time.
The first accepted step shorter than the central sound crossing
in the measured window was 309.

Use a fresh run directory on solver a2b2b48 with the original tables,
Julia 1.12.6 at -O2 with compiled modules set to existing, and one
thread including BLAS. Use the [pilot](../../../README.md) at 601792e
as the reference. The time target is the timestamp at step 330. The
other experiment with the same target varies α_t. Keep its results
separate. Set RUN to the pilot directory, TRIAL to this experiment
and REPORT to a fresh output directory.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 136853835481474.06 --wall 14400 --out "$TRIAL"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. \
  scripts/compare_clouds.jl --reference-step=330 "$REPORT" "$RUN" "$TRIAL"
```

Check all initial fields before interpretation. The Planck correction
also affects radiation outside convection. If initial group fluxes
or populations differ, quantify them separately. A difference in
the coupled trajectory cannot be attributed exclusively to eddy
opacity without controlling for the Planck correction. If the run
stops short, preserve the partial result and report the reason.

## What the steady convection test can establish

At the first interior face of the pilot at step 377, the solver used
20.227 cm/s for turbulent transport. Its local steady solution was
0.09083 cm/s. Holding the state and speed fixed, two expressions
that agree at the steady solution give opposite signs for the heat
flux. [All 408 comparisons](balance.csv) use the original pilot
opacities. The face-opacity trial above uses a different opacity.

| Step | w / local w | Solver flux | Flux from efficiency at w | Steady flux | Eddy loss time (s) |
|---|---:|---:|---:|---:|---:|
| 310 | 692.6 | −0.00003989 | +13.746 | +0.01982 | 3.346e13 |
| 324 | 619.0 | −0.01430 | +57.187 | +0.09224 | 2.666e13 |
| 350 | 368.7 | −8,217 | +2,383 | +6.386 | 2.336e12 |
| 377 | 222.7 | −599,515 | +27,160 | +109.39 | 1.492e11 |

Fluxes are in erg cm⁻² s⁻¹, positive outward. The middle flux uses
the **transported** speed in both convective efficiency and heat
transport. The steady flux uses the **local** speed in both. The
earlier efficiency_flux column in trial.csv uses a local efficiency
with a transported speed. None of the diagnostic alternatives feeds
back into the calculation.

### Derivation and independent check

See v1 at 6e912d8, docs/POPIII_CONVECTION.md sections D2 and M7.2
and julia/tdc_tests/t11_henyey.jl. We used equations A1–A4 of
[Ludwig, Freytag & Steffen (1999)](https://adsabs.harvard.edu/pdf/1999A%26A...346..111L#page=12)
with Titan's parameters f₁ = 1/8, f₂ = 1/2, f₃ = 24 and f₄ = 3.
The numerical constants here follow Titan's y = 1/3. The solar
atmosphere calibration in the paper cannot validate the ABN02 cloud.

Let S be the saved superadiabaticity, a the mixing-length velocity
scale, B = 2Ua, C = ρ cₚ T α/2 and ℓ = α H. For the pilot coefficients,

    F_solver = C w (S − B w / a²)
    F_at_speed = C w S w/(w + B)
    local_acc = [a² S − B w − w²] / ℓ
    F_solver − F_at_speed = C w ℓ local_acc B / [a² (w + B)]

Here local_acc includes buoyancy and drag. Transport and the time
derivative can balance a nonzero local_acc. A positive local steady
root satisfies w² + B w = a² S, which makes the two fluxes identical.
V1 checked this steady limit. Its time-dependent equation explicitly
uses the first contrast in both the flux and the buoyancy source.
Replacing only the flux would break that connection.

In A1 the efficiency parameter Γ is w/B. The column efficiency is
Γ/(1+Γ). The effective loss time ℓ/(2B) divided by the half-length
travel time ℓ/(2w) is Γ. At step 377 the first face has Γ = 1,927,
a travel time of 7.739e7 s and an efficiency of 0.99948. This loss
time is inferred from **parcel** heat capacity and opacity. It is
distinct from the gas cooling time and from the damping time ℓ/B
of the linear term in the velocity equation. The [large equilibrium
radiation contribution](../face/README.md#physical-limitation)
limits interpretation of the inferred heat capacity.

On all 383 samples with S > 0 the solver flux was negative and the
efficiency expression gave positive flux. The remaining 25 samples
have no positive steady root. The sign difference occurs on all
68 sampled first faces. These are correlated endpoints from six
interior faces over steps 310–377. The comparison exposes sensitivity
to the use of a steady relation away from equilibrium. It does not
establish a replacement time-dependent closure or justify a sign cap.

### Reproduction

Use analysis b724c8c, solver 601792e and the pilot as above. Use a
fresh BALANCE directory. The script checks the input and checkpoint
digests and matches the saved energy, force and velocity diagnostics.
The independent decimal calculation evaluates A1 directly, brackets
each positive steady root between zero and the lossless velocity and
checks A3 and the acceleration identity. The largest error scaled by
the corresponding gross terms or positive reference was 7.51e−16
or less. This checks the algebra given Titan's thermodynamic inputs.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_eddy_balance.jl "$RUN" "$HERE/../../../prefix.sha256" "$BALANCE" 310 377 6
cmp "$BALANCE/energy.csv" "$HERE/energy.csv"
cmp "$BALANCE/balance.csv" "$HERE/balance.csv"
python3 -B test/check_eddy_balance.py "$HERE"
```

### Velocity adjustment time

For fixed background coefficients and no transport, let v denote
the positive equilibrium speed. The velocity equation factors as

    ℓ dw/dt = −(w − v)(w + v + B).

The ratio (w − v)/(w + v + B) therefore decays exponentially with
time constant ℓ/(2v + B). At the first face of step 377 this time
constant is 1.629e10 s. The instantaneous local speed-change time
w/|local_acc| is 1.547e8 s because w is far above v. Both exceed
the 6.974 s integrated over the last 27 steps. These times describe
the local terms only. In the simulation, transport and changes in
the background also affect w. A nearly constant speed during this
short interval does not by itself demonstrate a failed velocity solve.

The [spatial diffusion audit](diffusion/README.md) found a separate
inconsistency between the turbulent speed and energy equations.
It measures how much diffusion contributes to the speed derivative
on these same states and tests an alternative discretization.

Run `bin/titan test smoke` for the two-zone benchmark in
test/test_tdc_mixing.jl. It checks the steady velocity and heat
flux, then substitutes independently computed backward Euler roots
into the discrete velocity equation. It compares one step and two
half steps against the exact trajectory over one relaxation time.
It tests growth from rest and decay from twice the equilibrium speed
at optical depths 0, 10⁻⁹, 1 and 10⁹. The error allowance of 32
machine epsilons accounts for the rounded products, sums, square
roots and divisions in the two independent calculations. The flux
and velocity residuals use the gross driving flux and the positive
side of the implicit equation as scales. This avoids a relative test
against a difference that vanishes at equilibrium.

## The first law for a chemically responding parcel

The [original parcel response](adiabat.csv) on 601792e differs from
a direct adiabatic compression using its own complex derivatives.
The [isolated correction](adiabat_trial.csv) on 44aef84 agrees with
that compression. All incoming states, chemistry, radiation fields,
opacities, turnover frequencies and turbulent speeds are held fixed.
The calculation retains equilibrium radiation terms in the parcel
response and the existing time-dependent flux law.

### Derivation

V1 at 6e912d8 states the adiabatic condition in julia/LResp.jl.
Its test t10_lresp.jl repeats the equilibrium gradient formula. To
check the condition independently, let P and e be pressure and
specific internal energy. Subscripts denote dynamic partial
derivatives with the same chemical response at frequency ω.
Define Q = P/ρ² − e_ρ. For a closed parcel with no external heat
input, de = (P/ρ²) dρ gives

    dT/dρ = Q/e_T
    dP/dρ = P_ρ + P_T Q/e_T
    Γ₁ = (ρ/P) dP/dρ
    ∇ad = (P/T) (dT/dρ)/(dP/dρ).

Since cₚ = e_T + Q P_T/P_ρ, the implementation can evaluate
Γ₁ = (ρ P_ρ/P)(cₚ/e_T) and ∇ad = (P/T)(Q/P_ρ)/cₚ.
It takes the real part after the complex divisions. This also
avoids subtracting two large terms in the radiation-dominated
limit. The previous code used the equilibrium identity
Q = T P_T/ρ² to relate the gradient to thermal expansion. A
finite-rate response need not satisfy that identity. The constant
pressure heat capacity was already algebraically consistent.

The manufactured test in test/test_parcel_adiabat.jl adds an
internal excitation to the specific energy. For unit gas pressure
and density the excitation satisfies
(1 + iω) dx = 0.5 dlnρ + 0.25 dlnT. This is a test input only.
Without radiation at ω = 0, the energy equation gives
1.75 dlnT = 0.5 dlnρ and Γ₁ = 9/7. The old code gives 1.8.
Fifteen of 36 checks failed before the correction. All 36 passed
afterward, including frozen composition and radiation-dominated
cases. The full smoke suite passed 348 checks.

### Fixed-state results

The comparison covers the first six zones and their outer faces at
steps 310–377. The reference uses 256-bit complex arithmetic on
the original Float64 pressure and energy derivatives. It tests how
the derivatives are combined. It does not independently establish
the accuracy of the underlying kinetics or equation of state.

| Maximum relative discrepancy | Original | Trial |
|---|---:|---:|
| Γ₁ | 0.284674 | 6.67e−16 |
| ∇ad | 0.376115 | 6.67e−16 |
| cₚ | 6.67e−16 | 4.45e−16 |
| Γ₁ without explicit equilibrium radiation | 0.280038 | 6.67e−16 |

The largest Γ₁ discrepancy was in shell 3 at step 340, with 1.7050
versus 1.3272. The largest relative gradient discrepancy was in
shell 2 at step 377, with −0.01023 versus −0.01640. Removing just
the explicit equilibrium radiation contribution at fixed frequency
gives negative real cₚ on 35 central samples and nine in shell 2.
That gas-only diagnostic should not be substituted uncritically
into the buoyancy or loss equations.

Substituting only the high-precision Γ₁ prediction in the original
face calculation predicted all 408 trial flux directions. The largest
absolute discrepancy was 1.17e−10 erg cm⁻² s⁻¹. The trial changed the
sign on 27 first faces, 25 second faces and 17 third faces. On the
first face the outward flux changed as follows, in erg cm⁻² s⁻¹.

| Step | Pilot | Trial |
|---:|---:|---:|
| 310 | −0.00003989 | +0.15563 |
| 324 | −0.01430 | +2.3537 |
| 336 | −3.7609 | +1.1708 |
| 337 | −7.1276 | −1.5630 |
| 350 | −8,217 | −8,270 |
| 377 | −599,515 | −600,551 |

The large inward flux persists on the last saved state. Only a
separate coupled run starting at z = 19 can establish whether
correcting the early evolution changes the outcome. Keep this
trial separate from the opacity and diffusion comparisons.

The [coupled comparison](contrast/early/matched/README.md) at the
pilot step 330 clock finds central temperatures of 1,006 K in the
trial and 3,959 K in the pilot. Their peak densities differ by a
factor of 5.82 at that time.

### Reproducing the parcel audit

Use analysis 779f416, the pilot RUN, SOLVER at 601792e and ADIABAT
at 44aef84. Use the same one-thread environment as above. Choose
fresh BASE and TRIAL directories. The trial mode evaluates a fresh
residual on the pinned inputs and permits the heating profile to
differ. The original mode also checks the explorer profiles.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_adiabat.jl "$RUN" "$HERE/../../../prefix.sha256" "$BASE" 310 377 6
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$ADIABAT" \
  scripts/cloud_adiabat.jl --trial "$RUN" "$HERE/../../../prefix.sha256" "$TRIAL" 310 377 6
cmp "$BASE/energy.csv" "$HERE/energy.csv"
cmp "$BASE/adiabat.csv" "$HERE/adiabat.csv"
cmp "$TRIAL/adiabat.csv" "$HERE/adiabat_trial.csv"
python3 -B test/check_cloud_adiabat.py "$BASE/adiabat.csv" "$TRIAL/adiabat.csv"
```

### Coupled test of the first-law correction

The [restart coverage check](restart/README.md) found a failure on
44aef84. Test revision 341bbab preserves the solver and adds an
active convection case. Check the full suite before starting the
coupled trial.

Use a fresh TRIAL directory on solver 341bbab after validating the
solver, with the pilot tables, manifest, Julia 1.12.6, existing
compiled modules, -O2 and one thread including BLAS. Keep the
original eddy opacity and diffusion settings. The only change in
the solver relative to 771ce5c is the parcel derivative calculation.
Relative to the pilot, 771ce5c also factors out the shared turbulent
diffusivity and parameter construction. The tests in
test/test_tdc_mixing.jl compare the coupled value and its tangent
with the previous expressions.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 136853835481474.06 --wall 14400 --out "$TRIAL"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. \
  scripts/compare_clouds.jl --reference-step=330 "$REPORT" "$RUN" "$TRIAL"
```

Use the pilot RUN and a fresh REPORT. The comparison requires equal
elapsed times and identical initial fields and controls. Preserve
a failure if either requirement is unmet. A successful comparison
at step 330 would still precede the pilot failure at step 377.
