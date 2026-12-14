# How much of the red startup wave comes from the density fit?

The first pulse strengthens when we interpolate across four tied density
samples just outside the core. Keep the original integrated-density input.
The [other branch](../README.md#what-the-other-branch-establishes) has
a different gas mass, grid and treatment of line cooling. Its saved
profiles miss the largest outward velocity in its own step history.

![Face velocity on the same grid before and after removing four samples](wave.png)

## Coupled runs at identical times

Run 54 uses the [original input](control.csv). Run 59 uses a
[subset of the density samples](subset.csv). Both include the
static halo, evolving IR, H₂ line transfer with accelerated lambda
iteration, collision-induced absorption and convection. The solver,
mesh, elapsed time and step lengths agree at [all 28 snapshots](matched.csv)
up to the first stop. The gas starts with inward motion at every
noncentral face. The first positive sample in each case is step 26.

| Measurement | Run 54 | Run 59 |
|---|---:|---:|
| Fastest outward face at 4,800.84 yr (m/s) | 6.41 | 10.78 |
| Fastest outward face at 5,429.56 yr (m/s) | 11.94 | 17.76 |
| Face number at that maximum | 121 | 123 |
| Speed at fixed face 119 (m/s) | 11.11 | 13.51 |
| Speed at plateau edge, face 130 (m/s) | −8.57 | +3.29 |
| Central temperature (K) | 257.028 | 257.091 |
| Temperature range inside plateau (K) | 2.44 | 4.70 |
| Gas mass inside plateau (M☉) | 0.08832 | 0.08722 |
| Outward gas mass inside plateau (M☉) | 0.01313 | 0.08722 |
| Outward kinetic energy inside plateau (erg) | 9.67×10³⁶ | 8.54×10³⁷ |

All rows after the first describe step 27. The plateau ends at the
last full shell inside the original flat region, 0.009067 pc.
The last two rows use the arithmetic mean of adjacent face velocities
in each shell and count only positive means. Gas crosses this fixed
radius. Both runs start with 0.085425 M☉ inside it. The difference
at step 27 reflects subsequent transport.

At face 119, [linear acoustics](clocks.csv) predicts 11.66 and
13.54 m/s on the common time grid. Analytical evolution of the same
frozen systems gives 21.97 and 22.33 m/s. Even an identical step
schedule can damp different profiles by different amounts.
Cumulative H₂ escape differs by 2.55×10³⁹ erg out of 4.36×10⁴⁴ erg.
The absolute cumulative energy imbalances are 2.50×10³⁹ and
2.04×10³⁹ erg. These budgets do not resolve an improvement to cooling.

Open `?run=run59&compare=run54&view=contrasts&zone=119&step=27` in
the experiment catalog. Dashed curves show Run 54 at the same
elapsed time. The velocity plot gives shell means. Use the table
above for the velocity of the face itself.

## What reverses the force?

At face 119 in the [Run 55 pulse](../../../z19-density/ir-response/red/README.md),
0.002237 pc from the centre, density and temperature rise and fall together.
At peak velocity the pressure impulse adds 13.33 m/s. About 8.04 m/s
comes from density and 5.29 m/s from temperature. Across the reversal,
temperature accounts for 39.7–40.3% of each pressure impulse.
The particle count contribution never exceeds 0.000045 m/s in magnitude.
Direct radiation, advection, gravity and the mass correction are separate
terms in the momentum budget.

| Step | Density (m/s) | Temperature (m/s) | Total pressure (m/s) |
|---|---:|---:|---:|
| 37 | +13.81 | +9.22 | +23.03 |
| 38 | +14.04 | +9.32 | +23.36 |
| 39 | +8.04 | +5.29 | +13.33 |
| 40 | −8.67 | −5.84 | −14.51 |
| 41 | −17.57 | −11.72 | −29.30 |

[sample.jl](sample.jl) uses the launch equation of state at all 42
accepted times including time zero and at the five saved transient
stages. [pressure.py](pressure.py) reconstructs the actual stage
pressure accelerations exactly, including the order of shell and
time averaging. It partitions gas pressure as k_B ρ T q + R.
Here q counts the primordial particles, neutrons and electrons per
gram. R retains everything else in the EOS, including trace heavy
species and arithmetic roundoff. Apply the identity
Δ(ab) = mean(a) Δb + mean(b) Δa first to q and ρT, then to ρ and T.
Δ means inner minus outer. Multiply by the face area, integrate using
the [two stage weights](../../../z19-density/eddy-exchange/README.md)
and divide by the final dual mass. The [table in cm/s](impulse.csv)
keeps the small terms and residual. This symmetric bookkeeping
cannot establish a causal order between compression and heating.

In the explorer open `?run=run55&view=contrasts&zone=119&step=39`.
The signed jumps Δln ρ, Δln T and their sum come from Float32 logs.
Small gradients can round away. The sum is an ideal gas proxy at
constant particle mass. Use `mom_pressure` for the actual acceleration.
The [mobile test](../../../../../test/explorer_contrasts.cjs) compares
172 face samples including the parent join with [checkpoint values](trace.csv)
and checks CSV exports, missing neighbors and the face coordinate.

## Where does the first wave start?

The density is constant through the last full plateau shell at face
130. At face 119 the initial pressure drop vanishes. Faces 130–132
straddle the first decline in the [fitted density](../../density/README.md).
Their initial pressure accelerations are 3.50, 7.80 and 2.73 in
units of 10⁻⁸ cm s⁻². The first two have zero temperature jump.
An acoustic signal moving inward from this region is consistent with
the [measured crest motion](../../density/space/wave/README.md).

An independent [linear calculation](acoustic.jl) quantifies that
explanation. Freeze the mesh, gas masses, static halo and gravitational
acceleration at time zero. Use the monatomic limit K = (5/3) p for the
bulk modulus, motivated by the measured partition and the solver's
primordial sound-speed estimate. Neglect advection, changes in gravity,
viscosity, chemical and radiative source terms, nonideal response
and turbulent pressure in this diagnostic. Keep the original infall
speeds, including the outer boundary. All these simplifications apply
only to the diagnostic.

Let B take the difference of outer and inner area times speed
in each shell. V is shell volume and M is the diagonal of face
masses. The origin is fixed. For the interior degrees of freedom

```text
x = sqrt(M) u
C = sqrt(K/V) B / sqrt(M)
x'(0) = [Bᵀ p − M g] / sqrt(M)
x''   = −Cᵀ(C x + b)
```

The last component of b accounts for the prescribed inflow through
the outer sphere. The other components vanish. A sequence of plane
rotations reduces the scaled divergence to bidiagonal form before
computing singular modes. This avoids forming a squared frequency
matrix on a highly stretched grid. In [response.csv](response.csv),
`exact` propagates those frozen modes analytically, `total` propagates
them on the recorded TR-BDF2 schedule and `twice`, `four`, `eight`
subdivide every interval equally. A dense decomposition agrees with
the analytical calculation within 5.4e−11 cm/s. An independent
tridiagonal integration agrees with the recorded-schedule calculation
within 2.4e−5 cm/s on the four sampled faces.

At step 27, faces 130–132 supply +22.39 m/s of the linear response
at face 119. Gravity contributes −6.16 m/s, initial infall −5.67 m/s
and more distant pressure differences +1.10 m/s. [Individual initial
faces](sources.csv) have signed contributions. At the later step 39
the largest contributions come from faces 134, 138, 135 and 137.
The linear model predicts +28.39 m/s there while Titan measures +21.25 m/s.
At step 40 it predicts +26.94 m/s against +5.53 m/s. Do not use the
late phase as a substitute for coupled evolution.

## How much does timestep choice matter?

At 5,429.56 yr compare the same radius on the [nested grids](nested.csv).
This is face 119 on 200 shells and 237 on 399. All velocities are m/s.
The measured column comes from fully coupled simulations. The other
columns use each mesh with the indicated step sequence and with
analytical evolution of the linear modes.

| Run | Shells | Measured | Run 49 clock | Run 50 clock | Run 51 clock | Analytical |
|---|---:|---:|---:|---:|---:|---:|
| 49 | 200 | 11.11 | 11.66 | 19.33 | 20.41 | 21.97 |
| 50 | 200 | 17.85 | 11.66 | 19.33 | 20.41 | 21.97 |
| 51 | 399 | 25.91 | 14.18 | 26.19 | 27.83 | 27.54 |

The runs took 27, 33 and 36 steps respectively.
[The comparison](nested.jl) holds the spectrum fixed within each row.
At fixed mesh, changing the schedule alone can shift this first
outward speed by more than the difference between two measured runs.
The first pulse is partly damped by the time integrator. A smaller
transient alone is a poor criterion for choosing the initialization.

## Changing only the sampling of panel A

The [red figure data](../../../../../data/abn02_red_fig2.csv) contain two
pairs of equal log number density immediately beyond the plateau.
At log₁₀(r/pc) = −1.93648 and −1.84694 the value is 5.79780.
At −1.74941 and −1.65987 it is 5.78462. The equal values could
represent structure or reflect how the figure was drawn. Without
the original 3D data these alternatives cannot be distinguished.

[sampling.jl](sampling.jl) drops either pair or both and interpolates
between the remaining vertices with the existing power laws.
It refits the panel B landmarks, recomputes masses, temperature,
composition and infall, and keeps the tabulated halo. All positive
radii still have inward initial velocity. No time evolution is
performed in this script. The original 200-shell reconstruction
matches all launch fields except H₂ populations, which are populated
separately by the coupled initialization and excluded from this check.
The fully coupled test does initialize and advance these populations.

The [initial pressure accelerations](initial.csv) at faces 131 and
132 change from 7.80 and 2.73 to 6.57 and 5.84 in units of
10⁻⁸ cm s⁻² when both pairs are removed. The maximum change in
enclosed mass over the common radii is 2.1%. Total gas mass differs
by less than 5×10⁻¹⁶ in relative terms. The recomputed exterior
density increases by 0.0095%. The remaining boundary parameters agree.

The [linear sensitivity](trial.csv) uses the Run 54–55 clock on
both meshes. These are predictions in m/s at the same physical
radius, with the maximum over all plateau faces and all saved
times through 15,000 yr tabulated separately.

| Omitted | Shells | 5,430 yr | 13,676 yr | Peak in plateau |
|---|---:|---:|---:|---:|
| Neither | 200 | +11.66 | +28.39 | 29.52 |
| First | 200 | +9.12 | +21.78 | 23.53 |
| Second | 200 | +11.73 | −8.03 | 30.61 |
| Both | 200 | +13.54 | −14.83 | 22.02 |
| Neither | 399 | +14.18 | +47.40 | 50.05 |
| Both | 399 | +15.68 | −16.04 | 23.13 |

The sign at one time is sensitive to phase. A smaller maximum over
the full window can accompany a larger first pulse. The linear
calculation alone cannot justify adopting the alternate inputs.

## Reproduction

Use Julia 1.12.6 with the pinned manifest, Python 3.12.7, HDF5
command line tools and librsvg. Use absolute paths from the
verification checkout. Run [reproduce.sh](reproduce.sh) with
`FIT`, `TIGHT`, `NESTED` set to Runs 49, 50, 51, `PARENT` and
`RED` to 54 and 55, `TABLES` to the registered table directory,
`STAGES` to the [saved red stages](../../../z19-density/ir-response/red/README.md),
and `OUT` to a new directory. `DENSITY_SOLVER` is `f88990ef`
and `RED_SOLVER` is `0757d84e`. This repeats the diagnostics
and checks seven tables byte for byte in the recorded environment.

For the fully coupled comparison use a clean checkout of
`45fbc459578563e92ec655ee484fcee293369972` as `TRIAL`.
The only changed input is the red panel CSV. The trial is confined
to `science-red-sampling`. The standard solver and input remain
unchanged. The two initializations here start at the red epoch
nine Myr after the z = 19 cloud. Neither supplies any state to the
continuous flagship calculation.

Use the compiler settings in the [red startup comparison](../paired/README.md)
with the single-thread environment from `reproduce.sh` and
`julia` on PATH invoking Julia with `--compiled-modules=existing -O2 -t1`.
Set `SUBSET` and `DEST` to new absolute paths.

```sh
"$TRIAL/bin/titan" run eulerian --red-density --cloud-msun 20000 --nz 200 \
  --rtol 0.005 --compatible-gravity-work --h2-tables "$TABLES" \
  --cia --transient-ir --every 1 --snap 1 --steps 128 --wall 3500 \
  --until 1.7134386404043484e11 --out "$SUBSET"
p=docs/verification/red/startup/pressure
bash "$p/paired.sh"
```

The [comparison](paired.sh) checks the raw panel histories and
two-word clocks. The [source guard](../../../../../scripts/red_reversal.py)
requires a strict subset of density samples, identical plateau and
outer endpoints, the other curves unchanged, and matching hashes
for all other source and data files. It verifies the mesh and
configuration before comparing. A fresh run has its own provenance,
resource costs and file digests. The recorded ledger and checkpoint
digests are for verification of the preserved run only.
