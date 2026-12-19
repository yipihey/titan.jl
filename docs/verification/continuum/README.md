# Thin continuum transport in a background radiation field

The formal solution removes the isotropic boundary intensity from the
source before its sweep. It then restores the background in the angular
mean J and second moment K. The net flux moment H receives no contribution
from a static isotropic field. The returned factor h = H/J therefore
multiplies the **total** radiation energy when setting the thin flux.
This concerns the interior flux tie. The outer boundary condition uses
a separate outgoing hemisphere ratio.

The [spherical integration and source audit](angular/README.md)
revisits the angular quadrature. The numbers in the original test
below predate the correction.

## Static sphere

For constant source S and incident intensity 1 in a unit sphere, the
intensity along a ray is 1 + (S − 1)(1 − exp(−τ d)), where the upstream
distance d equals rμ + √(1 − r² + r²μ²). Integrate independently over
μ from −1 to 1. At r = 0.5 and radial optical depth τ = 0.01 the results
are as follows. H is the first angular moment in units of incident
intensity. The numerical columns use 256 shells and identical adjacent
energies derived from the independent J.

| S | Reference H | Earlier h(J−1) | Total hJ |
|---:|---:|---:|---:|
| 0.5 | −8.25472e−4 | +3.76385e−6 | −8.25815e−4 |
| 2 | +1.65094e−3 | +1.48523e−5 | +1.65163e−3 |

With total energy the relative errors decrease from 0.87% at 32 shells
to 0.042% at 256 shells. The test checks both directions through the
assembled residual at 128 shells. It also checks uneven cell energies
at zero h. The earlier split used √(h² + 10⁻¹²), giving a spurious
5e−7 c (E_left − E_right) even at zero h. The directional form chooses
the upwind cell from the sign of h. At zero the flux vanishes and the
one-sided derivative uses the left state. A change of direction with
unequal energies is a kink. Check nonlinear convergence on real runs.

## Moving transparent bath

The [grey diagnostic](grey-static.csv) evaluates radiation rows on a
prescribed flow. The gas need not solve a stationary continuity equation.
Use a fixed Eulerian sphere at the temperature of the background,
constant density and grey absorption, and u proportional to r. Make
the sphere transparent by reducing the radial optical depth. Take
the lab-frame intensity to be isotropic. To first order in u/c the
comoving flux of this field is −u(E + P) = −4uE/3, from
[Krumholz, Klein and McKee, equation 32](https://arxiv.org/pdf/astro-ph/0611003#page=5).
Energy changes only at second order. The two diagnostic inputs are
zero flux and the transformed flux.

The energy ratio divides the sum of radiation energy rows by
4πR²(4/3)u(R)E. The last columns measure flux residuals relative to the
local transformed flux after undoing the interior area and c scaling.
For zero flux the ratio is 1 with both flux residuals zero. For the
transformed flux the energy ratio approaches zero with decreasing optical
depth, while both flux residuals have magnitude 1. This persists at 8
and 32 shells. These baseline measurements use revision 22abffc.
The static normalization fix alone cannot resolve the moving-bath limit
because h vanishes in this equilibrium. The moving case requires a
separate check before using a collapse time as a scientific result.

```sh
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project=. test/test_thin_flux.jl
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project=. scripts/background_balance.jl
```

## z = 19 control and static correction

The [matched cloud comparison](cloud/differences.csv) uses the same
verified initial state, fixed grid, gas boundary, time interval, H₂
transfer inputs and gravity work. The solver revisions are `fd44f5e`
(control, held at step 26) and `9cacbab` (static flux correction).
The source of the latter solver is identical to `caeb343`. Only the
interior continuum thin flux rule changed. At 151503009764.2541 s
(4800.84 yr), the maximum absolute difference anywhere was 6.18e−9 K
in temperature and 2.03e−7 cm/s in velocity. These early differences
are small. The absorbing sphere still requires the sign correction.

The [energy audit](cloud/intervals.csv) shows an increase of 2.55e49 erg
in radiation energy in both trials. For comparison the advective boundary
term alone carried 2.47e49 erg inward. The trial with the static correction
had a signed cumulative energy imbalance of 4.51e−5 relative to escaping
H₂ energy. The moving test above demonstrates why a small ledger error
alone cannot establish a correct radiation solution.

Use the [one-thread pinned environment and H₂ data](../h2/evolution/README.md)
with Julia 1.12.6 and `--compiled-modules=existing -O2 -t1` for the two
runs. The reference was stopped by interruption at step 26 during a 32-step
trial. A 26-step budget gives the same prefix. Supply absolute run paths
when working across checkouts.

```sh
# fd44f5e
bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 26 --out "$D/control"
# 9cacbab
bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 60 --until 151503009764.2541 --out "$D/total"
# This report's checkout
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/compare_clouds.jl "$D/comparison" "$D/control" "$D/total"
```

## Unattenuated incident blackbody experiment

Keep this diagnostic separate from the accepted static fix. For a
prescribed isotropic lab blackbody, the first-order temperature seen
by a gas element is T(1 − μu/c). Its comoving group flux is
−u T (dE_g/dT) / 3. Write b_g for the group Planck fraction and w_g
for the fraction of the temperature derivative. Then the required dipole
is −(4/3)u E w_g. The gas advection and pressure-work terms in the
transport equation already contribute (4/3)u E b_g for this uniform field.
The missing term for the fixed laboratory frequency bounds is therefore
(4/3)u E(w_g − b_g). It sums to zero across all groups.

The [flux-only experiment](groups/frame-group.csv) at `723992f` cancels
the grey and production-group errors in the transparent bath. At 54.5 K
the lowest production group contains almost all the incident energy.
Splitting the Planck spectrum instead at 0.002, 0.01, 0.02, 0.03 and
0.05 eV exposes errors up to 0.1044 of the bolometric transport scale
in individual energy rows. The total still cancels to about 6e−15.
After including the [bin-edge term](groups/band-group.csv) in `d8292f1`
the largest magnitude of an individual residual in those six bins
falls to 2.23e−15. Normalization uses the magnitude of the outer
first-order energy flow. The interior column is the largest absolute
flux residual scaled by the speed at the outer boundary. Compare
[the static result](groups/totalflux-group.csv) and the
[grey velocity sweep](groups/bath-motion.csv).

Run `scripts/background_groups.jl` against each of the three solvers.
The angular check in `test/test_background_transform.jl` on branch
`science-incident-bath` directly integrates the direction-dependent
temperature at both signs of u/c = 1e−5. The largest absolute deviation
from the first-order weights was 1.12e−10. All 15 comparisons passed.
The branch assumes an unattenuated incident field. It has no verified
treatment of shielding, a stellar spectrum or radiation redistribution
across the transition to diffusion. Do not infer validity there from
the uniform test.

## Motion of the incident field in the cloud

At `723992f`, repeat the 100-shell control with the velocity term
in the interior flux relation and at the outer boundary. Keep the
initial flux at zero to start with the exact same stored state. Include
this run after the static solution in `scripts/compare_clouds.jl`.

```sh
bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 26 --out "$D/z19-bath-motion"
```

Over 4800.84 yr the change in stored continuum radiation energy fell
from +2.554e49 erg to +2.342e42 erg. The final energy density ranged
from 1 + 2.16e−12 to 1 + 4.74e−7 times the initial background. The
largest temperature difference from the original control anywhere
on the grid was 5.03e−6 K. The signed cumulative imbalance was
4.33e−5 of 8.04e43 erg in escaping H₂ radiation. This experiment
took 282 s after the first step on one Julia thread. Its first step
alone increased total energy by 1.533e44 erg. That transient is larger
than the final radiation change and needs a separate initial-flux test.
This is a comparison of early evolution with the same prescribed
boundary. The gas has yet to undergo substantial collapse.

## Starting the flux consistently

The outer flux equation enforces a condition on the new endpoint.
The energy equation uses the average of old and new fluxes during
the trapezoidal stage. An initially zero comoving flux therefore
changes the amount of energy entering on that step even if the
new flux is correct. The old-endpoint weight in TR-BDF2 is
γ A_BDF / 2 = 1 / (2√2), with γ = 2 − √2. The predicted extra
energy for an inflow, holding later stages fixed, is

    4π R² (−4 u E_bg / 3) Δt / (2√2).

Start two fresh runs. Use `d8292f1` for the original zero flux and
`ba24b5d` for a lab-isotropic initial bath. The latter uses the
blackbody dipole on each face. The [audit](cloud/startup.csv) checks
all other initial fields, the boundary, solver settings and first
step duration. It recomputes energy from the checkpoints. No saved
state is modified.

```sh
# Set NAME to z19-bands-100 and then z19-bath-initial in the respective checkouts.
bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 80 --until 151503009764.2541 --out "$D/$NAME"
# Use the analysis checkout once both first checkpoints exist.
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/initial_bath.jl "$D/startup" "$D/z19-bands-100" "$D/z19-bath-initial"
```

For Δt = 2e6 s, the first-step difference in total energy change
was 99.855% of the predicted 1.537e44 erg. Re-solving the stages
allows changes in the remaining fluxes. The increase in radiation
energy fell from 1.534e44 erg to 5.608e38 erg. The latter run also
lost 1.755e41 erg in total, including exchange with the external
gas reservoir. This comparison isolates an initialization error in
the experimental incident-field treatment. It does not establish
the accuracy of that treatment in an optically thick cloud.

The 100-shell zero-initial-flux run at `d8292f1` reached the same
time as `723992f` after 26 steps. For all 27 pairs of corresponding
files in `ck`, `load_checkpoint` yielded equal configurations and
`isequal` states. The checkpoint containers themselves differed.
The six files below were byte-identical. This insensitivity is specific
to the incident spectrum in the production groups. The test with
frequency boundaries near the thermal peak still needs the edge term.

```sh
for f in diagnostics.csv conservation.csv h2_stages.csv export/frames.f32 export/frames.json export/track.csv
do
    cmp "$D/z19-bath-motion/$f" "$D/z19-bands-100/$f" || exit 1
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. -e '
using Titan
files(dir) = sort(filter(endswith(".h5"),readdir(joinpath(dir,"ck"))))
x,y = ARGS
@assert length(files(x)) == 27 && files(x) == files(y)
for name in files(x)
    a,c = load_checkpoint(joinpath(x,"ck",name))
    b,d = load_checkpoint(joinpath(y,"ck",name))
    @assert c == d && isequal(a,b) name
end' "$D/z19-bath-motion" "$D/z19-bands-100"
```

Both initial-flux experiments subsequently reached 151503009764.2541 s
in 26 steps. At this time the largest differences anywhere between
the two states were 1.96e−10 K in gas temperature and 8.94e−8 cm/s
in velocity. The [profiles](startup/differences.csv) and
[energy audit](startup/intervals.csv) show that the first-step
transient largely decayed in this comparison. An identical endpoint
alone could have missed the transient.

```sh
julia --project=. -t1 -O0 scripts/compare_clouds.jl --vary-initial=F "$D/startup-end" "$D/z19-bands-100" "$D/z19-bath-initial"
```

Without an option, the script requires exact initial equality. The
option records the [initial difference](startup/initial.csv) and
requires every other state field to agree exactly. Use the separate
first-step audit to verify that F is the predicted dipole.

## Outer radiation boundary

The VEF sweep returns g as the average direction cosine of the total
outgoing intensity. For isotropic incident light the inward hemisphere
has energy density E_bg/2 and signed flux −c E_bg/4. The net boundary
flux divided by c is therefore g(E−E_bg/2)−E_bg/4. The earlier formula
g(E−E_bg) applied the same direction cosine to both hemispheres. They
agree for g = 1/2 or a dark boundary.

At revision `2f693a1`, the constant-source sphere check above also
integrates the intensity at the surface. Giving both closures the
independent surface mean isolates the angular relation. The table
uses 256 shells and the same normalization as the interior check.

| τ | S | Reference H | Earlier H | Corrected H |
|---:|---:|---:|---:|---:|
| 0.01 | 0.5 | −0.001654233 | −0.001239648 | −0.001654481 |
| 0.01 | 2 | 0.003308466 | 0.002491536 | 0.003308962 |
| 0.5 | 0.5 | −0.058939721 | −0.043061726 | −0.058953911 |
| 0.5 | 2 | 0.117879441 | 0.098945873 | 0.117908641 |

Errors decreased at each doubling from 32 to 256 shells. All 45
checks in `test/test_thin_flux.jl` passed. This test isolates the
boundary equation. In a live step the outermost cell mean still
approximates the surface energy, and motion requires a frame
transformation.
