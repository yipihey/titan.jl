# Why the innermost pressure force differs

The first face away from the origin is at 2.0871 × 10⁹ cm. At
step 260 the outward gas plus turbulent pressure force exceeds
gravity by 4.63% there and by 2.06% at the next face. Both faces
are falling inward and speeding up. Their instantaneous velocity
rates divided by the local gravity magnitude are −0.10685 and
−0.10689. The central density is growing on a timescale of about
0.89 local free-fall times. Pressure support alone can misidentify
a collapsing core as a star.

## Momentum and mass

The [reconstruction](faces.csv.xz) uses the native endpoint evaluation
of the fixed mesh equations. This includes a fresh radiation snapshot,
so it is distinct from the finite step average. All quantities are
in cgs. Face i bounds shell i on the outside. The outer boundary is
excluded. The [source record](sources.csv) retains the checkpoint
digest and the small residuals of the two central boundary equations.
The radius and mass flux at the origin are zero. The recorded central
mass and velocity defects cannot change even the adjacent sums in
Float64.

Let M be half the sum of the two shell masses and J the arithmetic
mean of the two face mass fluxes bounding a shell, outward positive.
For the fixed face between L and R, dM/dt = J_L − J_R. The Eulerian
velocity rate is the momentum rate per mass plus −u (dM/dt)/M.
The [independent check](../../../../../../../../../../test/check_mixed_support.py)
reconstructs the limited mass and momentum fluxes, dual mass, pressure
difference and gravity including the specified dark halo. Across 6,336
faces, the largest gravity discrepancy is 1.84 × 10⁻¹⁴ relative or
less. The largest force closure discrepancy divided by the sum of
absolute accelerations is below 1.64 × 10⁻¹⁶.

## Uniform sphere tests

For uniform density and u = H r with H negative, continuity gives
dM/dt = −3 H M. The velocity advection term should be −H²r.
Writing a and b for the neighbouring radii divided by the current
face radius, Titan transports velocity at the arithmetic shell
midpoint. Inserting the spherical mass flux into the two momentum
fluxes and including the changing mass gives −C H²r, with

    C = 1.5 [(1+b³)(1+b) − (1+a³)(1+a)] / (b³−a³) − 3.

The [time series](summary.csv) compares C with the measured
−(advection + mass_term) r / u² in native units. On this mesh the
first two coefficients are 1.33692 and 1.11164. The two values of
u/r agree within 0.0032% throughout. The difference between
C u²/(r |g|) at the two faces predicts a pressure support difference
of 0.025781 at 260. The measured difference is 0.025615. Across
201–264 the largest absolute discrepancy is below 0.000238. This
supports a spatial discretization contribution. It does not establish
wall heating or measure the change in collapse time on a finer mesh.

A separate static sphere has P = P₀ − (2π/3)Gρ²r². Exact volume
averages inserted in the pressure operator give 1.04011 and 0.95751
times gravity at those faces. This is a different test and should
not be added to the infall prediction. Both tests use the native
radii, a uniform mesh and a mesh with abrupt spacing changes. Moving
the first radius inward while preserving the ratios leaves both
dimensionless coefficients unchanged. Any change to the transport
stencil must also account for the kinetic energy correction in the
gas equation. No solver terms have been changed.

## Reproduction

Use the [parent replay](../README.md#reproduction) through the
construction of the joined series in `$a`, using archived checkpoints
to reproduce container digests. Run from the repository root.

```bash
h="$OUT/support"
"${j[@]}" scripts/mixed_support.jl "${inputs[@]}" "$a" "$h" 200 201 264
python3 -B test/check_mixed_support.py 200 "$a" "$h" "$Y/boundary.toml" "$h/summary.csv"
xz -dc "$d/support/faces.csv.xz" | cmp - "$h/faces.csv"
for key in sources summary
do
    cmp "$d/support/$key.csv" "$h/$key.csv"
done
```
