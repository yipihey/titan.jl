# Testing IR storage on an illuminated fixed sphere

The [thermal turn-on test](turnon.md) and [red cloud control](coupled.md)
motivate an optional change to the group 1 angular solve. Keep the
initial gas, regular central sphere, prescribed inflow, incident
blackbody, chemistry, H₂ lines and convection intact. Do not suppress
an outgoing sound wave. A useful test distinguishes the evolution of
that wave from delayed energy errors in the innermost shells.

## Numerical experiment

Use `bin/titan run eulerian --transient-ir` or the corresponding fixed
z19 problem. The option defaults off. The initial lab-frame field must
equal the incident bath. Subsequent checkpoints must contain the angular
history. A stationary checkpoint cannot supply it. On a mesh of n
shells this adds 16 n(n+1) bytes of double precision data per state,
643,200 bytes at n = 200. Each annulus intersects the sphere in inward
and outward half chords. Store each mean deviation from the bath and
its rounding remainder. The mean path is intersection volume divided
by projected area. The central ray bundle turns continuously at its
tangent point. No face flux enters at the origin.

At a stage of length dt solve for Iθ in units of 4πI/c, relative to
the incident bath B. With h = c θ dt and isotropic effective source q,

    dIθ/ds + (χ + 1/h) Iθ = q + Iold/h.

Use the exponential solution to obtain both outgoing and path-mean
intensity. Sum opposing beam differences to form face luminosity.
The energy row and flux constraint use the same lab-frame luminosity,
including advection, pressure work and the incident group edge term.
The source contains the existing continuum, net group losses, scattering
and force work. Scattering and analytic molecular absorption multiply
the difference between evolved energy and angular mean when integrated.
These terms cancel at agreement. Resolved H₂ line escape remains separate.

TR-BDF2 first computes the implicit midpoint and recovers the endpoint
by extrapolation. The second solve uses exactly the same BDF2 history
weights as the hydrodynamics. A negative total directional mean at a
physical endpoint rejects the stage. A negative departure from B is
permitted. Solver retries restore the previous angular history. The
other groups retain their previous moment equations. Static angular
flux factors computed for group 1 are reference quantities only.

## Validation and limitations

Run the following from this checkout with the same single-thread Julia
environment as the [red control](coupled.md#reproduction).

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_transient_ir.jl
python3 -B test/test_cloud_states.py
```

On the unit sphere with τ = 1 at t = 0.25, the exact central excess
is 1 − exp(−0.25). Using 64 shells and 4, 8 and 16 equal steps gives
absolute errors 3.0941e−5, 7.7116e−6 and 1.9251e−6 in bath units.
Maximum shell balance errors are below 1e−16 in these tests. The
moving-gas test compares the evolved energy with independently summed
stored means and checks exact continuation with a fresh solver workspace.

For an archived run use `scripts/cloud_prefix.py RUN LAST DIR --extend`
to pin the accepted interval. Run `scripts/cloud_angular_storage.jl RUN
DIR/prefix.sha256 LAST` in the solver project to report the signed gap
(evolved minus angular energy, divided by B) per checkpoint. Compare
shared checkpoint fields with `scripts/compare_cloud_states.py
--transient-ir REFERENCE TRIAL` at equal clocks. Use a separate replay
of the saved medium to test sensitivity to angular and time resolution.

This is a thin-cloud experiment. Isotropic effective emission with the
correct integrated source does not establish angular accuracy for
moving, optically thick matter. Direction-dependent velocity effects,
the diffusion limit, timestep control of angular history, and consistency
of boundary work in the diagnostic ledger still need validation. A
small global energy error cannot establish local accuracy.
