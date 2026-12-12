# Pressure support during cloud contraction

## Interval and provenance

Steps 87–132 continue from [the step 86 checkpoint](../first/latest.toml)
on a120310 with the same physical inputs and recorded compiler settings.
The [checkpoints](checkpoints.sha256) reached 4.20111 Myr. This control
uses the original last-cell inflow, moving background experiment and
single infrared group for H₂ transfer. Its [ledger](conservation.csv)
retains the old boundary work. The [central history](diagnostics.csv)
shows contraction from 7.67e−21 to 1.84e−17 g cm⁻³, still below the
protostar criterion. The [H₂ stages](h2_stages.csv) have maximum relative
and thermal discrepancies of 8.03e−7 and 9.41e−7 or less, respectively.
These measure the change on refreshing transport at the implicit stage.

Use the [pinned trial setup](../README.md). Start from a working copy of
the completed step 86 control. Preserve the original. The analysis script
runs against the saved exports and needs only the Python standard library.

```sh
PATH="$worker_dir:$PATH" bin/titan resume "$D/z19-freefall-100" --h2-tables "$T" --every 1 --snap 1 --steps 256 --until 284018400000000
python3 scripts/force_window.py "$D/z19-freefall-100" 86 132 > "$D/moments.csv"
```

## Time resolution

Eleven accepted steps exceed the reference free-fall time of a uniform
pressureless sphere at the final central gas density. The largest ratio
is 4.229 at step 112. That step spans 136,809 yr while the reference time
is 32,350 yr. The center grows denser by a factor 1.954 in this one step.
The controller's curvature estimate is 0.858. It cannot by itself establish
the accuracy of the state.

## Force measurement

The [face moments](moments.csv) use the contiguous central shells down
to one half of the central density. Repeating the measurement at one
quarter and three quarters checks sensitivity to this descriptive
choice. The contours play no role in integration. For every face shared
by two included shells, weight each stored signed acceleration by radius
times half the sum of the two shell masses. Divide each sum by the
magnitude of the corresponding gravity moment, including the dark halo.
Use the separately exported momentum sum for the net. The absolute
net column sums magnitudes before dividing. These are instantaneous
force moments. A full virial balance would also require surface terms
and the evolution of the moment of inertia.

| Central density fraction | Shells | Gas mass (M☉) | Peak Mach | Pressure / gravity magnitude | Net / gravity magnitude |
|---|---:|---:|---:|---:|---:|
| 0.25 | 75 | 13.057 | 0.0513 | 0.99904 | −0.01301 |
| 0.50 | 73 | 4.684 | 0.0356 | 0.99890 | −0.01142 |
| 0.75 | 71 | 1.458 | 0.0239 | 0.99963 | −0.01135 |

At the step 112 endpoint gas and turbulent pressure nearly balance
gravity on all three scales. Advection accounts for most of the
remaining inward momentum change. The net includes momentum transport
through a fixed volume. It is distinct from material acceleration.
Pressure support makes the pressureless time an imperfect guide to
collapse speed. The endpoint still needs a temporal refinement check.

The profiles store Float32 log radii, log enclosed masses and linear
accelerations. The weights use those reconstructed values for every term.
The sum of the rounded contributions differs from the separately
rounded total by at most 7.71e−8 of the gravity moment over 141 measurements,
within the sum of their Float32 rounding bounds. This checks consistency
of the decomposition. It cannot measure truncation error in the forces.

## Solver cost

The [solver rows](solver.csv) distinguish nonlinear retries from failures
of the time error test. Newton iterations count the returned stages.
GMRES counts include work during failed trials.

| Steps | Wall seconds | Newton iterations | GMRES iterations | Newton rejects | Error rejects |
|---|---:|---:|---:|---:|---:|
| 87–112 | 776.8 | 375 | 1723 | 3 | 1 |
| 113–117 | 287.8 | 93 | 2247 | 6 | 0 |
| 118–132 | 370.3 | 298 | 3047 | 3 | 0 |

The sudden decrease in accepted step size coincides with repeated
solver failures. Step 115 alone used 869 GMRES iterations across its
attempts. Its accepted curvature estimate was only 0.000599.
