# Three stellar assertions depend on a radiation pressure quadrature error

[Nested mesh tests](balance/README.md) separate the first-face pressure
deficit from bulk contraction at fixed time. The Newtonian star's rms
contraction decreases by a factor of about four per doubling of resolution.

The full regression run on solver `c65077b5` stopped in the 100-zone
benchmark suite. That suite passed 93 checks and failed three. Tests
after it were not executed in this run. The isolated stellar cases
gave the same physical values on its parent `82909445`. Both use
Lagrangian meshes without the optional cloud gas correction or H₂
transfer. The origin of the failure matters for interpreting either
contraction test as a predictor of stellar death.

## Controlled comparison

The test uses the existing 100-zone polytropes and all original
assertions from sections 8.5b and 8.6. Change only the integration
of the second angular moment in the open spherical transfer solver
inside a separate Julia process. Preserve the incident radiation,
flux quadrature, hydro solver, luminosity and force equations,
nuclear network, targets, controller and stopping conditions.

| Quantity | Current | Historical pressure rule |
|---|---:|---:|
| Newtonian central density ratio at 15,000 s | 1.00542 | 2.46704 |
| 1PN central density ratio at 15,000 s | 1.05677 | 2.59882 |
| Newtonian first crossing of 1.5 | Unreached | 167.36987 s |
| 1PN first crossing of 1.5 | Unreached | 167.36520 s |
| C/O core peak infall speed by 3 s | 4.778 km/s | 1,158.797 km/s |
| C/O core central density ratio | 1.00462 | 1.90875 |
| C/O core central temperature ratio | 1.00138 | 1.20839 |
| Remaining central oxygen relative to initial | 0.999957 | 0.987992 |

The historical pressure rule alone restores the crossing, ordering
and speed assertions. It changes how many steps the integrator takes,
so there are more per-step assertions. The current stellar subset
passes 41 and fails three. The historical subset passes all 97.

## Independent check

For isotropic intensity, the integral of μ² from zero to one is 1/3.
The spherical solver stores intensities relative to an isotropic bath.
The thick test sets the source to twice that bath. On the first
half-shell, the previous trapezoidal integral of μ² on the two angular
endpoints gives 1/2 for the excess. The background contributes 1/3,
so the pressure-to-energy ratio becomes (1/2 + 1/3)/2 = 5/12. The
25% excess remains even at 400 shells. The exact integral of μ² times
the interpolated intensity, introduced in `b5cfe150`, recovers 1/3
on 100, 200 and 400 shells to within 3.34e-16 across the grid.

The two supermassive-star crossing times in the historical calculation
differ by only 0.0047 s, inferred by interpolation of accepted steps.
The initial proposal is 100 s. This timing comparison needs a separate
time convergence study. The old rule also fails the independent isotropy
test. Keep the corrected quadrature. Neither model supplies a calibrated
stellar death criterion. The next check is a resolution study of the
initial radial force balance and the subsequent contraction at fixed
physical times, with the same mass and entropy profiles. Leave the
three existing failures visible until independent expectations are
established.

## Reproduce

Use Julia 1.12.6, the instantiated and precompiled solver J at
`c65077b53d199de2a43b4af495bbd7a31755e6ea`, and the verification
checkout as working directory. The first command deliberately exposes
the three failures. Use separate processes. The full test command
stops at the first failing top-level suite.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no --compiled-modules=existing -t1 --project="$J")
"${cmd[@]}" test/stellar_quadrature.jl native
"${cmd[@]}" test/stellar_quadrature.jl trapezoid
(cd "$J" && "${cmd[@]}" test/runtests.jl)
```

[Current angular limits and stellar results](native.txt) ·
[Historical pressure comparison](trapezoid.txt) ·
[Parent solver stellar results](parent.txt). The excerpts preserve
the physical output. Timings, machine paths and stack traces are omitted.
