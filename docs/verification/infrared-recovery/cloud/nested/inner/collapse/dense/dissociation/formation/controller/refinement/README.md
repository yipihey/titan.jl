# Heating at the inner edge of the molecular envelope

**Shell 24 limits the timestep in all seven advances.** Its temperature
and hydrogen ionization show local second-order convergence in time.
The largest heating term is the artificial viscosity that spreads
compressive work over the mesh. The gravity correction and transport
through the shell are also substantial. Spatial resolution is the next
test of this result. The separate radiation exchange in some deeper
shells fails a consistency check even as gas temperatures converge.

[Step limits](limits.csv) · [Endpoint differences](differences.csv) ·
[Shell energies](shells.csv) · [Radiation groups](groups.csv) ·
[Stage samples](samples.tar.xz) · [Checksums](inputs.sha256)

## Fixed interval, fixed physics

All trials start at [Run 102 checkpoint 1651](../README.md), on the
same fixed spherical 101-shell grid. Each advances 37,718.54034459014 s.
The full step reproduces the saved state and all 13 maxima in the parent
test. The two refinements cap only the duration. Both words of the final
time agree exactly across trials. All advances used TR-BDF2 and closed
the coupled H₂ iterations without rejected steps. These are diagnostic
replays. The continuing calculation uses its original accepted solution.

| Steps | Final T in shell 24 (K) | Newton | GMRES | Escaping H₂ (erg) | Gross radiation residual (erg) | Largest local radiation ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10,345.69307 | 15 | 94 | 7.454489357 × 10⁴⁰ | 1.174 × 10³⁸ | 0.135 |
| 2 | 10,345.61137 | 20 | 126 | 7.454489361 × 10⁴⁰ | 3.429 × 10³⁸ | 0.192 |
| 4 | 10,345.59107 | 32 | 204 | 7.454489362 × 10⁴⁰ | 7.847 × 10³⁸ | 0.314 |

The maximum absolute difference across the grid fell from 0.081696 to
0.020303 K in temperature and from 1.60 × 10⁻⁶ to 3.98 × 10⁻⁷ in H⁺
fraction. Both maxima occurred in shell 24. The largest change in the
fraction of hydrogen nuclei in H₂ occurred in shell 25 and fell from
3.61 × 10⁻⁶ to 8.56 × 10⁻⁷. The raw differences are coarse minus fine.
Indices are one-based. Velocities use faces including the origin, in
cm/s. Other fields use shells, with density in g/cm³ and radiation
energy density in erg/cm³.

## Why the shell heats

At the end of the full step the molecular fraction jumps from 0.000195
in shell 24 to 0.672 in shell 25. Their temperatures are about 10,346
and 3,081 K. Inspect the boundary with `?run=run102&view=h2-front&step=1652`.
The history uses the shared face. Motion of that face index alone
cannot establish the shock speed.

The following values integrate the four-step replay in shell 24.
Positive terms supply gas energy. Subtracting the initial specific
internal energy times the continuity equation removes an arbitrary
reference energy from the transport balance. The net quantity is final
shell mass times the change in specific internal energy, measured in
a fixed shell through which gas flows.

| Term | Energy (erg) |
|---|---:|
| Artificial viscous heating | +6.474 × 10⁴¹ |
| Gas pressure work | +2.937 × 10⁴¹ |
| Convective flux convergence | +6.579 × 10⁴⁰ |
| Kinetic advection correction | +1.105 × 10⁴⁰ |
| Turbulent exchange | +2.727 × 10³⁸ |
| Radiation from storage, transport and work | −7.701 × 10³⁶ |
| Held H₂ loss | −2.873 × 10³¹ |
| Compatible gravity correction | −2.181 × 10⁴¹ |
| Internal energy advection | −7.419 × 10⁴¹ |
| **Net change including smaller terms** | **+5.808 × 10⁴⁰** |

The independent check reconstructs the two face mass fluxes, viscous
work, pressure work, convective heat and gravity correction at both
stages. The [gravity decomposition](../../transport/work/README.md)
attributes −2.140 × 10⁴¹ erg to the mismatch between mass transport
and force work in a locally uniform field, −4.108 × 10³⁹ erg to the
potential gradient correction and −7.176 × 10³⁶ erg to the quadratic
self-binding increment. The gravity column is the discrete correction
to the internal energy equation. It excludes gravity's direct work on
bulk motion. Its size and the viscous term warrant comparing adjacent
shells on a finer grid before assigning a physical heating rate.

Two EOS evaluations change only temperature while holding the other
inputs at their initial or final values. They give 1.974 and 1.978 × 10⁴⁰
erg. The ionization potential associated with the change in H⁺ contributes
3.477 × 10⁴⁰ erg relative to neutral H. These describe energy storage.
Counting them as extra heating would double count energy. Neither estimate isolates reaction
rates from transport. The EOS also includes other species, level
populations and nonideal terms.

## Limits of radiation diagnostics

The gross residual sums absolute, time-weighted radiation equation
residuals over stages, groups and shells. The local ratio divides the
shell sum by its endpoint radiation energy across all groups. Group 2
contributes the largest term at the peak on each step. A rising gross
sum can include more independent rounding or solver errors as the
number of stages increases. This test alone cannot identify the cause.

The gas plus continuum row cancels stiff local exchange analytically.
For each group, `exchange` is the direct material gain and `transport`
is that inferred from radiation storage, fluxes and work. Their signed
difference is the radiation residual. All values in groups.csv are
integrals in erg. The H₂ line term enters separately. In shell 24 on
four steps the two totals are −7.699 and −7.701 × 10³⁶ erg. In shell
20 they are −6.564 × 10³⁷ and −3.433 × 10³⁵ erg. Group 2 alone even
has opposite signs there. Direct exchange in shell 19 changes sign
under refinement. Do not infer a reliable local heating or cooling
rate there from the direct exchange.

The [single-group rounding test](exchange/README.md) isolates a jump
in the atomic source when the leading radiation energy changes by one
spacing. Two local corrections can reduce the integrated residual
while making the gas equation fail its own acceptance test.

The largest ratio of summed absolute gas residuals to the absolute
reference-adjusted energy change among shells 19–26 rose from
1.52 × 10⁻⁴ to 9.11 × 10⁻⁴. In contrast, every time-integrated combined
row in this sample has magnitude below 1.3 × 10²⁹ erg. Small combined
residuals cannot certify the separate radiation equations. This
interval supplies no evidence for relaxing the LW accuracy target.

## Reproduce

Use the [parent solver and table setup](../README.md#reproduce). Keep
Julia 1.12.6 at the production optimization level, one thread and one
BLAS worker. Run from the verification checkout with Python 3.12,
h5dump and h5diff. The probes instrument only these separate processes.
The archive contains the measured stage and step tables. Regenerate
the intermediate HDF5 states locally to avoid duplicating them in Git.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller/refinement
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/../replay.tar.xz" -C "$w" r102
export PYTHONPATH=scripts:test JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_controller.jl "$LIT" "$w/r102" "$w/trial" 1652
cmp "$w/trial/n1/peaks.csv" "$d/../peaks.csv"
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/measure_formation_controller.jl "$LIT" "$w/r102" "$w/trial" "$w/probe"
python3 -B test/check_formation_controller.py "$w/r102" "$w/trial" "$w/probe" "$w/check"
for x in "$w"/check/*.csv; do cmp "$x" "$d/${x##*/}"; done
```

The local `states.tar.xz` has SHA-256
`5e38f8db24a7e00a01bea0f2e331c575720cb8852b079825a72dc4a43c6a0c10`.
For a check without Julia, extract it and
`samples.tar.xz` into the same fresh directory as `r102` and run the
Python check directly. The verifier checks the complete control HDF5
state, the actual internal and endpoint samples, step decisions,
angular boundary fluxes and all 101 held H₂ losses per stage. It
compares mechanical terms over shells 19–26 and checks signed band
identities for all six groups. Runtime and allocation counters in
the samples depend on compilation and machine load.
