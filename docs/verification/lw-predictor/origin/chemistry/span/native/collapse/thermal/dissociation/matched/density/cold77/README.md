# A cold, pressure-supported interval

[Time comparisons](results.csv) · [Effect of changing the solver](solver.csv) · [Checkpoints and ledgers](cold77.tar.xz)

This is an independent experiment from the gas-checked control at step
76. The original solver at 204d15a4 took a single step of
1.9921075532789834e12 s. At its endpoint the peak density was
1.86e-17 g cm⁻³. The interval spans 4.09 uniform gas free-fall times
evaluated at that density, using √(3π/(32Gρ)). That comparison motivates
a refinement test. It omits pressure forces and the halo. The density
increases during the interval and the endpoint free-fall time alone
does not determine an appropriate timestep.

## Solver change at fixed duration

The [new solver](../integrated/README.md) takes the original proposal
without retry. Accepted Newton iterations fall from 27 to 14 and
linear iterations from 172 to 56. The two estimates of the normalized
time error agree to 2e-11. The largest temperature gap is 8.84e-11 K
or less, and the largest absolute H₂ fraction gap is 8.60e-16 or less.
The peak LW energy falls from 6.21e-24 erg cm⁻³ in shell 63 to
1.64e-24 erg cm⁻³ in shell 89. The maximum absolute LW difference is
94% of the control peak. Neither radiation profile is established as
accurate by convergence of the gas.

## Time resolution with the angular correction

As in the [step 151 study](../refined/README.md), repeat the same
proposal in equal subdivisions. All steps reach their requested
durations. Endpoint times agree in both parts of the clock.

| Steps | Max ΔT (K) | Max relative density change | Max absolute H₂ fraction change | Relative change in escaped H₂ energy | Max LW energy change / finer peak |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 and 2 | 0.419 | 0.00245 | 3.79e-6 | 3.38e-4 | 0.358 |
| 2 and 4 | 0.102 | 0.000718 | 8.81e-7 | 7.84e-5 | 0.100 |
| 4 and 8 | 0.0271 | 0.000161 | 2.13e-7 | 1.89e-5 | 0.438 |
| 1 and 8 | 0.539 | 0.00331 | 4.89e-6 | 4.35e-4 | 0.456 |

Temperature, density, H₂ and escaped energy differences shrink with
each halving. The LW difference increases on the last halving. The
sum of the maximum unshielded forward rates sampled at the eight
endpoints times their durations is 4.13e-8. These small instantaneous
rates cannot certify the spatial shape of a faint field. Nor do they
test heating by a luminous source or bound an unresolved pulse.
The one-step density and temperature differences relative to eight
steps are below the configured 0.005 relative time tolerance here.
No additional free-fall cap is introduced on the basis of this test.

## Reproduce

Use the [integration environment](../integrated/README.md). Set W to
fe3be015bff6e7c7f45a4fc8ef4a31a29c8a448f. Use the verified H₂ and
CIA tables and one thread.

```bash
here="$d/cold77"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/cold77.tar.xz" -C "$root"
src="$root/cold77/control77"
runs="$root/cold77/runs"
(cd "$src" && shasum -a 256 -c ../control77.sha256)
audit=(python3 -B test/check_lw_time_resolution.py --step 77 "$src")
"${audit[@]}" "$runs" | cmp - "$here/results.csv"
python3 -B scripts/compare_cloud_states.py --precond-lw \
    "$src/ck/ck_000000077.h5" "$runs/1-free-77/ck/ck_000000077.h5" | cmp - "$here/solver.csv"

work=$(mktemp -d)
julia --startup-file=no -t1 --compiled-modules=existing --project="$W" \
    test/angle_cloud_step.jl "$src" "$LIT" "$work/runs" free-77 split-77-2 split-77-4 split-77-8
"${audit[@]}" "$work/runs"
```
