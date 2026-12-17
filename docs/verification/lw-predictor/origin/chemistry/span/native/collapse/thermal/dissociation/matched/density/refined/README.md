# Refining the full Run 88 step 151 proposal

[Interval comparisons](results.csv) · [Separate process check](repeat.csv) · [Replays](refined.tar.xz) · [Original proposal](../later/README.md)

The integrated LW solver accepted 2,425,436,441.0932956 s from the
original step 150 checkpoint. Repeat this interval from the same
checkpoint in 2, 4 and 8 equal TR-BDF2 steps. Keep all physical inputs,
101 shells, H₂ transfers and tolerances. Each sequence starts with a
new workspace. Each substep has a duration cap and can still be
rejected by the native solver. Check that every cap was reached without
retries and that both parts of the endpoint clock agree exactly.

## Observed changes at equal physical time

| Steps compared | Max ΔT (K) | Max relative density change | Max absolute H₂ fraction change | Relative escaped H₂ energy change | Max LW energy change / peak |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 and 2 | 0.00787 | 6.20e-5 | 1.40e-5 | 1.11e-4 | 2.97e-5 |
| 2 and 4 | 0.00172 | 1.59e-5 | 3.48e-6 | 2.71e-5 | 7.00e-6 |
| 4 and 8 | 0.000428 | 4.02e-6 | 8.68e-7 | 6.68e-6 | 1.51e-6 |
| 1 and 8 | 0.00951 | 8.20e-5 | 1.84e-5 | 1.45e-4 | 3.83e-5 |

The finer solution sets each denominator. Density and temperature
fractions use local scales. Group energy uses the peak magnitude across
shells. Escaped H₂ energy sums the signed interval ledger in erg. The
final halving reduces the first four differences by factors of 4.01,
3.95, 4.01 and 4.05 respectively, consistent with second-order time
convergence over this interval. The eight-step solution has its own
discretization error. This cannot assess mesh error, sustained evolution
or response to a bright source.

The other table columns describe the finer run. Coupling and error are
the maximum accepted H₂ mismatch and normalized time estimate.
Imbalance divides the magnitude of the summed global energy residual
by the magnitude of summed boundary flux work. This ratio is 4.05e-9
for eight steps. The single step has a smaller ratio despite much
larger differences in the fields. Global closure alone would be a poor
time accuracy test here. The exposure column sums substep durations
times the maximum unshielded forward rate at each substep endpoint.
This is a sampled diagnostic. It cannot bound unsampled peaks.

## Repeatability

The first quarter step repeats the earlier capped 151 test in another
process. The physical inputs, clock, solver counts, H₂ records, gas,
chemistry and angular IR histories agree exactly. Radiation differs
slightly. The largest LW energy gap is 2.46e-11 of peak. The table
includes the low part in IR energy. The earlier process started before
the solver finished package compilation, and the later process started
afterward. Both allowed existing compiled modules. The cause of the
small difference has not been isolated. This comparison does not
certify bitwise restart across compilation environments.

## Reproduce

Follow the [later replay setup](../later/README.md) through extraction
of the source and single-step results. Use the same single-thread setup.

```bash
here="$d/refined"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/refined.tar.xz" -C "$root"
audit=(python3 -B test/check_lw_time_resolution.py)
"${audit[@]}" "$root/later/runs" "$root/refined/runs" | cmp - "$here/results.csv"
"${audit[@]}" --repeat "$root/later/runs" "$root/refined/runs" | cmp - "$here/repeat.csv"

work=$(mktemp -d)
julia --startup-file=no -t1 --compiled-modules=existing --project="$W" \
    test/angle_cloud_step.jl "$src" "$LIT" "$work/splits" split-151-2 split-151-4 split-151-8
"${audit[@]}" "$root/later/runs" "$work/splits"
"${audit[@]}" --repeat "$root/later/runs" "$work/splits"
```
