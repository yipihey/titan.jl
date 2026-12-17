# Lyman–Werner accuracy in the dense cloud

[Time estimates](estimates.csv) · [Newton tests](steps.csv) · [Frozen response](trace/hold.csv) · [Work](work.csv) · [State differences](profiles.csv) · [Exposure](exposure.csv)

Run 96 includes LW angular preconditioning. The two probes start
independently from checkpoints 311 and 327. Both controls reproduced
the saved endpoints exactly, including the timestep controller. The
inputs are archived [here](inputs.tar.xz) and the linear trials
[here](linear.tar.xz). The full run is unchanged.

| Step | Duration in s | Peak time term, central density | Peak LW term | Peak unshielded exposure | Peak shielded exposure |
|---:|---:|---:|---:|---:|---:|
| 312 | 3.857 × 10⁸ | 0.8463 | 1.63 × 10⁻¹³ | 5.53 × 10⁻⁹ | 4.67 × 10⁻¹⁴ |
| 328 | 1.839 × 10⁸ | 0.8110 | 8.99 × 10⁻¹⁵ | 7.49 × 10⁻⁹ | 2.23 × 10⁻¹⁴ |

The time controller accepts through 1.2. Each energy group has a
logarithmic offset of 5% of total radiation energy at the endpoint
with the existing lower bound on total energy. LW never led a
Newton correction in 66 updates. It never failed the ordinary residual
cap alone after a small update. The independent [earlier traces](../README.md)
include cases where LW led without determining convergence.

Exposure is Δt times the largest endpoint forward rate per molecule,
assuming linear interpolation in rate. An interior pulse could exceed
this estimate. Python independently computes the inclusive outward
column, shielding and rate coefficient. In the fixed-gas calculation,
using the previous LW field at the new endpoint changed the local
forward exposure by at most 5.00 × 10⁻¹⁹, heating integrated over Δt
by at most 7.67 × 10⁻¹⁹ cₛ² per unit mass and interior impulse per
unit mass by at most 3.41 × 10⁻²² cₛ. No such field was accepted.

## Linear solver experiment

The relative weights of very weak radiation rows in Newton use an
energy scale of 10⁻¹⁰ times total radiation energy and the corresponding
flux scale on faces. For the LW energy and flux rows only, try 0.05
in place of 10⁻¹⁰ inside GMRES. This deliberately large change uses
the time estimator's offset fraction as a stress test. It changes the
inner product and the associated norm for choosing the linear tolerance.
It preserves the angular preconditioner, Jacobian, Newton merit, line
search, final nonlinear tests, line closure and time error checks.
The two trials start with the same timestep proposal and an empty line
cache. The experiment has a time cap at the original endpoint.

All 101 LW energies and 102 fluxes had smaller linear weights at
every assembly. Both runs used exactly the same iteration counts.

| Step | Newton | GMRES | Line transfers | Control s | Reduced LW weight s |
|---:|---:|---:|---:|---:|---:|
| 312 | 31 | 129 | 14 | 34.92 | 35.04 |
| 328 | 35 | 169 | 16 | 41.88 | 41.83 |

These timings exclude a separate warmup and include the weight
observer in the modified solve. There were no retries. The peak
temperature difference was 1.33 × 10⁻¹⁰ K or less and the largest
difference in hydrogen fraction bound in H₂ was 1.56 × 10⁻¹⁵ or
less. The largest LW energy difference divided by the reference
peak was 4.14 × 10⁻¹². This experiment measures the effect of
relaxing the linear accuracy requirement. Angular transport and the
LW preconditioner still cost work.

## Accuracy policy

For a cheaper predictor, bound the stage-integrated exposure error
∫|δk| dt in each shell. With a fixed upper bound on the rate error
this is at most Δt max |δk|. Multiplication by an upper bound on
x(H₂) over the interval gives a direct abundance error allowance in
the same units as x. Include molecules that form during the step.
Cumulative errors across skipped updates must fit the remaining
abundance budget. For example, for a single step and an accurately
bounded rate history, an allowed fractional loss error of 10⁻⁶
implies Δt max |δk| ≤ 10⁻⁶. This illustrates the existing line
coupling scale. A per-step example gives no global error guarantee.

Require corresponding bounds for the integrated heating and force.
Use a fully coupled update if bounds are unavailable, if a radiation
front can cross the interval or if shielding is outside its tested
range. Retain the energy balance, flux and transport checks. The
[hot core](../README.md) exhibits a large heating response even
with small direct destruction. The two endpoint probes here cannot
certify a switch at any particular temperature or time.

Keep the current LW checks. The separate [H₂ cooling test](../../../z19-wide/three-body/hd-cycle/join/intersection/results/start/coupling/seed/README.md)
identifies repeated formal line solutions as a more promising target
for this phase and quantifies the energy cost of faster convergence.

## Reproduce

Use Python 3.11+ and the HDF5 command line tools in the verification
checkout. For Julia regeneration set X to the instantiated, precompiled
solver at `6607545c565d626c57a2536a90d3b4e5048c1388` and LIT to the H₂ and
CIA table directory used in the run. Use Julia 1.12.6 and a fresh work
directory. Timing and memory samples will vary.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256 linear.sha256)
tar -xJf "$p/inputs.tar.xz" -C "$work"
tar -xJf "$p/linear.tar.xz" -C "$work"
s="$work/lw-limits"
root="$s/r96"
python3 -B test/check_lw_limits.py "$s" "$work/check" "$p/trace"
python3 -B test/check_lw_linear.py "$root" "$work/linear" "$work/result" --history "$p/history/endpoints.jsonl.gz"
for f in steps estimates; do cmp "$p/$f.csv" "$work/check/$f.csv"; done
for f in work profiles exposure; do cmp "$p/$f.csv" "$work/result/$f.csv"; done
```

Regenerate the nonlinear observer and the independent linear experiment
with the original solver in the same shell.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
cases=("$root" r96 312 "$root" r96 328)
"${cmd[@]}" test/lw_limits.jl "$LIT" "$work/trace" "${cases[@]}"
"${cmd[@]}" -O1 test/lw_hold.jl "$LIT" "$work/trace/hold.csv" "${cases[@]}"
diff -r "$p/trace" "$work/trace"
"${cmd[@]}" test/lw_linear.jl "$LIT" "$root" "$work/trial" 312 328
python3 -B test/check_lw_linear.py "$root" "$work/trial" "$work/test"
for f in profiles exposure; do cmp "$p/$f.csv" "$work/test/$f.csv"; done
```
