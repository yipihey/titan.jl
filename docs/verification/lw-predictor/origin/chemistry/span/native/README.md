# Does weak Lyman–Werner radiation slow the native cloud?

**The answer changes later in collapse.** In the [three-body formation
interval](collapse/README.md), LW alone exceeded the ordinary update
criterion on 19 corrections at step 83. The comparison below covers
the earlier, more dilute cloud.

**Keep the native timestep and Newton tests.** Removing group 3 from
the maximum of the recorded timestep errors changes zero of 88 estimates,
including both rejections. Across 680 accepted Newton updates within
these attempts, LW never exceeded the ordinary update tolerance alone.
This test does not measure the cost of evaluating opacities or the
effect of LW rows on the coupled linear solve.

These are blue z = 19 experiments on the 20,000 solar mass gas cloud
with a fixed halo, fitted core pressure, inflow, convection and turbulent
mixing enabled, compatible gravity work, six radiation groups, experimental
transient IR, CIA and coupled H₂ lines. They use the native Eulerian
solver at `120003318eaebd428f903c4f692fac9b82441a35`. The configuration
differs from the [moving-shell tests](../README.md). These early cloud
runs do not reach a protostar or test a bright source turning on.

| Explorer run | Years | Accepted steps | Error retries | Newton updates including retries | LW largest | Step wall time (s) | Peak process GiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [70, 100 shells](z100.csv) | 0–100,000 | 34 | 0 | 265 | 18 | 216.07 | 2.96 |
| [71, 71 shells](z71.csv) | 0–100,000 | 34 | 0 | 265 | 28 | 88.94 | 1.62 |
| [72, continuation of 71](z71-1M.csv) | 100,000–1,000,000 | 18 | 2 | 150 | 28 | 56.12 | 1.53 |

Step times sum solver.csv wall_s in the original single-threaded runs.
Compilation, caches and shared load differ. The samples do not establish a
grid speedup. RSS includes Julia. The two initial histories share
exactly the same durations. Each had 15 estimates led by D⁺, 15 by HD
and four by density. The maximum LW estimate was 4.34 × 10⁻¹³ or less,
at most 2.12 × 10⁻⁸ of the maximum in any of those steps. This solver
uses a floor of 5% of total radiation energy density in each group's
logarithmic error estimate. It still evolves the faint bands.

The [continuation attempts](attempts.csv) include both trials at steps
40 and 45. Density led 17 estimates, velocity three. The rejected
density errors were 1.48373 and 1.41003 against the solver's 1.2 limit.
The LW terms were 2.37 × 10⁻¹³ and 1.67 × 10⁻¹³. The 135 Newton
updates on accepted attempts and 15 on retries all enter the table.
For the full 71-shell lineage the integrated escaping line energy was
2.80830 × 10⁴⁶ erg. The central temperature, density and fraction of
hydrogen nuclei in H₂ ended at 186.534 K, 6.33823 × 10⁻²¹ g cm⁻³
and 0.00122306. Inflow raised the gas mass to 20,503.2 solar masses.

## Interpretation and checks

- The [offline observer](../../../../../../../test/native_cloud_lw.jl)
  measures the native TR-BDF2 error terms, including each radiation
  band separately. It records every adopted Newton correction before
  the trial state is copied. Zeroing just the LW energy and flux
  increments in a diagnostic copy gives the other variables' maximum.
  The two maxima must reproduce the actual update norm exactly.
  The observer also splits the final-weight residual of each trial.
  No modified increment reaches the solver.
- The [verifier](../../../../../../../test/check_native_cloud_lw.py)
  checks chronology, stage lengths, attempt counts, configuration,
  source hashes, and checkpoint values against explorer fields.
  `lw_only_update` counts cases with only LW above 10⁻⁶.
  `lw_only_residual` counts cases with the ordinary update small
  enough and only LW exceeding the ordinary final residual cap of 10⁻⁵.
  Both are zero. These diagnostics do not simulate alternative line
  searches, rescue criteria, or a different angular solver.
- At accepted endpoints `max_lw_share` is the largest absolute net LW
  channel rate divided by the sum of absolute net H₂ channel rates in
  that shell. It stayed below 4.51 parts per million. The analogous
  central value stayed below 3.26 × 10⁻⁸. These quantities can hide
  cancellation within a channel. The endpoint forward coefficient
  in s⁻¹ uses the highest group energy and unit shielding factor.
  It cannot bound an unresolved flash between output times.
- Both meshes begin at zero radius. The 71-shell mesh places the first
  outer face at the old face 30 radius to resolve pressure differences
  above floating-point noise. Initial pressure opposed 73.42% of gravity
  there, versus zero at the original tiny first face. Over the first
  34 accepted frames the largest absolute net acceleration relative to
  local gravity at the first face was 0.450 or less versus 278.3 on the
  tiny sphere. These instantaneous accelerations in cm s⁻² are at
  different radii. At 100,000 years the central temperatures agree to
  3 × 10⁻¹⁰ K. This comparison does not establish spatial convergence.
- For disproportionate LW work in the moving solver, use the
  [tested physical checks](../../../README.md) and the
  [outward predictor](../README.md) as an experiment. Check unshielded
  destruction, heat, force, incoming illumination and transport through
  neighboring shells. Retain a full coupled check before accepting.
  A fixed age switch could miss an early pulse. A faint field can still
  affect the thermal balance.

## Reproduce

The archives contain the native solver source snapshots, exact inputs,
provenance, checkpoint series, ledgers, binary profiles and the observer's
two tables per run. The externally supplied H₂ and CIA tables are identified
by their digests. Use Python 3.11+ and HDF5 command line tools from the
verification checkout. Extraction into an empty directory suffices for
the following comparisons.

```sh
export PYTHONPATH=scripts
d=docs/verification/lw-predictor/origin/chemistry/span/native
root=$(mktemp -d)
(cd "$d" && shasum -a 256 -c archive.sha256 continuation.sha256)
tar -xf "$d/cloud.tar.xz" -C "$root"
tar -xf "$d/continuation.tar.xz" -C "$root"
for n in 100 71; do
    python3 -B test/check_native_cloud_lw.py "$root" "$n" | cmp - "$d/z$n.csv"
done
python3 -B test/check_native_cloud_lw.py "$root" 71 --branch | cmp - "$d/z71-1M.csv"
python3 -B test/check_native_cloud_lw.py "$root" 71 --branch --attempts | cmp - "$d/attempts.csv"
```

For fresh runs set `IR` to the clean solver checkout above, `LIT` to
the v1 table directory, and use Julia 1.12.6 with the existing package
cache. Keep both paths absolute. Start from the verification checkout.
Wall times and memory depend on the machine.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
root=$(mktemp -d)
for n in 100 71; do
    inner=0.03
    if [ "$n" = 71 ]; then inner=53.855921754125774; fi
    "$IR/bin/titan" run z19 --existing-cache --cloud-msun 20000 --nz "$n" \
        --inner-rsun "$inner" --rtol 0.005 --compatible-gravity-work \
        --h2-tables "$LIT" --cia --transient-ir --support-msun 72.48364088190752 \
        --h2-iteration secant --every 1 --snap 1 --steps 256 --wall 5400 \
        --until 3.15576e12 --out "$root/z$n"
    julia --startup-file=no --project="$IR" --compiled-modules=existing \
        test/native_cloud_lw.jl "$root/z$n" "$LIT" "$root/trace$n"
    python3 -B test/check_native_cloud_lw.py "$root" "$n" --replay > "$root/z$n.csv"
done
"$IR/bin/titan" branch "$root/z71" --out "$root/z71-1M" --existing-cache \
    --h2-tables "$LIT" --every 1 --snap 1 --steps 256 --wall 5400 --until 3.15576e13
julia --startup-file=no --project="$IR" --compiled-modules=existing \
    test/native_cloud_lw.jl "$root/z71" "$LIT" "$root/trace71-1M" branch
python3 -B test/check_native_cloud_lw.py "$root" 71 --branch --replay > "$root/z71-1M.csv"
```

The full replay checks HDF5 datasets and attributes with h5diff at
every stored step, including the shared checkpoint. It compares physical
ledgers, stage logs and binary profiles byte for byte and all solver
columns except elapsed wall time. These checks passed for the three runs.
The restart additionally checks the pinned parent file and source identity.
