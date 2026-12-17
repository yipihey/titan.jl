# Run 96 retry at 27,000 K

[All 29 gas checks](terms.csv) · [Solver work](cost.csv) ·
[Stage errors](curvature.csv) · [Matched profiles](profiles.csv) ·
[Angular checks](angles.csv) · [Source data](replay.tar.xz)

## Why the first attempt failed

Run 96 step 634 proposed 2,048.7903096853465 s. Newton converged
25 times at its first trapezoidal stage. Each time, a separate check
of the gas energy equation failed after the thermal correction. The
solver spent 117 GMRES iterations on this attempt and accepted half
the duration in 42 more. The next accepted step used 47 iterations
and reached the original target. All six radiation groups, line
transport, chemistry and convection stayed active.

The LW equation had the largest incoming weighted residual for 105
of the 117 discarded linear iterations. This locates a large residual
at the start of a solve. It does not establish which tolerance
prevented convergence. No update or residual check in the trace
failed on LW alone. At step 633 the H₂ fraction in shell 16 set
the time error. At the accepted step 634 it was He⁺ in shell 7.
The direct LW error was below 10⁻⁷ in both [estimates](estimates.csv).
The rejected stage never reached the time estimator.

For a combined temperature row recover the gas residual by subtracting
all six radiation rows. For a separate temperature row use the gas
residual directly. Divide its magnitude times the stage duration by
the permitted energy change, 10⁻⁶ m cₛ² in each shell. The maximum
must be at most one. After each correction, recompute the maximum
with one group contribution left out, holding the evaluated state
and combined row fixed. This measures sensitivity of the check only.
All actual steps use every term.

| Post-correction calculation | Range of maxima over 25 calls | Calls passing |
|---|---:|---:|
| Complete gas residual | 1.207–2.512 | 0 |
| Omit LW contribution | 1.207–2.511 | 0 |
| Omit IR contribution | 0.395–0.743 | 25 |

The largest group contribution at the worst shell was IR all 25 times.
The remaining four Newton solves on the shorter attempt passed after
correction. The replay reproduces the managed checkpoints, both clocks,
solver work and physical ledgers. [Heating sensitivity](heating.csv)
uses fixed gas as in the [earlier checks](../README.md). Fifteen shells
now exceed the 10,000 K shielding diagnostic range. An apparent small
dissociation rate there cannot establish that the hot field is harmless.

## An offline numerical experiment

Begin at checkpoint 633 in every case and target the exact two-word
clock of 635. Reuse the [diagonal proposal](../../../../../protostar/exchange/README.md)
with the original positivity, update, merit, radiation residual,
convection, gas, angular and line checks. Group 1 requires a two-word
addition to its energy density. A failed proposal leaves the ordinary
fallback intact. The optional trial is local to each replay process.
It does not rewrite a checkpoint or alter the running solver.

* **original** uses the recorded steps.
* **other** tries a correction in groups 2–6 in every shell.
* **ir** additionally includes group 1.
* **recovery** offers the IR-inclusive update only inside the existing
  gas recovery path. It keeps the original choice of eligible shells
  and retries the standard proposal if the candidate fails.
* **half** and **quarter** use the full IR proposal with respectively
  one and two requested subdivisions per recorded step. The controller
  can still shorten steps or reject attempts.

| Trial | Accepted steps | Retries | GMRES | Absolute radiation residual (10³⁶ erg) | Peak shell ratio |
|---|---:|---:|---:|---:|---:|
| original | 2 | 1 | 206 | 7.15 | 25.59 |
| other | 2 | 1 | 201 | 7.44 | 23.93 |
| ir | 1 | 0 | 47 | 3.30 | 18.89 |
| recovery | 1 | 0 | 49 | 3.20 | 16.77 |
| half | 2 | 0 | 84 | 3.54 | 8.95 |
| quarter | 20 | 5 | 634 | 3.71 | 4.85 |

GMRES counts include rejected attempts. Wall times include different
amounts of compilation. The final columns integrate absolute radiation
equation residuals with the stage durations and quadrature weights. The
ratio divides each shell's integral by its stored radiation energy at
the end of that step. This measures equation balance. It cannot measure
the error in the final profile. Even with the improvement, large ratios
remain. The independent ray integration found no negative directional
energies and a maximum angular versus scalar energy discrepancy below
4.34 × 10⁻¹² relative to the scalar field. Agreement within a stage
cannot establish convergence in time.

## Interpretation and next test

The recovery trial avoided the retry and used 76% fewer linear iterations
at the same physical time. It gave a temperature profile within
7.28 × 10⁻¹² K of the broader IR proposal. On the two original step
durations the broader proposal differed from the original calculation
by at most 4.26 × 10⁻¹¹ K and 2.56 × 10⁻¹⁵ in H₂ fraction. This
isolates the numerical correction from the effect of taking a larger step.

Between one and two accepted steps the largest temperature difference
was 0.0710 K. Between two steps and the finer adaptive schedule it was
0.0204 K. The corresponding differences in H₂ fraction fell from
3.84 × 10⁻⁶ to 1.11 × 10⁻⁶. In contrast, the maximum IR flux difference
divided by the coarser peak rose from 0.0823% to **3.14%**. The latter
maximum was at face index 32, between shells 31 and 32.

The finer replay first took three steps of 512.198 s. The next controller
proposal of 511.025 s would have left a small remainder before the target,
so the offline scheduler tried half the remaining interval, 256.099 s.
After four rejections it accepted 12.646 s. All 20 accepted time estimates
reconstructed exactly from the archived stages. IR energy led at shells
31, 32, 38 and 40. This evidence concerns accepted estimates only. The
sum of absolute step energy imbalances also grew from 8.94 × 10³⁴ erg
to 6.22 × 10³⁵ erg with the finer schedule, compared to 4.04 × 10³⁹ erg
of escaping line energy. Neither a convergence order nor an end-to-end
speedup follows from these replays.

Keep LW fully coupled at present accuracy. Test the conditional IR
correction over a longer interval with independent resolution in
radius and time, checking the luminosity and absorption across these
faces. Separate effects of target clipping from the free controller.
All changes in this experiment live in verification scripts.

## Reproduce

Use the [same project and tables](../README.md) with Python 3.11+,
HDF5 tools and Julia 1.12.6. The archive has the actual stage states,
checksummed reference inputs and two independent traces. The status
file in the reference slice supplies only the zone count. The step
numbers come from the pinned checkpoints and ledgers. The script
checks the conserved quantities, line budgets, angles, and two-word
times before comparing radial profiles.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history/hot/retry
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/replay.tar.xz" -C "$w"
(cd "$w/r96" && shasum -a 256 -c pin/prefix.sha256)
python3 -B test/check_lw_limits.py "$w" "$w/summary" "$w/observe"
python3 -B test/check_lw_roundoff.py "$w/observe/errors.csv" "$w/summary/roundoff.csv"
python3 -B test/check_lw_components.py "$w/r96" "$w/observe" "$w/summary/heating.csv"
python3 -B test/check_lw_retry_terms.py "$w/r96" "$w/thermal" > "$w/summary/terms.csv"
for f in steps estimates heating terms roundoff; do cmp "$p/$f.csv" "$w/summary/$f.csv"; done
python3 -B test/check_lw_ir_retry.py "$w" "$w/check"
for f in windows cost profiles angles; do cmp "$p/$f.csv" "$w/check/$f.csv"; done
```

For fresh trials, set X to the pinned solver checkout `6607545c`
and LIT to the verified table directory. Use the same shell after the
previous commands. Each trial runs in a separate process. Compare
the new ledgers and profiles using the checker below.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --compiled-modules=existing -t1 --startup-file=no --project="$X")
r="$w/r96"
cases=("$r" r96 633 "$r" r96 634)
"${cmd[@]}" test/lw_limits.jl "$LIT" "$w/new" "${cases[@]}"
"${cmd[@]}" -O1 test/lw_hold.jl "$LIT" "$w/new/hold.csv" "${cases[@]}"
"${cmd[@]}" -O1 test/lw_exchange_components.jl "$LIT" "$r" "$w/new/components.csv" 633 634
diff -r "$w/new" "$w/observe"
"${cmd[@]}" test/thermal_retry_trace.jl "$r" "$LIT" "$w/new-thermal" 634
python3 -B test/check_lw_retry_terms.py "$r" "$w/new-thermal" | cmp - "$p/terms.csv"
for arm in all ir recovery refined; do
    "${cmd[@]}" -e '
        include("test/continuum_trial.jl")
        @assert Base.isprecompiled(Base.PkgId(Titan))
        arm,lit,root,out=ARGS
        install_trial(;ir=(arm!="all"),recovery=(arm=="recovery"))
        bins=arm=="refined" ? [1,2] : [1]
        refine_window(lit,root,out,633,635,45,bins; control=false,final_only=(arm!="refined"),
                      radiation_budget=true,observe_step=save_stage)
    ' "$arm" "$LIT" "$r" "$w/new-$arm"
done
"${cmd[@]}" test/lw_retry_curvature.jl "$LIT" "$r" "$w/new-refined/bins-2" "$w/rebuilt.csv"
cmp "$p/curvature.csv" "$w/rebuilt.csv"
mkdir "$w/fresh"
cp -R "$w/r96" "$w/fresh/r96"
for arm in all ir recovery refined; do mv "$w/new-$arm" "$w/fresh/$arm"; done
python3 -B test/check_lw_ir_retry.py "$w/fresh" "$w/again"
for f in windows cost profiles angles; do cmp "$p/$f.csv" "$w/again/$f.csv"; done
```
