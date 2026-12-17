# What sets the speed of Runs 96 and 97?

**Keep the LW heating, force, chemistry and transport checks.** The
controller already uses a common offset of 0.05 times the endpoint
total radiation energy (subject to a floor on the total) in the three
logarithms for each band. As a band fades, the error measure approaches
an absolute measure scaled to total radiation. An LW-only relaxation
would change none of the time decisions below.

## A costly cold step

Run 97 step 347 reaches 1,198 K centrally. Starting separately from
checkpoint 346, the warmup and control each reproduced all fields and
the controller exactly. Central density set a normalized error of
0.524. The LW maximum was 2.35 × 10⁻¹³ in shell 62. The comparison
changes only the metric used to find an approximate Newton direction
with GMRES. It increases the scale floor from 10⁻¹⁰ to 0.05 of total
radiation energy for LW, with the corresponding factor of c on face
fluxes. All 101 energy weights and 102 flux weights decreased on each
of 35 calls. The nonlinear residual, update, line search, final
transport and timestep tests retain their original weights.

| Warmed comparison | Original | Weaker LW weight |
|---|---:|---:|
| Linear iterations | 190 | 191 |
| Newton iterations | 34 | 34 |
| Molecular line sweeps | 16 | 16 |
| LW preconditioner builds | 21 | 21 |
| Step (s) | 45.94 | 46.22 |
| LW preconditioner construction (s) | 3.59 | 3.60 |
| Molecular line sweeps including continuum input (s) | 28.38 | 28.65 |

The continuous step took 15 fresh sweeps and one cache hit. Each
isolated replay has a cold line cache and performs all 16 sweeps.
Construction covers the extra angular response and its factorization.
Shared radiation residuals, matrix products and preconditioner
applications also involve LW. These single timings on a shared machine
cannot resolve a difference of a fraction of a second. The counts
give no evidence for acceleration. Molecular line transfer, distinct
from the LW continuum group, accounts for 62% of this warmed control.

At the same two-part clock the largest temperature difference was
3.78 × 10⁻¹¹ K and the largest absolute H₂ fraction difference was
4.45 × 10⁻¹⁶. The change in shielded forward rate multiplied by the
step duration was at most 4.39 × 10⁻³¹ per molecule at the endpoint.
These are one-step differences between converged solutions.

[Work and timings](check97/work.csv) · [All fields](check97/profiles.csv) ·
[Exposure differences](check97/exposure.csv) · [Time errors](cycle/estimates.csv)

## Hot gas and a recurrent retry

Each replay started independently from the immediately preceding
Run 96 checkpoint. Both reproduced the entire saved state. In 26
Newton updates, including the rejected attempt, LW never supplied
the largest correction or independently failed the residual check
following a small update.

| Step | Attempt (s) | Largest term | Normalized error | LW error |
|---|---:|---|---:|---:|
| 818 | 49.163 | IR shell 31 | 0.329 | 1.78 × 10⁻¹⁰ |
| 819 rejected | 73.744 | IR shell 32 | 1.976 | 4.00 × 10⁻¹⁰ |
| 819 accepted | 41.969 | IR shell 32 | 0.445 | 1.29 × 10⁻¹⁰ |

The acceptance limit is 1.2. Recomputing the reported LW peaks
with 64-digit logarithms confirms their scale. Run 96 recorded one
error rejection every sixth step from 711 to 825. Only the rejection
at 819 is attributed here by direct replay.

At step 819 the maximum shielded forward exposure per molecule was
1.59 × 10⁻⁸ under linear interpolation of rates between endpoints.
Fifteen shells exceed the shielding diagnostic's 10,000 K range.
Restricting to shells in range at both endpoints gives 4.73 × 10⁻¹⁷.
These numbers depend on the solver's column prescription and could
miss an interior pulse. The unshielded estimate reaches 4.21 × 10⁸.

Holding material fixed at the endpoint, raise group 3 energy and flux
by one part per million and recalculate the sources. In shell 1 at
35,812 K the change in specific absorption times the step duration
is 8.70 times the local acoustic scale (5/3)P/ρ. The maximum change
in shielded exposure is just 1.59 × 10⁻¹⁴. Hot gas can exchange energy
rapidly with this band even when few molecules dissociate. This
fixed-state probe measures stiffness. It gives no prediction of the
temperature error after coupled relaxation.

[Controller](check96/estimates.csv) · [Stopping and shielding](check96/steps.csv) ·
[Signed heating](check96/heating.csv) · [Rounding](check96/roundoff.csv)

## Does a more cautious proposal avoid the retry?

The original controller grew the step by a factor 1.5 after a small
error at 818. The [trial](../../../../../../../../test/curvature_window.jl)
keeps the existing proposal as an upper limit. For an error proportional
to h² it predicts a duration 0.9 h / √error, using the existing safety
factor. It takes the smaller prediction from the two latest accepted
steps to protect against a momentarily small curvature. The ordinary
solver still decides acceptance using every group. The comparison
allows a final cap or two equal final durations if needed to meet
the exact two-part clock.

The trial accepted 50.808 s at step 819 and rejected 76.212 s
at step 820. IR in shell 32 scored 2.116 against the limit 1.2.
The retry advanced 41.918 s. The lower errors at 818 and the new
819 left the second proposal effectively unrestricted. Both
trajectories needed six steps and one retry to advance 291.554312 s.
They used 181 and 178 linear iterations respectively, and both
requested 42 line fields including cache hits. The trial includes
compilation. There is no demonstrated speed gain.

The sum of absolute energy imbalances fell from 1.83 × 10³⁵ to
6.09 × 10³⁴ erg, while the integrated absolute continuum residual
rose from 6.21 × 10³⁷ to 6.49 × 10³⁷ erg. At the common endpoint
the largest temperature and H₂ fraction differences were
5.01 × 10⁻⁷ K and 1.58 × 10⁻¹⁰. The IR flux difference reached
0.0923% of the original peak. Neither schedule is a refined reference.
Keep this proposal offline.

[Work and energy](cycle/work.csv) · [Matched profiles](cycle/profiles.csv) ·
[Trial error estimates](cycle/estimates.csv)

## How to decide whether to spend less work on LW

Keep the smooth absolute-plus-relative scale for timestep selection.
If LW begins to dominate linear work, start with a cheaper approximate
direction and check it against the full coupled equations. For any
proposal to lag a field, recompute the rates with the updated gas,
shielding and radiation. Compare the change in per-molecule rate times
Δt, the heat error times Δt per unit thermal energy, and the momentum
error times Δt per unit characteristic momentum with the corresponding
material error budgets in every shell and stage. Check the propagated
field and boundary flux too. A pulse can travel through a molecule-poor
region before reaching cold gas. Retain the ordinary solve on failure.
Test accumulated exposure, energy conservation and front timing on
refined trajectories before allowing a shortcut in production. No
temperature, age or molecular fraction switch is supported here.

## Repeat the measurements

The [archive](cases.tar.xz) contains sliced original solver rows,
provenance, selected checkpoints and source files, and the offline
outputs. Run 96 uses `6607545c` and Run 97 uses `82909445`. Neither
experiment modifies a saved state. The Run 96 controller trial starts
from 818 and uses the time of 824 as its only target. It has no role in
any continuing solution.

From the verification checkout, with Python 3.11+ and HDF5 tools installed,
run the checks against the stored results.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history/hot/cycle
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
t="$w/r96-trace"
python3 -B test/check_lw_limits.py "$w" "$w/check96" "$t"
python3 -B test/check_lw_components.py "$w/r96" "$t" "$w/check96/heating.csv"
python3 -B test/check_lw_roundoff.py "$t/errors.csv" "$w/check96/roundoff.csv"
python3 -B test/check_lw_linear.py "$w/r97" "$w/trial" "$w/check97"
python3 -B test/check_lw_cycle.py "$w" "$w/cycle"
for dir in check96 check97 cycle; do diff -r "$w/$dir" "$p/$dir"; done
```

For a fresh replay set X and B to precompiled clean projects at those
respective revisions, and LIT to the verified molecular data directory.
Use a fresh extraction of the archive for each comparison. Timings,
allocation statistics and resident memory can vary. Check the clocks,
fields and iteration counts separately.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no --compiled-modules=existing -t1)
for dir in r96-trace trial cap; do mv "$w/$dir" "$w/$dir-original"; done
cases=("$w/r96" r96 819 "$w/r96" r96 818)
"${cmd[@]}" --project="$X" test/lw_limits.jl "$LIT" "$t" "${cases[@]}"
"${cmd[@]}" --project="$X" -O1 test/lw_hold.jl "$LIT" "$t/hold.csv" "${cases[@]}"
"${cmd[@]}" --project="$X" -O1 test/lw_exchange_components.jl "$LIT" "$w/r96" "$t/components.csv" 819 818
diff -r "$t-original" "$t"
"${cmd[@]}" --project="$B" test/lw_linear.jl --time-setup "$LIT" "$w/r97" "$w/trial" 347
"${cmd[@]}" --project="$X" test/curvature_window.jl "$LIT" "$w/r96" "$w/cap" 818 824
```
