# A full controller proposal across the last Run 63 clock

**The distributed infrared trial accepts 243,573.75995 s on the
first attempt.** This tests whether the 18 progressively shorter
steps in the [earlier comparison](../README.md) were needed by
the integrator. A cold process starts from that trial's local 595.
The full step uses the saved proposal unchanged. It crosses the
[archived failure](../../../../cliff/README.md) after 207,611.22 s
and the time of the last archived checkpoint after 207,639.31 s.
The new endpoint is 35,934.45 s later than the archive. No states
at either intermediate time were interpolated or inserted.

The physical history differs from Run 63 since step 580.
These independent tests start from one identical checkpoint
including the incoming angular field and controller history.
All use the existing [distributed experiment](../../README.md)
including pressure work and both H₂ coupling checks. The trial
changes how moment and ray powers are matched in space. It leaves
the controller, acceptance tolerances and angular positivity
test intact. The large step takes 14 Newton iterations, 107 GMRES
iterations and six line transfers including the cold start.
Its normalized time error is 0.7323. The next proposal is 236,278 s.

## Time and angular resolution

Each refinement divides the saved proposal into equal durations.
The [sequence](sequence.csv) and [states](states.csv) use local
step numbers. Match both parts of the clock before comparing
[neighbouring resolutions](changes.csv). Positions are one-based
shell indices or the number of the shell immediately inside a face.
The [summary](summary.csv) measures E in erg cm⁻³, outward F in
erg cm⁻² s⁻¹, T in K and f as radial pressure divided by energy.
H₂ is the fraction of hydrogen nuclei in molecules.

The [stage check](coupling.csv) reintegrates each chord in total
intensity units from the stored incident history. Match the next
TR input to the previous accepted checkpoint exactly, including
all rounding tails. Independently recover the TR endpoint from
the input to the BDF stage. For γ = 2 − √2 and
B = (1 − γ)² / [γ(2 − γ)] that input is (1 + B) I_TR − B I_old.
Compare both recovered and accepted endpoints with direct angular
integrals on the larger of the bath and total intensity scales.
The same 10⁻¹² agreement test as in the [parent audit](../README.md)
applies. A signed BDF input alone need not describe physical gas.

All 30 stages pass the angular power and positivity checks. The
largest discrepancy in the reconstructed histories is 4.92 × 10⁻¹⁴.
The four histories end at the same two-part clock without retries.
The error estimate falls, but the infrared field has yet to show
time convergence in the outer cloud.

| Steps | Maximum normalized time error | Largest ΔT from previous level (K) | Largest relative ΔE₁ from previous level | Shell for ΔE₁ |
|---:|---:|---:|---:|---:|
| 1 | 0.7323 | — | — | — |
| 2 | 0.1883 | 0.2878 | 0.0582% | 54 |
| 4 | 0.0478 | 0.1017 | 0.1146% | 53 |
| 8 | 0.0132 | 0.0301 | 0.2158% | 53 |

Shell 27 sets all three temperature differences. In shell 53 the
net infrared energy change switches sign, from −1.9674 × 10⁻⁹ to
+2.6504 × 10⁻¹¹ erg cm⁻³. Integrated transport changes from
−2.02570 × 10⁻⁷ to −2.00576 × 10⁻⁷, nearly cancelling a source
of +2.00602 × 10⁻⁷. The source changes by less than 3 × 10⁻¹⁴
and the integrated row residual is below 10⁻²⁰ at each resolution.
The sensitivity here comes from the difference of the face powers.
This shell has full ray weight, χΔr ≈ 2.01 × 10⁻⁵ and an outer
radius divided by c of 47,608 s. The last two step sizes bracket
that travel time. The [propagation test](#propagation-with-prescribed-gas)
shows why imposing a shorter timestep alone is risky.

The [budget](budget.csv) sums every stage in each shell. For
duration h use (1 + B) times the TR duration and the unmodified
BDF duration. With lab powers divided by c denoted by L, sum
h c (Lᵢₙ − Lₒᵤₜ)/V for transport and h c [emit − χ(E − bath)]
for source. The residual sums h times the energy row divided by V.
Subtract all three from the endpoint change including stored low
parts to get `gap`. The radius in light seconds, optical thickness
and ray weight are from the final stage.

The [fixed-input angular test](../../pressure/README.md) gives
another limit on accuracy. In shell 28, subdividing each annulus
into 64 changes f by −0.002016 on the [full step](angle-1.csv)
and −0.002008 on the [finest schedule](angle-8.csv). The two
coupled f values differ by only 0.0000116. The separate [radial
source test](shape-8.csv) changes f by +0.000141 at fixed power
in the final stage. Neither test evolves a new gas state.

## Propagation with prescribed gas

Trace every path feeding shell 53, starting at the outer bath
or the outgoing face of shell 29. Beyond that face all internal
faces have unit ray weight. In the [replay](propagation.csv),
first use the actual gas, illumination and streaming corrections
from each stage. Take only the initial angular state from the
checkpoint and carry the new outer histories independently from
stage to stage. The inner illumination is recomputed from each
recorded stage. All covered final path means agree with the
checkpoint to within 3.49 × 10⁻¹⁵ on the same intensity scale as
above. The scalar energy and angular mean differ by about
7 × 10⁻¹⁹ erg cm⁻³ in shell 53.

Next hold extinction, emission and incoming light fixed at the
first TR evaluation of the eight-step experiment. Evolve only the
angular field, omitting moment corrections. Start from either the
actual angular history or the stationary formal solution for those
fixed inputs. Use the same overall duration for all schedules.
Only the rows through eight steps have coupled counterparts.

| Test in shell 53 | Current constant history | Reconstructed history |
|---|---:|---:|
| Change from 4 to 8 steps with actual initial history | +0.21532% | +0.000948% |
| Drift after 128 steps from stationary initial history | +1.3145% | 0 at stored precision |

The four-to-eight-step change with fixed inputs is
1.1125 × 10⁻⁹ erg cm⁻³ compared with 1.1117 × 10⁻⁹ in the coupled
calculation. This isolates a numerical effect large enough to
explain the change. It does not establish the exact transient.
The stationary test uses the same piecewise uniform gas and ray
geometry throughout, so its exact solution must remain fixed.

### What changes on a ray

The time term uses the old path mean as a constant everywhere
along a half chord. A steady beam can vary substantially along
that chord. Replacing its profile with the mean at each step
changes the transmitted power even with stationary inputs.

Let S(s) solve the stationary equation dS/ds = emit − χS with
the current incoming intensity. Let M be its path average and
U the stored history mean. In the offline experiment reconstruct
the history as U + α(S − M). The integral of the old field stays
fixed. At α = 1 the solution of the stage equation with inverse
length 1/h is

    I(s) = S(s) + (U − M) [1 − exp(−a s)] / (a h)
    a = χ + 1/h .

For U = M this preserves the entire stationary profile. For
α = 0 the original constant history applies. The transfer equation
is linear at fixed coefficients, so interpolate the two means
and exits with the same α. Tests verify their integrated balance.

A full variation can reconstruct negative light in a dark
absorber. For length 1, incident intensity 1, χ = 10, zero emission,
U = 0 and 1/h = 10, it gives an exit of about −0.04995.
The stationary profile is monotone. Use the largest α in [0,1]
that keeps its reconstructed minimum nonnegative. In total
intensity units this requires α (M − min S) ≤ U. For the empty
absorber it gives α = 0 and the exact backward Euler exit exp(−20).
Signed extrapolated BDF histories fall outside this experiment.
All sampled exits and both physical stage endpoints must still
be nonnegative. There is no correction of a negative endpoint.

### A moving signal

The [independent slab benchmark](wave.csv) uses light speed 1,
length 1, extinction 2 and zero emission. Initialize and drive
the boundary with the exact travelling solution
exp(−2x) [1 + sin(2π(t − x))/4]. Use the trapezoidal boundary
average and BDF endpoint, then compare cell means with analytically
integrated values at t = 0.75. The reported relative L1 error
divides summed absolute errors by the sum of exact cell means.

| Cells | Steps | Constant history | Reconstructed history |
|---:|---:|---:|---:|
| 32 | 32 | 2.15% | 1.83% |
| 64 | 64 | 1.14% | 1.00% |
| 128 | 128 | 0.592% | 0.522% |
| 128 | 512 | 0.890% | 0.784% |

Both converge roughly linearly under joint refinement here.
At each fixed grid the shorter step gives larger errors. Preserving
stationary fields only addresses part of the problem. Test a
spatially resolved history for moving signals, signed stage inputs,
angular work and coupled restarts before adopting any change.

The [coupled reconstruction trial](fit/README.md) now tests two
profiles on this interval. Both reduce the outer energy sensitivity.
The two-segment fit performs better on moving waves but exposes a
large ambiguity in the escaping power and a growing discrepancy at
the moment interface. The current production solver remains unchanged.

## Conservation, conditioning and cost

The [energy ledger](ledger.csv) gives a sum of absolute step
imbalances divided by escaped line energy of 9.28 × 10⁻⁸ for
one step and at most 5.37 × 10⁻⁷ over the four schedules.
The absolute [mass discrepancy](mass.csv) relative to incoming
mass is at most 6.15 × 10⁻⁷ here. The [short steps](../restart/mass/README.md)
are much more sensitive to density rounding.

The [unscaled continuum residuals](radiation.csv) expose a
separate [conditioning problem](../../../../../../conditioning/README.md)
in the hot core. On the full step the sum of absolute integrated
radiation row residuals is 4.25 × 10⁴³ erg. Gas and radiation
terms can cancel in the combined budget. Shell 3 has the largest
ratio, with group 2 dominant. Its gross residual is 2.35 × 10⁴¹ erg
against 7.62 × 10³⁴ erg of stored radiation across groups. This
ratio and the unresolved outer field preclude treating acceptance
of the full step as validation of the transport scheme.

The [first step](cost-1.csv) took 374 s inside the stepper,
including 335 s of compilation. Peak process memory reached
6.57 GB. The 32.3 GB of cumulative allocations include compilation.
Subsequent steps in the same process took 28–37 s and allocated
215–312 MB each on one Julia thread. The per-step files record
wall and compilation seconds, allocated bytes and process peak RSS.

## Reproduction

Use the [parent setup](../README.md#checks), the same pinned
solver S at `7dafa1ed`, the through759 manifest as pin, and
the through741 trial as longer. Run from the verification checkout.
The audit checks checkpoint data by hashing the full output of
h5dump 2.2.0 with 17 significant digits after removing its path
line. This excludes the filesystem path and HDF5 creation times.
Use a fresh output directory. The timing files vary with machine
load and compilation. The reported work counts include cold starts.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/newton/infrared/faces/matching/through741/proposal
pr="$OUT/ir-proposal"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${j[@]}" scripts/cloud_ir_faces.jl --distributed --start=595 --proposal="$longer" \
    "$TABLES" "$Y" "$pin" "$pr" 759 1 2 4 8
python3 -B test/check_ir_proposal.py "$Y" "$pin" "$longer" "$pr" "$pr/check" 1 2 4 8
python3 -B test/check_ir_propagation.py "$pr" "$pr/check/propagation.csv" "$pr/check/wave.csv"
python3 -B test/check_ir_mass.py "$Y" "$longer" "$pr" - 595 1 2 4 8
"${j[@]}" test/check_trial_energy.jl --proposal "$TABLES" "$Y" "$longer" "$pr" 595 1 2 4 8 > "$pr/components.csv"
python3 -B test/check_trial_energy.py "$pr"
for n in 1 2 4 8; do
    dir="$pr/bins-$n"
    python3 -B scripts/cloud_ir_subdivide.py "$dir" 27 30 1,4,16,64 $((2*n)) > "$dir/angle.csv"
    python3 -B scripts/cloud_ir_gradient.py "$dir" 32 128 > "$dir/shape.csv"
    for file in angle shape; do cmp "$dir/$file.csv" "$p/$file-$n.csv"; done
done
for file in "$pr/check"/*.csv "$pr/"{components,ledger,mass}.csv; do
    cmp "$file" "$p/$(basename "$file")"
done
"${j[@]}" test/test_cloud_ir_schedule.jl
"${j[@]}" test/test_cloud_ir_match.jl "$Y"
(cd test && python3 -B -m unittest test_ir_proposal test_refinement_mass test_cloud_ir_chords test_cloud_ir_subdivide test_cloud_ir_gradient test_cloud_ir_audit test_cloud_ir_balance)
```
