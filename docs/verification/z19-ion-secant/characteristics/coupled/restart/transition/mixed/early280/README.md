# Weak Lyman–Werner radiation during collapse

The [step refinement and time-centering study](hot/README.md)
tests the change in central velocity, the reason the original
group 5 midpoint fails and a different way to interpolate the
first-stage energy in thermalized shells.

The [continuation through 292](../early292/README.md) checks the
same radiation decisions and the first reversal of central infall.

## Which accuracy requirement can slow the calculation?

Use the existing weighted radiation error for the full step. In this
branch it already avoids a large penalty from monitoring faint photons
at fixed fractional precision. The coupled gas temperature, density,
species and velocity estimates must still pass. A separate radiation
check at the first stage can reject a step before any full-step estimate
exists. Test these two mechanisms separately.

### Full-step curvature

The [comparison](weak.csv) covers the adaptive branch, with duplicated
restart attempts removed only after agreement of both the recorded
LW samples and the reconstructed scores. For each completed attempt,
recompute the maximum excluding group 3 **and** the redundant maximum
over the groups. This holds the converged stages fixed. It tests the
time controller, without measuring the cost of obtaining those stages.

For the phone replay (235–260), 26 steps passed and eight attempts
were rejected. Removing the LW score changes none of the 34 maxima.
In contrast, at least 23 of the 26 accepted steps fail a pure relative
LW criterion at the same gas tolerance. These counts describe the
recorded attempts. A rerun with shorter steps could follow a different
trajectory.

The estimator evaluates the change of logarithmic slopes across the
three available states. At step 260 in shell 6 the relevant scores are

| LW error calculation | Normalized score |
|---|---:|
| Log energy, unit weight | 25.010 |
| Log energy with the pinned offset, unit weight | 0.02257 |
| Pinned offset and weight | 1.46 × 10⁻⁹ |

The controller accepts a maximum of 1.2. It adds 5% of the final
total radiation energy density (with a minimum total of 10⁻³⁰
erg cm⁻³) to each group in each logarithm. This is a scale for the
estimate only. It adds no photons to the solution. The weight includes
the core weight and a radiation factor that depends on the local gas
and radiation state. The offset in this shell is 1.2883 erg cm⁻³
and the net weight is 6.48 × 10⁻⁸. Only the shell maximizing the
production LW score was retained for each attempt. A failure with
an alternative score at that shell proves a failure of its maximum.
A pass provides no such guarantee.

The extended series (235–280) contains 58 complete estimates for
46 accepted steps. Density wins 24 accepted steps, H₂ abundance
17, singly ionized helium three and temperature two. All 58 maxima
are unchanged without the LW score. Its largest value is
3.66 × 10⁻⁷. Pure relative LW accuracy would reject at least 36
of the 46 accepted steps. Keeping the energy offset but removing
all weighting from LW would reject at least eight. This comparison
says nothing about the cost of the implicit iterations themselves.

### Midpoint retry at 280

The first proposal (3,804.892 s) fails before the second stage.
The reference log has only one curvature estimate for two attempts.
The [cold restart](checked/retry.csv) independently reproduces the
saved profile, checkpoint contents, angular history, work and
controller with nine H₂ transfers in place of eight and one cache
hit. It records [both midpoint checks](leg/midpoint-replay/midpoints.csv).
The [second replay](checked/group.csv) also exports the unreduced
[energy rows](group/groups.csv). The audit requires the original
state and logged full-step samples to agree with the replay before
it uses a missing stage record.

At fixed transport, opacity, work and emission, let R be a group's
energy residual in erg s⁻¹ and E its endpoint energy density. The
slope in E is V / Δt_TR + M c κ / 2. Any positive remainder at
E = 0 cannot be resolved at nonnegative E with these quantities
held fixed. Titan adds only positive remainders across groups 2–6,
multiplies by the TR quadrature duration and divides by the local
M cₛ². Group 1 has a separate angular check. The maximum over
shells must be at most 0.005. This positivity test is distinct from
the normalized full-step curvature threshold of 1.2.

The [per-shell reconstruction](checked/guard.csv) finds **zero positive
LW remainder in every shell on both attempts**. Group 5 (24.5874 to
54.4178 eV) in shell 14 contributes 0.123872 on the first proposal.
The maximum falls to 2.14 × 10⁻¹⁵ on halving the step to 1,902.446 s.
Removing group 3 changes neither decision. Zero remainder in this
test does not mean zero photons or zero absorption.

The group 5 row in shell 14 spans 7.57 × 10¹⁶ absorption times
(Δt_TR M c κ / V). Solving its frozen affine equation gives
E − R / slope = −4.72 × 10⁻⁹ erg cm⁻³ for the rejected proposal
and +1.80 × 10⁻⁷ erg cm⁻³ for the accepted one. A useful numerical
experiment would compare the treatment of the stiff absorption term
against the accepted short steps at matched times. It must retain
nonnegative energies and close the material and radiation budgets
without relying on cancellation of individually inaccurate terms.

### Local response

Changing the LW energy and flux by ±0.5% at each endpoint from
265–280 changes the [frozen chemical exposure](probe/response.csv)
by at most 9.21 × 10⁻⁹. This is the change in direct reaction rate
times the timestep divided by the local molecular density. Even
using the previous field gives at most 5.21 × 10⁻⁷. These
diagnostics do not bound accumulated error or justify freezing the
radiation. The overlapping responses at 263–264 reproduce the
[earlier tests](../early264/README.md) exactly.

At 280 the central field is within 2.28 × 10⁻⁹ of the Planck band.
Replacing it by the thermal value changes the local stored energy
by just 2.34 × 10⁻¹⁷ of ρ cₛ². Multiplying this small difference
by [5.20 × 10¹⁶ absorption times](probe/central.csv) in a step gives
1.22 in the frozen heating comparison. The [native response](probe/thermal.csv)
agrees. The gas and radiation relax together, so this product must
not be interpreted as the actual integrated energy change. A weak
direct chemical effect does not establish a weak thermal coupling.

### Performance and limits

This [diagnostic restart](leg/restart.csv) begins at 262. Steps
[263](equality-263.csv) and [264](equality-264.csv) reproduce the
original branch. Steps 265–280 advance 139,023.63 s in 425.51 s
of [warmed step timers](leg/cost.csv). These steps allocate 14.99 GB
cumulatively, with a peak process RSS including startup of 6.85 GB.
The IR solver performs [8,139 angular sweeps](leg/work.csv) for
2,710 calls. The final [angular audit](checked/history.csv)
reconstructs 870,908 pieces. No solver tolerances were changed.

The [central temperature](checked/states.csv) reaches 37,496 K and
density 0.04318 g cm⁻³. The inner 14 shells at 280 exceed the
documented upper temperature of the shielding fit. The [endpoint
coverage](range/coverage.csv) shows up to 0.136 of hydrogen nuclei
in H₂ there. The original model also lacks direct molecular photon
exchange in the LW band. The [energy audit](checked/closure.csv)
at 280 has cancellation between gas and continuum terms of about
2.08 × 10³⁸ erg each. Its small remainder cannot certify separate
group accuracy. Keep this extrapolation separate from Run 67 and
from any claimed stellar evolution result.

### A change in the central velocity

The [force audit](support/summary.csv) reproduces the original
198 face rows at 263 and 264. The first interior face starts
decelerating inward between 276 and 277. At 280 it has u = −18762
cm s⁻¹ and ∂u/∂t = +0.131 cm s⁻². Momentum rate per mass is
−0.01479 times local gravity magnitude and the changing mass term is
+0.01999 on the same scale. This is an example where momentum and
velocity rates have opposite signs. The central density is still
increasing on a 37,212 s timescale versus 10,110 s for free fall.
No stellar surface or hydrostatic phase is inferred here.

## Reproduction

Use the [264 environment and preparation](../early264/README.md#reproduction)
through creation of `$OUT/to258`. The first commands repeat the
simulation in separate processes. Use archived leg paths in the
subsequent checks to reproduce container digests. The midpoint
observers add output only. The observed driver loads the pinned
source in memory with its optional stage log enabled. The group
observer invokes the same native estimator and writes its inputs.

```bash
v="$p/early264"
d="$p/early280"
z="$d/leg"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$v/leg/checkpoint-262" 280 "$OUT/repeat280"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/observed/ir_mixed_trial.jl \
    "${inputs[@]}" "$z/checkpoint-279" 280 "$OUT/retry280"
"${j[@]}" -L scripts/mixed_energy_observer.jl -L scripts/midpoint_groups.jl \
    scripts/observed/ir_mixed_trial.jl "${inputs[@]}" "$z/checkpoint-279" 280 "$OUT/group280"
for n in 263 264
do
    python3 -B test/check_ir_restart.py "$v/leg" "$z" "$n" "$OUT/equality-$n.csv"
    cmp "$d/equality-$n.csv" "$OUT/equality-$n.csv"
done
a="$OUT/series280"
b="$OUT/verify280"
python3 -B scripts/stream_series.py "$OUT/to258" "$v/leg" "$p/early260/leg/checkpoint-258" 262 "$OUT/to262"
python3 -B scripts/stream_series.py "$OUT/to262" "$z" "$v/leg/checkpoint-262" 280 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 200 280 "$b"
python3 -B test/check_stream_closure.py --mixed "$a" "$z" "$b/closure.csv" --shells "$b/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$a" "$b" "$b/stiff.csv"
python3 -B test/check_ir_integrated.py "$z" "$b" "$v/leg" "$b/integral.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$a" 200 280 "$b/history.csv"
python3 -B test/check_ir_restart.py --errors "$z" 280 "$b/errors.csv"
python3 -B test/check_ir_restart.py "$z" "$z/midpoint-replay" 280 "$b/retry.csv"
python3 -B test/check_ir_restart.py "$z" "$d/group" 280 "$b/group.csv"
cmp "$z/midpoint-replay/midpoints.csv" "$d/group/midpoints.csv"
python3 -B test/check_midpoint_groups.py "$z" "$d/group" "$b/guard.csv"
python3 -B test/verification_csv.py "$d/checked" "$b"
python3 -B test/check_lw_control.py --study "$OUT/weak.csv" \
    "$p/early254/leg" "$p/early260/leg" "$v/leg" "$z"
cmp "$d/weak.csv" "$OUT/weak.csv"
python3 -B test/check_lw_control.py 200 "$z" "$OUT/range280"
diff -r "$d/range" "$OUT/range280"
"${j[@]}" test/check_lw_exchange.jl "${inputs[@]}" "$a" "$OUT/probe280" 200 263 280 "$OUT/range280/coverage.csv"
diff -r "$d/probe" "$OUT/probe280"
"${j[@]}" scripts/mixed_support.jl "${inputs[@]}" "$a" "$OUT/support280" 200 263 280
python3 -B test/check_mixed_support.py 200 "$a" "$OUT/support280" "$Y/boundary.toml" "$OUT/support280/summary.csv"
python3 -B test/verification_csv.py "$d/support" "$OUT/support280"
```
