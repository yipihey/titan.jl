# IR exchange when absorption is much faster than collapse

This experiment changes the evaluation of a single discrete equation
in the existing mixed IR solver. It retains the original opacity,
temperature equation, pressure, H₂ transfer, convection, iteration
criteria and timestep controller. It starts from [step 259](../leg/checkpoint-259/sha256).
The first test is whether the apparent defect in the [original
calculation](../README.md#stiff-ir-exchange) represents a large error
in the radiation state or a small error amplified by stiffness.

## Radiation equation

Divide the integrated IR row by shell volume. The time interval
is the positive TR-BDF2 quadrature duration. For the first stage
the scalar increment includes extrapolation to the BDF old state.
Use these definitions, all with energy density units except τ, w and v.

* Δs is the scalar increment and Δr the raw ray increment above the bath.
* e is the residual of the elastic scattering iteration, with the
  sign of the input mean minus the final mean.
* F is minus the integrated divergence of the extra power at
  the mixed faces divided by volume. It excludes the raw ray power.
* τ is true absorption per unit length times the light travel
  distance for this interval. w = (1 − exp(−τ)) / τ and
  v = (1 − w) / τ. At zero depth w = 1 and v = 1/2.

The raw ray integral accounts for the radiation source and momentum
work. The closure models the additional forcing as constant during
the interval. Its terminal increment is wF and its mean increment
is vF. Write d = Δs − Δr + e. Before face powers are assembled,
the pressure calculation uses (v/w)d for the additional mean.
The original energy row in a mixed shell is therefore

    R = d + τ (v/w)d − F = d/w − F.

Using the face forcing directly gives the integrated source
including work. The raw ray contribution is minus Δr minus the
integrated ray power divergence. Add e and the additional absorption
τvF. The resulting energy row is

    Rᵢ = d + τvF − F = d − wF.

The equations have the same zero. In a pure ray shell there is no
additional mean or forcing and both equations reduce to d. The
trial in `scripts/ir_integral_trial.jl`
uses the integrated row only where the temperature equation already
conserves gas and radiation jointly. Outside that set the separate
gas and radiation rows still use their original paired exchanges.
The increment calculation includes the original derivative of
the volume in the storage term. It leaves the frozen-grid angular
geometry and the derivative of both powers intact.

A smaller value of Rᵢ is expected from the factor w. It cannot by
itself establish a better state. Keep the independently evaluated
opacity residual, compare both trajectories at the same time and
test convergence under timestep refinement. The impulse and
pressure use the existing mixed closure. Its validity in optically
thick inflow remains a separate physical question.

## Independent checks

The offline diagnostic evaluates the source from the raw ray
increment and the two face powers. It also evaluates d − wF from
the two stored scalar endpoints, retained angular increments
and scattering fields. The comparison uses absolute rounding
bounds on the operand scale because an almost vanishing residual
has unbounded relative roundoff. The local test uses 256-bit
exponentials to check the root and the derivative with respect
to optical depth over the transparent, transitional and stiff
limits. It includes τ = 2.96 × 10¹³ from the original shell 4.

## Results

Over [the original eight steps](reference.csv) the worst
opacity residual in local radiation energy units was 54,944,
at step 260, stage one, shell 4. At that same state, substituting
the analytic mean in the original balance leaves −0.01087.
The integrated balance gives +1.85 × 10⁻⁹. Multiplying the
original row by w gives +1.85 × 10⁻⁹ too. The large discrepancy
is consistent with a small error in the mean multiplied by
the absorption depth.

An independent [one-step solve](leg/steps.csv) advanced the same
26,810.63 seconds from the same parent. Both clock words match.
The [stage results](checked/integral.csv) include the unmodified
opacity evaluation in `recorded` and the residual used by Newton
in `actual`. The peak absolute value of the former is still
37,081, the latter 1.24 × 10⁻⁹. The [combined energy audit](checked/closure.csv)
leaves −6.04 × 10⁻⁹ of escaping H₂ energy. The similar integrated
and weighted results help explain why the [state differences](checked/differences.csv)
are so small. Across the mesh the temperature changed by at most
7.21 × 10⁻¹¹ K and the hydrogen nuclei fraction in H₂ by at most
4.11 × 10⁻¹⁵. The peak IR change was 1.62 × 10⁻⁹ of the original
peak. The [half-step comparison](../half-check/compared/profiles.csv)
finds a 36.53 K difference at the same clock after eight intervals.
Those errors have different accumulation times.

The original and integrated solves each used 15 Newton iterations.
GMRES work rose from 56 to 66 iterations and [angular sweeps](leg/work.csv)
from 393 to 453. The new process spent 379.67 s compiling inside a
401.37 s step timer. Comparing wall times with the warmed original
step would be misleading. Keep the integral as an independent
diagnostic. This trial establishes neither a faster solve nor an
improvement to the radiation state. Opacity sensitivity, time
resolution and the diffusion limit still need separate tests.

## Reproduction

Use the [parent setup](../../README.md#reproduction).
The solver command runs an independent trial. Use the archived
leg for the comparisons involving exact container hashes.

```bash
q="$p/early260"
v="$q/integral"
d="$OUT/integral-check"
"${j[@]}" test/test_ir_integral.jl
python3 -B test/check_ir_integrated.py "$q/leg" "$q/checked" "$p/early254/leg" "$OUT/reference.csv"
cmp "$OUT/reference.csv" "$v/reference.csv"
"${j[@]}" -L scripts/ir_integral_trial.jl -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$q/leg/checkpoint-259" 260 "$OUT/integral"
python3 -B test/check_ir_mixed_trial.py "$q/leg" "$v/leg" 259 260 "$d" --integral 200
python3 -B test/check_ir_restart.py --errors "$v/leg" 260 "$d/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$v/leg" "$v/leg" "$d/closure.csv" --shells "$d/shells.csv"
python3 -B test/check_ir_integrated.py --integral "$v/leg" "$d" "$q/leg" "$d/integral.csv"
python3 -B test/compare_ir_integral_trial.py "$q/leg" "$v/leg" 200 "$d/differences.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$q/leg" "$v/leg" 259 260 "$d/history.csv"
python3 -B test/verification_csv.py "$d" "$v/checked"
```
