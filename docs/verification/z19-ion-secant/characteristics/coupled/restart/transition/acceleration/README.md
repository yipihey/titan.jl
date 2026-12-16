# Iterating the isotropic scattering source

The [fixed-pass trials](../README.md) show why an update of the
scattering source needs a stopping rule. Over an interval of length
h = c Δt, let J be the time and volume average returned by the
characteristics, S the mean used in their scattering source, σ
the scattering coefficient in cm⁻¹ and U the positive local angular
energy density at the endpoint, including the bath. A mismatch leaves
h σ (S − J) in the local energy equation. Check

    max over shells of h σ |S − J| / U ≤ newton_tol.

Run 66 uses 10⁻⁶. This test limits the scattering contribution to
one interval's energy discrepancy. It does not bound past errors,
transport discretization, or the mismatch between ray and mixed
powers. The work limit is the configured Newton iteration limit
(25 here). Exhaustion fails the trial. Neither threshold changes
the material or timestep acceptance criteria.

## Faster prediction

At fixed incoming history and material state, denote the mean
response to an isotropic source change by Λ. Ordinary iteration
takes the change J − S as the next increment. Instead estimate
the solution of

    (I − Λ σ) ΔS = J − S.

The predictor uses the same chords as the full sweep but solves a
steady signed perturbation with extinction χ + 2/h and zero incoming
perturbation. For uniform forcing far from boundaries the mean
response per unit source tends to h/2 in a transparent medium
and 1/χ in the steady absorbing limit. These set the two terms.
The approximation ignores the time variation along a chord. The
inner iteration stops when its predicted change is small under the
same energy test. If it fails to contract, exceeds the work budget
or predicts negative total intensity, use the ordinary update.
The next time-dependent characteristic solve tests the candidate.
Only full sweeps provide the physical moments, powers and history.

## Prescribed material comparison

The [measurements](stages.csv) cover both intervals of steps
200–230. All 460 original interval endpoints, means, pressures and
ray powers were reproduced exactly before using each original history.
Each comparison starts with the saved second-pass source. Additional
sweeps solve at fixed coefficients. The tighter comparison uses plain
iteration to 10⁻⁹, three more digits than the test, with the same
fail limit.

| Quantity over 62 intervals | Plain | Accelerated |
|---|---:|---:|
| Full sweeps including the original two | 262 | 184 |
| Largest full sweep count | 6 | 3 |
| Additional approximate sweeps | 0 | 138 |
| Largest final scattering discrepancy | 9.78 × 10⁻⁷ | 8.96 × 10⁻⁷ |
| Peak relative endpoint difference from tighter solve | 1.74 × 10⁻¹⁰ | 1.02 × 10⁻⁹ |
| Time for extra work, seconds | 0.976 | 0.429 |

The [timers](time.csv) exclude the two shared sweeps, compilation
and disk I/O. They measure one replay on a shared host. The
29.8% reduction in full sweeps applies to prescribed material.
There is no end-to-end speed claim. The pressure column divides
the absolute change in the pressure moment by the local total mean
energy. The power column divides the absolute change in luminosity
by c times the face area times that mean in the adjacent interior
shell. These normalizations remain meaningful for small net flux.

## Verification

Use the environment and unpacked `LEG` from the
[parent commands](../README.md#commands). Use a fresh output directory.

```bash
"${j[@]}" test/test_ir_scatter_acceleration.jl
"${j[@]}" scripts/ir_scatter_replay.jl "$LEG" "$Y/config.toml" "$OUT/frozen"
cmp "$d/acceleration/stages.csv" "$OUT/frozen/stages.csv"
```

The signed perturbation tests compare against an independent call
to Titan's full backward Euler operator at half the interval.
They also check automatic derivatives against source linearity and
a centred difference of the opacity response. Timings vary on rerun.

## Coupled proposals

The [solver work](coupled/adaptive.csv) includes every IR evaluation,
including automatic derivatives, preliminary states and rejected
iterates. Across 585 requests the solver made 2,057 full characteristic
sweeps and 2,976 inexpensive perturbation sweeps. No request needed
more than four full sweeps. The [final stages](checked/compared.csv)
each used four sweeps at the first interval and three at the endpoint.
The largest scattering defect was 7.88 × 10⁻⁷ or less. Relative to the
eight-pass trials at identical clocks the largest angular energy
difference was 1.10 × 10⁻⁹ and the largest scalar energy difference was
7.88 × 10⁻⁷. These tests still use original, independent checkpoints
229 and 230. No restartable output is written.

## Local response at a mixed face

The [ledger](checked/ledger.csv) still gives a 9.00 × 10⁻⁵ new
discrepancy at the 231 endpoint. To estimate the effect of true
absorption on the extra divergence, let d be the difference in IR
energy density, x the fraction of the interval elapsed, τ the true
absorption coefficient times c Δt, and F the extra **convergence**
of transport power integrated over the interval per volume. At
fixed material and constant power the incremental balance is

    d′(x) = F − τ d(x)
    w = (1 − exp(−τ)) / τ
    v = (1 − w) / τ
    d(1) = exp(−τ) d(0) + w F
    mean(d) = w d(0) + v F

The limits at zero are w = 1 and v = 1/2. The [local calculation](checked/response.csv)
uses zero initial change for this particular forcing. It leaves
the actual inherited discrepancy in the separate ledger. Elastic
scattering cancels from τ. This time interval can span many absorption
times even when the spatial optical depth across a shell is small.

In shell 29 the extra outgoing transport removes 5.238 × 10⁻⁶
erg cm⁻³. With τ = 4,183 the predicted change in absorbed energy is
−5.236 × 10⁻⁶ erg cm⁻³ and the endpoint change is −1.252 × 10⁻⁹
erg cm⁻³. These are sensitivities at fixed coefficients. A change
in absorption must enter gas and radiation with opposite signs.
This estimate leaves open how to evolve the angular history when
momentum transport and angular integration use different powers.

The independent implicit check eliminates F, computes the interval
mean from both endpoints and solves the scalar balance using its
automatic derivative. The tests compare with high precision solutions
and time subdivision for constant material. Reproduce as follows.

```bash
export PYTHONPATH=test:scripts
o="$OUT/accelerated"
"${j[@]}" -L scripts/stream_scatter_adaptive.jl scripts/stream_mixed_probe.jl \
    "${inputs[@]}" "$LEG" "$o" 229 230
diff -r "$d/acceleration/coupled" "$o"
python3 -B test/check_scatter_adaptive.py "$LEG" "$d" "$o" "$OUT/checked"
diff -r "$d/acceleration/checked" "$OUT/checked"
python3 -B test/test_scatter_response.py
"${j[@]}" test/test_ir_mixed_response.jl "$OUT/checked/response.csv"
```

## Coupled absorption test

This experiment changes the energy exchange during the nonlinear
solve. For an extra outward divergence D in erg s⁻¹, add
−(1 − w) D to the IR residual and its opposite to the gas
residual. In cells where the temperature row represents total
thermal energy, the exchange cancels in that row. The absorption
coefficient comes from the continuum and molecular absorption
already in the material equations. The extra divergence is evaluated
at each trial state. This test leaves the angular intensities and
the pressure closure unadjusted. It produces no continuation state.

The [step 230 control](absorption/step-230/proposal.csv), its two
energy budgets and face records were byte-identical to the adaptive
proposal above. The first interval at 231 also gave identical scalar
and angular energies. At the [endpoint](checkedAbsorption/ledger.csv),
the maximum new discrepancy fell from 9.005 × 10⁻⁵ to 8.019 × 10⁻⁷.
Shell 29 remains the largest local contributor. Its [signed
change](checkedAbsorption/response.csv) is −8.019 × 10⁻⁷ of the local
angular energy. The frozen absorption response accounts for
−2.134 × 10⁻⁸ and the last scattering update for −7.806 × 10⁻⁷.
The accumulated discrepancy remains 1.369% in shell 37.

The [three affected shells](absorption/absorbed.csv) lose or gain
absorbed energy in opposite directions. The independent coefficient
check uses χ minus the scattering coefficient. It reproduces the
recorded transfers to roundoff. A separate test evaluates the actual
exchange fragment and the pinned final row assembly on known inputs
in both thermal row forms, including derivatives and the three measured
forcings. This checks the algebra and signs. It does not reconstruct
the full material state of either proposal.

```bash
o="$OUT/absorption"
"${j[@]}" -L scripts/stream_scatter_adaptive.jl -L scripts/stream_mixed_absorption.jl \
    scripts/stream_mixed_probe.jl "${inputs[@]}" "$LEG" "$o" 229 230
diff -r "$d/acceleration/absorption" "$o"
python3 -B test/check_scatter_adaptive.py --absorption "$LEG" "$d" "$o" "$OUT/checkedAbsorption"
diff -r "$d/acceleration/checkedAbsorption" "$OUT/checkedAbsorption"
"${j[@]}" test/test_ir_exchange_pair.jl "$OUT/checkedAbsorption/response.csv"
"${j[@]}" test/test_ir_mixed_response.jl "$OUT/checkedAbsorption/response.csv"
```
