# Two accretion shock crossings in Run 110

The same 209-zone Eulerian checkpoint at step 5200 advances
18,821,410.4193 s (217.84 d, about 5.23e−7 initial central free-fall
times) to 136594571930000 s. This spans two changes of the outer
sonic face and the [short pulse](../README.md) previously tested in
isolation. The first 299 reference steps are archived. The final
step lands just before archived 5500. Four screened paths and the
full reference use the archived f441d875 integrator. All five final
steps reproduced exactly on restart. No trial or reference endpoint
replaced a Run 110 checkpoint.

## Screening at fixed accuracy

The adapter loads H2Lines.jl and its included H2Formal.jl from
the science checkout, retaining the archived material update. The
screened operator includes other formal-sweep optimizations relative
to f441d875. The speedup below measures this combined change.

With the same
tolerance and output times, screening reduced solver time from
7.38 h to 4.03 h (1.83× throughput). Both paths used 300 accepted
steps, 28 accuracy retries, 2880 accepted Newton iterations and
1343 transfers. GMRES increased by 74 iterations. These are elapsed
times from separate runs on the same host, including compilation
inside the step solver. The two screened controls share steps
5201–5420 and are correlated.

The [paired clocks](pair_clocks.csv) differ by at most 0.496 ms.
The maximum relative timestep difference is 3.02e−9. The
[profile audit](pair_peaks.csv) compares each of the 300 accepted
states at equal step index, dividing the largest absolute difference
by the largest absolute reference value of that field at that step.
Across all shells, faces and steps, the largest normalized differences
are 1.67e−12 or less for temperature, 4.98e−11 for H₂ fraction and
2.46e−10 for IR flux. The latter occurred at face 123 in step 5301.
These are field-wide norms and can hide local relative errors near
zeros. The [transfer audit](../../README.md) has separate checks
on local heating and absorption. The paired audit covers a specific
accretion interval and provides no guarantee for later stellar phases.

The reference shortened step 5421 to land at 136594563667000 s and
resumed from disk. The first screened run (opaque) did not make that
stop. Its step 5421 lasted 129531 s versus 93395 s, and it reached the
final clock in 299 steps. The [scheduled control](scheduled.jl)
continues from the opaque run's own step 5420 on disk, repeats the
scheduled landing and reloads 5421. This extra cold start before 5421
is included in its costs. Only the output time comes from Run 110.
The original prefix is reused unchanged, with hashes checked for all
shared checkpoints. Both controls reach the same final clock.

The peak-normalized, interpolated optical luminosity difference
outside shell 125 is 4.36e−4 without the stop and 2.19e−11 with it.
The stop and restart schedule can therefore dominate a numerical
comparison. The higher tolerance runs omit the stop. Compare them
with opaque to measure changes in cost at fixed transfer and output
schedule. Their tabulated profile errors below use the full reference.

| Work | Full | Scheduled | Opaque | 0.00125 | 0.02 |
|---|---:|---:|---:|---:|---:|
| Timestep tolerance | 0.0003125 | 0.0003125 | 0.0003125 | 0.00125 | 0.02 |
| Accepted steps | 300 | 300 | 299 | 155 | 51 |
| H₂ transfers | 1343 | 1343 | 1337 | 731 | 235 |
| GMRES iterations including retries | 20619 | 20693 | 20673 | 13631 | 10946 |
| Stage / accuracy retries | 0 / 28 | 0 / 28 | 0 / 28 | 0 / 22 | 6 / 2 |
| Solver wall seconds | 26573 | 14516 | 14413 | 8694 | 6105 |
| Wall time on steps with retries | 19.4% | 19.2% | 19.3% | 27.8% | 52.6% |

The intermediate trial (loose in the records) advanced 3.06 times
as fast as the reference. Its [22 retried steps](retries.csv) used
2418 s including successful attempts. None needed a stage retry.
The most expensive step took 124 s. The reference had 28 accuracy
retries, with no stage retries. The reference costs include the last
scheduled step in place of the archived step 5500.

At 0.02 (rtol02) the combined gain was 4.35×. The [costs](cost.csv) include compilation
within the solver and exclude restart checks. Host load varied.
Seven [trial steps](rtol02/detail.csv) with retries consumed 3209 s
and 6146 Krylov iterations including their successful attempts.
There were six nonlinear and two accuracy rejections. Step 5220
alone consumed 955 s and allocated 17.1 decimal GB cumulatively.
At fixed screening and without the scheduled stop, the 0.00125 and
0.02 trials improved throughput by 1.66× and 2.36× over opaque.

## Structure and radiation at 0.02

Both [shock crossing brackets](crossings.csv) in the trial contain
the corresponding reference bracket. The trial brackets are about
10–11 days wide. No substep timing accuracy is implied. The same
[diagnostics](structure.jl) used by the archived solver recover its
surface mass and accretion rate, shock radius and enclosed mass,
and central temperature at all 300 common archived states. Masses
are solar, rates are solar masses per year, radii are solar, density
is in g/cm³ and temperature in K. The inner 0.2 solar masses stay
inside the stellar surface. We integrate the EOS gas specific internal
energy over that mass in erg, using uniform density and energy per
gram within the intersected shell. This diagnostic excludes kinetic,
gravitational and radiation energy.

The [central temperature](structure_errors.csv) differs by at most
0.515 K on the union of linearly interpolated clocks. Fixed-mass
radius and gas energy errors are 0.044% and 0.0060% of their respective
reference peaks. The final stellar surface mass differs by 5.33e−7
solar masses. These measurements do not establish comparable accuracy
at the shock.

The final optical luminosity outside shell 125 is 206 versus 347 solar
luminosities. This difference is 32.9% of the reference peak, even
though the [trapezoidal luminosity integral](errors.csv) differs by
only −0.151%. Outside shell 162 the corresponding figures are 15.2% and
−0.0121%. At the common endpoint the largest temperature discrepancy
is 558 K in shell 123. The largest IR and optical flux discrepancies
are both at face 124, at 57% and 40% of the respective reference
peak absolute fluxes across the grid. Face j is the outer face of
shell j−1 in Julia indexing, with the origin at face 1. L125 uses face 126.

[Timing diagnostic](phase.csv) uses Run 110 steps 5492–5530
and the scheduled endpoint to locate the first time that each reference observable
attains the trial endpoint value by linear interpolation. Luminosities
are in solar units. The optical luminosity outside shell 125 falls to the
trial value 38,626 s later. The luminosity outside shell 162 and shell 123 temperature give
38,876 and 38,423 s. This is consistent with an early drop by about
10.7 hours. The luminosity outside shell 166 differs more and the H₂ abundance at shell 124
has two matches. A single time shift cannot establish equivalence.
The [equal-time errors](profiles.csv) retain the original clocks.
The 0.02 setting is unsuitable as a blanket accuracy policy for
time-resolved radiation based on this comparison. The reference also
has finite resolution and the endpoint lies within a rapid change.

## Intermediate tolerance of 0.00125

The two shock crossing brackets overlap their reference brackets
and narrow to 3.28 and 1.90 days. The largest central temperature
difference stays below 0.126 K. The fixed-mass radius and gas energy
departures reach 0.0091% and 0.0012% of their respective reference
peaks. At the endpoint, shell 123 is 55.4 K hotter. The peak absolute
IR and optical flux discrepancies across the grid are 6.74% and
4.26% of the corresponding reference peaks, both at face 124.

The largest optical luminosity differences outside shells 125 and
162 drop to 3.53% and 1.25% of the reference peaks. The respective
integral differences are −0.045% and −0.032%. The reference reaches
the trial endpoint optical luminosities 5385 and 5391 s later and
the shell 123 temperature 5382 s later. These interpolated offsets
suggest a common advance of about 1.5 h, or 1.50e−10 of the initial
central free-fall time. They fall within one reference timestep.
The small spread between the offsets does not determine the absolute
timing precision. At shell 166 the inferred offset is 5774 s.

This is a useful candidate for exploratory runs. Resolving the
radiation drop to better than these differences needs additional
refinement. The two screened trials isolate a tolerance change from
0.02 to 0.00125. Comparisons to the full reference include a change
of transfer method as well.

## Reproduction

Use the [pulse environment](../README.md), an empty OUT, the archived
solver QT, the Run 110 directory B and the same H₂ and CIA tables LIT.
Use one Julia and one BLAS thread. The two replay drivers share the
same implementation with different interval arguments.

    v=docs/verification/perf-integration/opaque/pulse/accretion
    mkdir -p "$OUT/results"
    export PYTHONPATH=scripts
    for mode in rtol02 loose reference opaque; do
        julia --project="$QT" --startup-file=no --compiled-modules=existing "$v/replay.jl" "$LIT" "$B" "$OUT/$mode" "$mode" || exit 1
    done
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$v/scheduled.jl" "$LIT" "$B" "$OUT"
    python3 -B "$v/report.py" curves "$B" "$OUT"
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$v/structure.jl" "$LIT" "$B" "$OUT" "$OUT/results/structure.csv"
    python3 -B "$v/report.py" structure "$B" "$OUT"
    python3 -B "$v/phase.py" "$B" "$OUT"
    python3 -B "$v/paired.py" "$B" "$OUT"
    python3 -B "$v/check.py"

The last command checks committed records including the reported wall
costs. The preceding commands regenerate the measurements in OUT.

## Scope of the timing diagnostic

The first match in phase.csv can refer to an earlier rising branch
when the flux has two crossings. In particular the first L166 match
in the scheduled control is on the rise. Do not interpret it as a
delay. The direct clock and profile comparisons above measure the
screened control. The larger tolerance trials are compared by their
declining L125 light curves and independently by T123.

[The native comparison](native/README.md) isolates screening from the ray implementation and tests the restart paths.

## Local gas response during the pulse

Use the screened opaque path (0.0003125) as control here. Both trials
share its transfer method and omit the intermediate scheduled stop.
The [shell comparison](local_pulse.csv) uses 508 checkpoint records
including three copies of the shared initial state. It verifies hashes
against curves.csv and checks the two-word times, common grid and
initial profiles. The interval spans 18,821,410 s or 5.23e−7 initial
central free-fall times.

    PYTHONPATH=scripts python3 -B "$v/local_pulse.py" "$B" "$OUT" > "$v/local_pulse.csv"
    PYTHONPATH=scripts python3 -B -m unittest discover -s "$v" -p 'test_local_pulse.py'

For each field and shell compare piecewise linear histories at the
union of accepted times. Report peak absolute differences and peak
absolute differences divided by the larger local magnitude (zero for
two zeros). With nonnegative data each ratio is monotone or has a
minimum at a crossing between consecutive knots. The recorded peaks
therefore cover the interpolants. Neither reconstruction resolves a
missed excursion between samples. The bracket gap is the distance
between the two ranges of bracketing values at the reported peak.
Zero indicates overlap. Spans and elapsed times are in seconds.
E_1 and E_2 are IR and optical energy densities in erg/cm³.

| Peak difference | 0.00125 | 0.02 |
|---|---:|---:|
| Temperature in shells 117–140 | 1.05% | 9.76% |
| Absolute H₂ fraction in 117–140 | 0.000519 | 0.00367 |
| Temperature in 141–149 | 0.000337% | 0.00337% |
| Temperature in 150–180 | 0.00000550% | 0.0000398% |
| Absolute H₂ fraction in 150–180 | 1.31e−8 | 4.86e−8 |
| Optical energy density in 150–180 | 4.05% | 38.5% |
| IR energy density in 150–180 | 5.62% | 48.1% |

The first band covers the moving shock, the middle includes the
grid transition and the last covers the outer optical peaks seen in
the [step logs](eulerian100/limiter_cost.csv). Both outer radiation
maxima occur in shell 150 at the common final clock, without interpolation.
At that clock shell 123 is 5155.68 K in the control, 5210.51 K at
0.00125 and 5713.47 K at 0.02. Local gas agreement far outside
the shock does not establish accurate radiation timing or chemistry
at the shock. The trials changed all timestep tolerances together
through dterr_rtol. An isolated radiation weighting test would need
to retain the gas error checks and measure pulse timing separately.
This interval precedes the later cold anomaly and cannot validate it.

Exclude Run 113 step 50 from timing because the checkpoint comparison
borrowed its worker core.

## Competing material errors inside the radiation pulse

Run three **independent** single steps using the Run 110 checkout
f441d875 as QT. Use a new PROBES directory, the original Run 110
directory B and the original molecular data LIT. Set Julia, BLAS and
Accelerate thread counts to one. Run from the integration checkout.

    v=docs/verification/perf-integration/opaque/pulse/accretion
    julia --startup-file=no --gcthreads=1 --project="$QT" --compiled-modules=existing "$v/competing.jl" "$B" "$LIT" "$PROBES"
    PYTHONPATH=scripts python3 -B "$v/competing.py" "$B" "$PROBES" > compared.csv

The driver checks checkpoint and boundary digests, reconstructs the H₂
populations exactly and saves the actual TR stage and endpoint. The
stage is for diagnostics only. After the solve, the archived estimator
is called again on disposable copies with earlier radiation energies
equal to the endpoint. In f441d875 these earlier energies enter only
the E curvature term. This sets its numerator to zero while leaving
the endpoint EOS and all material terms unchanged. This measures the
same quantity as the newer material diagnostic without changing the
original integrator. No copied state is used to advance a step.

The [analysis](competing.py) verifies both HDF5 state and controller
groups with h5diff, the complete clock, and the archived peak. It
independently reconstructs the logged material curvature from three
stage values at unit weight. All three endpoint comparisons passed.
See [steps](competing/steps.csv), [peaks](competing/checks.csv) and
[stage values and hashes](competing/compared.csv).

| Step | Leading term | Curvature | Largest material term | Curvature | Peak if E divided by four |
|---|---|---:|---|---:|---:|
| 5310 | Optical 160 | 0.769 | H⁺ 122 | 0.070 | 0.192 |
| 5320 | IR 159 | 0.811 | Temperature 122 | 0.151 | 0.203 |
| 5326 | Optical 160 | 0.727 | Temperature 122 | 0.105 | 0.182 |

All three would remain radiation led even with a fourfold reduction
in the weight on all E curvatures at these stages. The factors two and
four in the CSV are sensitivity probes. They neither predict accepted
timestep growth nor establish a safe weighting. Any coupled comparison
must check the flux history and phase as well as gas errors. The first
wall measurement includes substantial compilation. Exclude Run 113
steps 61 and 63 from wall comparisons as its worker lent a core here.

### Cross-version restart check

The first replay attempt with integration solver 1fad1f7d stopped
before advancing because the endpoint H₂ populations at step 5309
did not match the f441d875 checkpoint exactly. The original solver
passed the exact check on all three starts. For a read-only comparison
use 1fad1f7d as the active project and a fresh output filename.

    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing "$v/population_probe.jl" "$B" "$LIT" populations.csv

[Recomputed populations](competing/populations.csv) differ in 346,
862 and 856 of 13,167 entries per snapshot. The largest absolute
difference is 6.62e−24 in the fractional population of level index 11
at shell 183 in step 5309. The largest sum of absolute differences
over levels in any shell is 6.63e−24. The differences are consistent
with changes in floating point arithmetic. Their precise source and
impact on heating or long trajectories remain unverified. The probe
never copies populations into the saved state. Keep the archived
environment for exact restarts.

## Radiation-only timestep sensitivity

[This trial](weight/README.md) reduces the radiation energy contribution
to the timestep error by four while retaining the gas and chemistry
weights. It tests the short pulse starting at step 5300. The longer
accretion interval above has only been tested with global changes.

## Sampling and optical transit across the first decline

The [optical energy comparison](optical_energy.csv) uses all 217.84 days
of curves.csv with the unscheduled screened control (opaque). L125 is
the group 2 luminosity crossing the outer face of shell 125. At 0.00125,
the L125 signed integral changes by −0.0445%. Integrating the absolute
difference instead gives 0.128% of control energy. The latter splits
linear segments at zero crossings to avoid cancellation. Both use
piecewise linear endpoint histories, not solver-stage energy ledgers.
At 0.02 the L169 integral changes by +0.0500%, comprising +0.370% from
resampling the control on the trial clocks and −0.320% from changing
values at those clocks. The unsigned difference reaches 0.979%.
Total energy alone is an insensitive test of pulse fidelity.

The [transit comparison](optical_transit.csv) tests how the first pulse
falls between shells 162 and 169. Each trial supplies its own input
L162 and accepted steps. All use the verified step 5200 group 2 energy
profile. The [vacuum calculation](../../../../graded-transfer/options/cloud209/branch/front/streaming/pulse/README.md#independent-vacuum-propagation-check)
isolates a radial beam, without exchange, gas motion or angular spread.
The analytic light travel time is 67.47 hours. Compare each descending
crossing using a linear time estimate and the extrema obtained by
subtracting the two step brackets. The 150, 200 and 250 solar luminosity
levels sample the interior of the decline and cross once in each record.

| Control path | Lag at 250 (h) | Lag at 200 (h) | Lag at 150 (h) |
|---|---:|---:|---:|
| Recorded group 2 | 45.91 | 51.36 | 58.02 |
| Thin outer-area vacuum limit | 45.87 | 51.29 | 57.93 |
| Same, 16 time subdivisions | 45.86 | 51.29 | 57.93 |
| Also split each shell into 4 | 60.24 | 63.05 | 66.20 |
| Also split each shell into 16 | 65.40 | 66.42 | 67.50 |
| Mean area, original steps and shells | 57.10 | 64.65 | 73.83 |

The observed 200-level bracket is 50.42–53.41 hours. The coarse
vacuum replay differs from the measured outlet by at most 0.326 solar
luminosities at accepted times after one light crossing. The solver's
thin radial limit pairs shell-mean energy density with outer face area.
Its reduced residence time explains much of this early decline in
the benchmark. Shorter timesteps alone leave that spatial error.
Mean area improves the central timing but leaves substantial smearing.
A level crossing in an evolving medium does not measure signal speed.
No production transport change follows from this vacuum test alone.

outer4 and outer16 refine only time. The split models also use 16 time
subdivisions and conserve each initial shell energy by distributing it
uniformly in radial length. All models use the same linear input between
accepted times. The delayed model evaluates the exact translation
on the output clocks, so interpolated lags can differ slightly from
the analytic delay. Peak and absolute area differences use the recorded
outlet after one light travel time as reference. Times in the file are
seconds and luminosities are solar.

    v=docs/verification/perf-integration/opaque/pulse/accretion
    p=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
    export PYTHONPATH=scripts:"$p"
    python3 -B "$v/optical_transit.py" "$B" transit > "$v/optical_transit.csv"
    python3 -B "$v/optical_transit.py" "$B" energy > "$v/optical_energy.csv"
    python3 -B -m unittest discover -s "$v" -p 'test_*.py'
    python3 -B -m unittest discover -s "$p" -p 'test_*.py'

### Translation without repeated shell averaging

[The source-free check](retarded_check.csv) applies the
[conservative radial history calculation](../../../../graded-transfer/options/cloud209/branch/front/streaming/pulse/README.md#conservative-radial-transport-with-recorded-sources)
to each measured L162 input. Start with the same seven shell energies
at step 5200. For every complete interval after one light crossing,
compare the exit energy divided by duration with an independent integral
of that input shifted by 242899.49 s. Maximum discrepancies are below
8e-11 solar luminosities on all three histories. Peak retained records
are 53, 25 and 5. Step and cumulative signed balances are normalized
by initial energy, with the step column reporting maximum magnitude.

Replacing each exact input by the control's interpolated inlet at the
same retarded times isolates differences already present at shell 162,
including sampling. Maximum differences of interval means are 2.89
solar luminosities at 0.00125 and 14.62 at 0.02. Signed and unsigned
fractions divide the sum of signed or absolute exit energy differences
by translated control energy on those intervals. The first usable
interval depends on each trajectory's clock. These are checks of a
vacuum benchmark, not predictions of the coupled outer luminosity.

    PYTHONPATH=scripts:"$p" python3 -B "$v/retarded_check.py" "$B" > "$v/retarded_check.csv"
