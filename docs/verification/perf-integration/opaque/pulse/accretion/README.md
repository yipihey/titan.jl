# Two accretion shock crossings in Run 110

The same 209-zone Eulerian checkpoint at step 5200 advances
18,821,410.4193 s (217.84 d, about 5.23e−7 initial central free-fall
times) to 136594571930000 s. This spans two changes of the outer
sonic face and the [short pulse](../README.md) previously tested in
isolation. The first 299 reference steps are archived. The final
step lands just before archived 5500. The trial combines the screened
line transfer and rtol 0.02 on the same archived f441d875 equations.
Both final steps reproduced exactly on restart. Neither trial nor
reference endpoint replaced a Run 110 checkpoint.

| Work | Full transfer, 0.0003125 | Screened, 0.02 |
|---|---:|---:|
| Accepted steps | 300 | 51 |
| H₂ transfers | 1343 | 235 |
| GMRES iterations including retries | 20619 | 10946 |
| Solver wall seconds | 26573 | 6105 |

The combined gain was 4.35×. The [costs](cost.csv) include compilation
within the solver and exclude restart checks. Host load varied.
Seven [trial steps](rtol02/detail.csv) with retries consumed 3209 s
and 6146 Krylov iterations including their successful attempts.
There were six nonlinear and two accuracy rejections. Step 5220
alone consumed 955 s and allocated 17.1 decimal GB cumulatively.
The shorter test isolates screening at the original tolerance, but
the long test does not separate the two effects.

## Structure and radiation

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

[Timing diagnostic](phase.csv) uses later Run 110 steps 5500–5530
only to locate the first subsequent time that each reference observable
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

## Reproduction

Use the [pulse environment](../README.md), an empty OUT, the archived
solver QT, the Run 110 directory B and the same H₂ and CIA tables LIT.
Use one Julia and one BLAS thread. The two replay drivers share the
same implementation with different interval arguments.

    v=docs/verification/perf-integration/opaque/pulse/accretion
    mkdir -p "$OUT/results"
    export PYTHONPATH=scripts
    for mode in rtol02 reference; do
        julia --project="$QT" --startup-file=no --compiled-modules=existing "$v/replay.jl" "$LIT" "$B" "$OUT/$mode" "$mode" || exit 1
    done
    python3 -B "$v/report.py" curves "$B" "$OUT"
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$v/structure.jl" "$LIT" "$B" "$OUT" "$OUT/results/structure.csv"
    python3 -B "$v/report.py" structure "$B" "$OUT"
    python3 -B "$v/phase.py" "$B" "$OUT"
    python3 -B "$v/check.py"

The last command checks committed records including the reported wall
costs. The preceding commands regenerate the measurements in OUT.
