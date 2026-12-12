# Heating and timestep loss in the 100-zone control

The original a120310 cloud continued without changes from [step
132](../contraction/README.md). The 62 [subsequent checkpoints](checkpoints.sha256)
span 133,607 yr. At step 194 the elapsed time was 4.334716 Myr, central
temperature 1,387.5 K and central density 1.21265e−15 g cm⁻³. The [central
history](diagnostics.csv) records no protostar. The 0.566 solar masses
inside the Mach 0.1 contour do not constitute a stellar mass measurement.

| Steps | Years advanced | Compute seconds | GMRES iterations | Newton rejects | Error rejects |
|---|---:|---:|---:|---:|---:|
| 133–147 | 100,476 | 616.7 | 5,545 | 4 | 0 |
| 148–165 | 8,110 | 493.0 | 4,379 | 7 | 0 |
| 166–170 | 2,991 | 605.9 | 6,523 | 4 | 0 |
| 171–187 | 20,608 | 745.4 | 7,098 | 1 | 0 |
| 188–194 | 1,422 | 746.7 | 7,085 | 7 | 1 |

The [solver history](solver.csv) includes 54 TR-BDF2 steps, two
backward Euler recoveries and six subsequent backward Euler steps.
The last interval took about as much wall time as the preceding one
while advancing 14.5 times less physical time. Step 194 covered 6.49 yr,
0.00340 times the pressureless free-fall time at its final central gas
density. The normalized curvature estimate was 0.000561. Rejections
are the immediate limit at this point. These numbers do not establish
a safe lower or upper bound on the physical timestep.

The 116 [accepted stages](h2_stages.csv) had maximum relative refresh
discrepancy 9.67e−7 and maximum thermal discrepancy 2.34e−7. The
[ledger](conservation.csv) reports 3.73047e46 erg of H₂ line energy
escaping in this interval. The signed sum of its energy imbalances
was −3.59034e44 erg, or −0.9624% of that line energy. Since the start
the same diagnostic is −2.1095%. This control retains the original
inflow accounting and single-band continuum. The [replay of the
radiation derivative](../contraction/trace/rosseland/replay/README.md)
is separate and has not replaced any accepted state.

For reproduction, continue the same run using the command in the
[preceding interval](../contraction/README.md). Select steps 133 through
194 inclusive in the managed histories. For the timing table, sum dt_s
and divide by 31,557,600 seconds per year. Sum wall_s, gmres and the two
rejection columns over the corresponding accepted steps. The histories
retain the time spent in failed attempts. The step counts exclude them.
