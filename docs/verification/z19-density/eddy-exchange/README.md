# How much gas heat goes into turbulent motion?

**The cold-shell loss is dominated by transport of enthalpy.**
In six neighboring shell samples in the diffuse calculation, the
magnitude of the turbulent exchange with the gas is at most 1.92e−8
of the convective heat. In the dense core it can be comparable.
No parcel law, pressure choice, floor or velocity damping changed
in this experiment.

## Red startup

The outward pulse in the [red dotted cloud](../../red/startup/README.md)
is driven locally by the material pressure gradient. At the peak
on step 39 the pressure impulse per final dual mass adds 13.33 m/s
on face 119. Turbulent pressure accounts for only +1.84e−11 m/s.
Across steps 37–41 its largest absolute fraction of the total pressure
impulse is 1.26e−10. [Pressure by step](red-pressure.csv) uses cm/s.
Integrate the inner minus outer turbulent pressure at fixed area
4πr² with the same stage weights as momentum. Divide by the final
dual mass and subtract from the [combined pressure contribution](../ir-response/red/impulse.csv).
Gravity, viscosity, advection, changing mass and direct radiation
forces enter the momentum equation separately.

The [two adjacent shells](red-shells.csv) receive at most 3.25e−12
of their initial m k_B T / m_H scale in absolute mechanical exchange
per step. The corresponding convective heat fraction reaches 2.42e−5.
These bounds are local in time and space. They leave open how the
earlier flow set up the pressure gradient. They give no evidence
for damping the initial velocities or clipping the parcel response
to suppress the wave.

## Diffuse and dense gas

The [paired shells](shells.csv) give integrated contributions to the
gas in erg, positive for heating. The last column below includes the
turbulent part of the BDF history correction. These are terms of the
gas equation, so their sum alone does not predict temperature.

| Run and step | Shell | Convective enthalpy | Turbulent exchange |
|---|---:|---:|---:|
| 58 at 69 | 139 | −1.269e40 | −5.852e31 |
| 58 at 75 | 139 | +1.087e40 | −2.718e31 |
| 58 at 93 | 138 | −5.381e38 | −7.378e29 |
| 57 at 240 | 17 | −3.725e36 | −1.599e35 |
| 57 at 280 | 16 | +3.693e36 | +4.098e36 |
| 57 at 280 | 17 | 0 | +1.331e34 |

At [step 93](../nested199/pulse/enthalpy/cold/README.md) the archived
shell is at 5.14 K with net H₂ line heating. The mechanical exchange
is far too small to explain the loss. The [comparison with 54c5d2d](../branch-response/README.md)
shows why altering the parcel response has much larger consequences
than changing only the Γ₁ floor.

At step 280 the two shell 16 faces explain the sign. On face 15
compression contributes −9.232e36 erg to the exchange power integrated
over time. Buoyancy contributes +1.231e36 erg. Including the remaining
terms gives −8.185e36 erg. On face 16 the speed is zero and pressure
work still contributes −2.625e34 erg. The gas receives minus half of
each, plus half of each history correction. The same resting face
contributes to shell 17. This accounting follows the existing split
of turbulent pressure work between dual volumes. It leaves open
whether that split gives the right local heating near a steep gradient.

The [red budgets](red-energy.csv) and [cloud and core budgets](energy.csv)
cover ten intervals and 3,574 interior face evaluations over both
stages. The largest normalized local discrepancy is 2.04e−16 or
less. The largest normalized whole-interval discrepancy is 1.64e−16
or less. These checks use the reference states once per interval,
without counting the performance comparison twice.

## What the two energy terms measure

Convective enthalpy enters a gas shell as inner minus outer luminosity.
Turbulent kinetic energy is stored on the staggered velocity grid. Each
face carries half of the neighboring shell masses. A positive exchange
power Q adds turbulent energy and removes thermal energy. The two
adjacent shells each pay half. At a boundary the entire power belongs
to the single adjacent shell. The diagnostic counts both boundaries
even when the speed vanishes, since pressure work can remain nonzero.
These conventions follow the realised exchange in Titan v1
(`6e912d8`, `julia/TDC.jl`). They do not determine a physically
appropriate parcel enthalpy in the cloud.

The [stage observer](stage.jl) evaluates the residual at its stage
state, reconstructs each power using the detailed diagnostic and
requires equality to the gas source in the residual. It also records
the untransformed speed equation F, including its value at inactive
speeds. The [independent check](check.py) reconstructs the gas split,
storage, pressure work and power, then eliminates the turbulent
diffusion term between the speed and energy equations.

Let u and o denote new and old turbulent speed, v the stage speed,
M the dual mass and h the effective stage duration. Denote the
outward difference by D, the zone mass flux by Φ and its donor
speed by b. Define C = (M_new − M_old)/h + DΦ. With local acceleration
a (buoyancy plus drag), the identity used on each interior face is

```text
Q = 2 v M_stage (a + F/h) + v² C
    + [M_new (u−v)² − M_old (o−v)²]/h
    + D[Φ (b−v)²] + pressure work.
```

The harmonic speed diffusion gives a flux divergence equal to
−2 v M_stage times the diffusion acceleration. No division by
v or assumption that F or C vanishes is needed. [Face terms](terms.csv)
are integrated energies in erg. The equation column retains F, which
need not vanish for a constrained speed. The two stage defects sum
absolute residuals and divide by the sum of absolute terms, old and
new storage divided by h and both absolute transport powers. The max
columns apply this normalization separately on each face.

For γ = 2 − √2, B = (1−γ)²/[γ(2−γ)] and c = (1−γ)/(2−γ), integrate
each stage rate using weights γ(1+B) Δt and c Δt. The BDF history
extrapolates M and M w separately. Squaring its inferred speed gives
a different energy than extrapolating E = M w². The gas correction
per face is E_mid + B(E_mid − E_initial) − E_history. This reconstructs
the turbulent contribution to `kstar` with the sign for heat into
the gas, before combination with bulk motion. The check preserves
the different multiplication orders in the history and storage rows.
It does not measure loss of precision when adding bulk and turbulent
energies in a single gas equation.

The [global budget](energy.csv) adds final minus initial turbulent energy,
integrated gas gain, integrated turbulent pressure work and the history
correction. The denominator is initial plus final turbulent energy,
absolute integrated gas and work terms and the sum of absolute face
corrections. These are algebraic checks of the paired equations.
They do not bound the error of the full gas or radiation solution.
All times are seconds, all energies erg. Shell and face numbers are
one-based as in the explorer. Face k is the outer face of shell k,
stored at Julia index k+1.

## Performance and regression tests

The residual now writes the gas source into the existing workspace
in one sweep. The diagnostic path still returns individual terms.
The [kernel benchmark](power.csv) compares the parent module with the
new implementation over 12, 199 and 1,000 shells, both stage weights
and 0, 1, 25 and 43 forward differentiation components. All 24 cases
match bit for bit, including derivatives. All 24 warmed calls with
the existing destination allocated zero bytes in the new path.

At 199 shells and midpoint weights the former gas calculation
allocated 12,272 bytes with ordinary floats and 574,512 bytes with
43 derivatives. Median call times over nine batches fell from
1.22 to 0.61 μs and from 53.56 to 33.32 μs respectively.

The [coupled timings](cost.csv) include compilation on the first
interval. The four subsequent steps allocated 1.60–3.29% fewer bytes.
The two processes took 609 and 607 seconds including loading, compilation,
diagnostics and output. Maximum resident sizes were 7.20 and 6.60 GB
as reported by macOS. This is one concurrent pair of Julia processes.
Cumulative allocations differ from live memory. The measurements
do not establish a speedup or a reliable reduction of peak memory.
The 12-shell regression allocated 68,769,344 and 68,350,128 bytes
in step 2 and advanced 5,000,000 s over both steps.

All 13 pairs of checkpoint files agree by `h5diff` and through the
state reader. The paired stage, resolution and radiation tables match
byte for byte. Substep rows agree except for the two cost fields.
Explorer frames and track data match exactly in the 12-shell test.
The focused 486 checks, smoke tests, 61 workflow checks and 12,571
solver checks passed. Production passed 395 of 399. The [same four
derivative checks](../rounding/README.md#solver-checks) fail on the
parent revision, at lines 442, 472, 526 and 532. No limits changed.

## Independent histories and reproduction

* The [red impulse](../ir-response/red/README.md) follows Run 55
  face 119 through steps 37–41. [red.jl](red.jl) reads the saved
  stages using the original `0757d84e` solver. Check the pinned
  inputs, accepted states, both clock words and the previously
  measured integrated heat for every adjacent shell. The intermediate
  stages have no accepted time and must never be used for restart.
* [replay.jl](replay.jl) starts each probe at the preceding verified
  checkpoint from Run 58 (199 shells) or Run 57 (100 shells). Both
  retain resolved H₂ and time-dependent radiation. The two solvers are
  the [zero-update revision](../rounding/README.md) `2ac3f0ee` and its
  child `a405154d`. Cap at the archived accepted duration. This bypasses
  the rejected proposal at step 93. Require a single TR-BDF2 step and
  both words of the reference clock. Compare the revisions to one
  another. Exact agreement with the original `900a318f` solver is
  not required. No probe supplies an initial state for another.
* The managed 12-shell Eulerian test uses analytic H₂. Compare all
  three checkpoints, [step 2 fields](eulerian.csv), solver history
  apart from elapsed time, conservation and exported explorer data.
  The [checkpoint comparison](compare.jl) uses Titan's reader and
  state equality, including timestep control, chemical fractions,
  H₂ populations and angular radiation history where present.

From the verification checkout use Julia 1.12.6, Python 3.12.7,
`h5diff` and the [Run 57 environment](../surface/later/README.md).
Set absolute paths `BASE`, `SOLVER` and `RED_SOLVER` to the clean
checkouts identified in [reproduce.sh](reproduce.sh). The benchmark
loads the previous TDC module directly from its Git object. Supply
`TABLES`, `RUN` (57), `FINE` (58), `RED` (55) and `STAGES` (the
`stages` directory generated by the red impulse reproduction).
Export `OUT` as a fresh directory. Then run

```sh
bash docs/verification/z19-density/eddy-exchange/reproduce.sh gates
```

This runs the calculations serially with single-threaded libraries
and compares the scientific CSV files byte for byte in the recorded
environment. Timing and allocation samples can vary. Omit `gates`
to run just the focused tests, benchmark, replays and comparisons.
The optional production suite runs last and currently exits with
four failures.
