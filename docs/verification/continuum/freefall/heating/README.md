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

## Central heating and radiation in the convection calculation

At step 194 the density maximum lies in shell 42, at a cell-centre
radius of 619 solar radii. Pressure here and at the centre agrees to
1.4e−5 fractionally. The [force moments](moments.csv) still use contours
relative to the centre, which has fallen to 49.3% of the peak density.
The 0.75 contour thus encloses material down to 37% of peak density.

| Step 194 quantity | Central shell | Densest shell |
|---|---:|---:|
| Gas temperature (K) | 1387.515 | 683.843 |
| Radiation temperature from summed group energy (K) | 151.766 | 158.898 |
| EOS gas pressure (dyn cm⁻²) | 1.122010e−4 | 1.121994e−4 |
| Convective heating (erg g⁻¹ s⁻¹) | 35.93454 | 0.00255 |
| H₂ net cooling (erg g⁻¹ s⁻¹) | 35.05106 | 0.98042 |
| Equilibrium radiation energy divided by evolved group sum | 6986.46 | 343.05 |

The [frame reduction](centre.csv) uses the first maximum in Float32
log density, so ties can change the reported zone in a nearly uniform
core. The centre has zero area. Twice the first cell's averaged convective
luminosity therefore gives the signed power leaving the first shell.
Dividing its negative by that shell's gas mass gives the heating rate.
The [independent checkpoint replay](convection.csv) differences both
face powers in Float64. It checked all H₂ populations and nine recorded
fields exactly at their storage precision on eight snapshots. Rates are
instantaneous. They omit compression, advection, turbulent exchange and
other terms needed for the full step energy increment.

In the a120310 source, ZoneResponse calls lresp with include_rad set by
the radiation switch. LinearResponse adds equilibrium radiation at the
gas temperature to parcel pressure and derivatives. This assumption
also appears in julia/LResp.jl at v1 revision 6e912d8. At the first
interior interface the model's eddy optical depth is 1.47e−13.
The central equilibrium radiation pressure alone is 83.3 times the gas
pressure. The evolved radiation energy divided by three would give only
0.0119 times the gas pressure. That last comparison assumes isotropy.

In the replay table gas properties are cell centred. Optical depth,
superadiabaticity, loss, turbulent velocity and flux refer to each
cell's outer interior face. The central outward flux is negative because
the loss term 2Uw/a exceeds the superadiabaticity by 2.49e−7. The
actual turbulent velocity is 20.38 cm/s. The local steady root at fixed
coefficients gives 0.02124 cm/s and excludes turbulent transport and
time dependence. These differences warrant checking the parcel response
and transport before interpreting central heating as a physical result.
The replay leaves the evolved equations and states unchanged.

Run the Python checks with the managed directory as RUN. For the Julia
replay point SOLVER at the original a120310 checkout and use the same
line tables. OUT must be a new directory.

```sh
python3 scripts/force_window.py "$RUN" 133 194 > moments.csv
python3 scripts/cloud_centre.py "$RUN" 1 194 > centre.csv
julia --startup-file=no --project="$SOLVER" scripts/cloud_convection.jl \
  "$TABLES" "$OUT" "$RUN" 1 86 130 150 165 180 188 194
```

## Frozen parcel response and velocity balance

The [parcel study](parcels.csv) recomputed the original heat capacity,
thermal expansion coefficient, pressure and first adiabatic exponent
in every shell. At all 792 interior faces, the original flux and
superadiabaticity were reproduced exactly. The gas columns keep
radiation in the reaction rates. Only the explicit equilibrium
radiation contributions to the parcel thermodynamics were removed.
The turnover frequency, composition, opacity, gravity model, turbulent
velocity and resolved fields were held fixed. No evolution used this
alternative response.

At the first interior face at step 194, the inner shell's heat capacity
at constant pressure changes from 7.516e12 to 1.672e8 erg g⁻¹ K⁻¹.
The dimensionless loss term changes from 0.004348 to 30,495. The
convective flux changes from −3.032e−5 to −132.16 erg cm⁻² s⁻¹.
This enormous sensitivity comes from applying the original loss law
at the same velocity. The alternative real part of the heat capacity
is negative in all 99 reported shells at step 1 and 16 at step 194.
The original values are positive on these samples. The gas limit
cannot be adopted as a general correction on this evidence.

The velocity columns in cm s⁻² evaluate the existing transport operator
with zero time increment in the state. They separate advection and
diffusion by differencing two evaluations at identical inputs. They
exclude complementarity projection. At the same face, local acceleration
is −1.32695e−7, diffusion +1.32784e−7 and advection +3.96e−12. Their
near cancellation explains why the steady local root alone is a poor
predictor of the velocity. The columns omega_s (s⁻¹), cp and delta refer
to the cell on the inner side. Both fluxes are positive outwards.
The loss columns represent 2Uw/a in the two parcel evaluations.

At 6e912d8 the v1 Population III driver in julia/popiii_run_body.jl
uses 0.01 for turbulent energy diffusion in its default TDCPAR, consistent
with julia/TDC.jl. Its turbulent pressure coefficient is 1.0. The v2
cloud takes alpha_t = 1.0 from Config.jl, despite the TDCPar default
and several test fixtures specifying 0.01. The v2 turbulent pressure
coefficient is 2/3. The diffusion acceleration is linear in alpha_t
at fixed state. An evolving comparison must vary this separately
from turbulent pressure and parcel thermodynamics.

```sh
julia --startup-file=no --project="$SOLVER" scripts/cloud_parcels.jl \
  "$TABLES" "$OUT" "$RUN" 194 188 180 165 150 130 86 1
```

The [next 91 steps](slowdown/README.md) show the cost of the sustained timestep reduction.

The [mixing replay](mixing/README.md) separates the H₂ transport rate
from local chemistry and measures the effect of velocity smoothing.
