# How much kinetic heating reaches the centre in Run 108?

[Endpoint samples](samples.csv) and [time integrals](integrals.csv) cover
the interval from step 1 to 568. The central temperature reached 5425 K.
These estimates use the original harmonic momentum reconstruction in
682e39d6. The [limited operator test](../spacing/README.md) uses a
different revision.

| Fixed region | Signed kinetic input (erg) | Compression work (erg) | Ratio (ppm) |
|---|---:|---:|---:|
| Shell 1 | 3.525e27 | 9.064e33 | 0.389 |
| Shells 1–4 | 1.607e28 | 5.801e35 | 0.0277 |
| Shells 1–6 | 3.065e28 | 8.547e35 | 0.0359 |

At step 568 the innermost shell received 5.94e22 erg/s from the kinetic
term and 9.90e28 erg/s from compression. Its artificial viscosity power
was zero at every saved endpoint. Almost all the integrated kinetic
input came from the incoming excess kinetic energy flux. In the first
four shells, positive contributions of 9.515e28 erg were offset by
−7.909e28 erg. Internal face fluxes cancel when the signed powers
are summed. Central heating alone overstates the effect per gram
across the common aperture.

This particular spatial term has supplied very little energy relative
to compression so far. The test cannot exclude a later problem at a
shock, short transients between outputs, or heating from the temporal
discretization. A [stage replay](stages/README.md) measures the temporal
kinetic contribution at three steps. The evidence does not establish that any observed temperature
difference is caused by the kinetic term.

## Method

At every checkpoint, rebuild the Eulerian residual workspace in a
separate process with verified H₂ and CIA tables. Check pressure and
advective momentum accelerations against all six saved Float32 values.
For zone k the kinetic input is the negative of the spatial kinetic
residual. The reconstruction part is zone mass flux times the velocity
jump times the difference between mean and transported velocities.
The flux part is inner minus outer excess kinetic power, with each
face carrying mass flux times the squared donor velocity jump over
eight. This is a redistribution term and can have either sign.

Rates are in erg/s, positive into gas. Total is shell mass times the
instantaneous rate of specific internal energy at fixed radius.
Advection removes the specific energy carried by the changing shell
mass. Gravity work uses the compatible binding correction. Exchange
includes continuum and atomic losses. The signed H₂ term comes from
the saved Float32 gas loss and is added once. In a combined thermal row
the radiation residuals are subtracted to recover the gas contribution.
The absolute remainder integrated over all six shells is below 1e−14
of gross integrated power. This checks decomposition of the sampled
operator, not the global time integration. Other quantities are cgs
except step and shell k. Each sha identifies the source checkpoint.

The trapezoidal rule uses both clock parts. Stride two retains the last
endpoint and changes the estimated central kinetic energy by 1.09%
and compression by 0.63%. This sampling check does not replace a
timestep refinement. Fixed regions contain changing gas. The integrals
cannot be interpreted as the energy history of a single parcel.

## Reproduce

Use fresh directories, the Run 108 project at 682e39d6 and the original
numerical library thread settings. Only seven representative endpoints
are retained here. The Julia command regenerates all 3408 shell records.

```sh
OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project="$srcQ" --compiled-modules=existing -t1 scripts/graded_wall_heat.jl "$LIT" "$Q" "$rates" 1 568
python3 -B scripts/graded_wall_heat.py "$rates/rates.csv" "$summary" --steps 1 354 441 496 522 549 568
python3 -B -m unittest discover -s test -p test_graded_wall_heat.py
```
